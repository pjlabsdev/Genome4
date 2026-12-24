//! Abdeckung und Lesungen einer BAM für die Karte.
//!
//! Drei Stufen, je nach Ausschnitt:
//! - ganzes Chromosom: Datenmenge je 16-kb-Fenster aus dem BAI-Index, ohne die BAM zu lesen;
//! - bis [`MAX_DEPTH_SPAN`]: Abdeckung je Base aus den Lesungen;
//! - bis [`MAX_READ_SPAN`]: dazu die Lesungen selbst mit Abweichungen aus dem MD-Feld.

use crate::genes::{Genome, Region};
use noodles::bam::{self, bai, record::Record};
use noodles::bgzf::io::Seek as _;
use noodles::core::{Position, region::Interval};
use noodles::csi::BinningIndex;
use noodles::sam;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::{Tag, Value};
use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};

pub const MAX_DEPTH_SPAN: u32 = 500_000;
pub const MAX_READ_SPAN: u32 = 60_000;
/// Mehr Lesungen zeichnet die Karte nicht; die Abdeckung zählt trotzdem alle.
pub const MAX_READS: usize = 50_000;
/// Fensterbreite des linearen Index im BAI-Format.
pub const INDEX_WINDOW: u32 = 16_384;

#[derive(Debug, thiserror::Error)]
pub enum ReadsError {
    #[error("{0}")]
    Io(#[from] io::Error),
    #[error("{0}: no index (.bai)")]
    NoIndex(PathBuf),
    /// Die Längen der Chromosomen passen nicht zu GRCh38; Gene und Lesungen lägen versetzt.
    #[error("{0}: not aligned to GRCh38")]
    OtherAssembly(PathBuf),
}

/// Strecke einer Lesung auf der Referenz.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Piece {
    /// Ausgerichtete Basen: Anfang auf der Referenz, Länge, Anfang in der Lesung.
    Match {
        start: u32,
        len: u32,
        read: u32,
    },
    Deletion {
        start: u32,
        len: u32,
    },
    Skip {
        start: u32,
        len: u32,
    },
    /// Eingefügte Basen vor der Referenzstelle `before`.
    Insertion {
        before: u32,
        len: u32,
    },
}

#[derive(Clone, Debug)]
pub struct Read {
    pub start: u32,
    /// Letzte überdeckte Base.
    pub end: u32,
    pub forward: bool,
    pub mapq: u8,
    pub duplicate: bool,
    /// Ergänzende oder Nebenausrichtung.
    pub secondary: bool,
    /// Phase aus dem Feld HP.
    pub haplotype: Option<u8>,
    pub pieces: Vec<Piece>,
    pub bases: Vec<u8>,
    /// Abweichungen von der Referenz: Stelle, Base der Lesung.
    pub mismatches: Vec<(u32, u8)>,
    /// Zeile in der Darstellung.
    pub row: u32,
}

/// Inhalt eines Ausschnitts.
#[derive(Clone, Debug)]
pub struct Detail {
    pub region: Region,
    /// Abdeckung je Base ab `region.start`, ohne Duplikate, Nebenzeilen und verworfene Lesungen.
    pub depth: Vec<u32>,
    /// Gezählte Basen A, C, G, T, andere je Stelle; leer oberhalb von [`MAX_READ_SPAN`].
    pub counts: Vec<[u32; 5]>,
    pub reads: Vec<Read>,
    pub rows: u32,
    /// Lesungen, die wegen [`MAX_READS`] nicht gezeichnet werden.
    pub hidden: usize,
    /// Keine einzige Lesung trug ein MD-Feld: Abweichungen sind unbekannt.
    pub no_md: bool,
}

pub struct Source {
    path: PathBuf,
    reader: bam::io::Reader<noodles::bgzf::io::Reader<File>>,
    header: sam::Header,
    index: bai::Index,
    /// Je Chromosom des Genoms die Nummer in der BAM.
    ids: Vec<Option<usize>>,
}

fn index_path(bam: &Path) -> Option<PathBuf> {
    let mut long = bam.as_os_str().to_os_string();
    long.push(".bai");
    [PathBuf::from(long), bam.with_extension("bai")]
        .into_iter()
        .find(|p| p.is_file())
}

impl Source {
    pub fn open(path: &Path) -> Result<Source, ReadsError> {
        let genome = Genome::grch38();
        let file = File::open(path).map_err(|e| crate::at(path, e))?;
        let bai = index_path(path).ok_or_else(|| ReadsError::NoIndex(path.into()))?;
        let index = bai::fs::read(&bai).map_err(|e| crate::at(&bai, e))?;
        let mut reader = bam::io::Reader::new(file);
        let header = reader.read_header().map_err(|e| crate::at(path, e))?;
        let mut ids = vec![None; genome.contigs.len()];
        let mut wrong = false;
        for (i, (name, map)) in header.reference_sequences().iter().enumerate() {
            let Some(c) = std::str::from_utf8(name)
                .ok()
                .and_then(|n| genome.contig(n))
            else {
                continue;
            };
            // Das Mitochondrium hat in GRCh37-Dateien teils dieselbe, teils eine andere Folge; die
            // Länge entscheidet auch hier.
            if usize::from(map.length()) == genome.contigs[c].length as usize {
                ids[c].get_or_insert(i);
            } else if c < 24 {
                wrong = true;
            }
        }
        if wrong || ids.iter().all(Option::is_none) {
            return Err(ReadsError::OtherAssembly(path.into()));
        }
        Ok(Source {
            path: path.into(),
            reader,
            header,
            index,
            ids,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Komprimierte Bytes je 16-kb-Fenster, aus den Sprungmarken des Index. Das ist ein Maß für die
    /// Datenmenge, keine Abdeckung; die Karte beschriftet es so.
    pub fn profile(&self, contig: usize) -> Vec<f32> {
        let Some(id) = self.ids[contig] else {
            return Vec::new();
        };
        let Some(r) = self.index.reference_sequences().get(id) else {
            return Vec::new();
        };
        let mut offsets: Vec<u64> = r.index().iter().map(|v| v.compressed()).collect();
        // Leere Fenster stehen als 0 oder wiederholen die vorige Marke.
        let mut last = offsets.iter().copied().find(|&o| o > 0).unwrap_or(0);
        for o in &mut offsets {
            last = last.max(*o);
            *o = last;
        }
        offsets.windows(2).map(|w| (w[1] - w[0]) as f32).collect()
    }

    /// Liest einen Ausschnitt; breiter als [`MAX_DEPTH_SPAN`] ist ein Fehler des Aufrufers.
    /// `stop` wird regelmäßig gefragt und bricht mit `Ok(None)` ab.
    pub fn detail(
        &mut self,
        region: Region,
        stop: &dyn Fn() -> bool,
    ) -> Result<Option<Detail>, ReadsError> {
        let span = region.end - region.start + 1;
        assert!(span <= MAX_DEPTH_SPAN, "Ausschnitt zu breit: {span}");
        let with_reads = span <= MAX_READ_SPAN;
        let mut d = Detail {
            region,
            depth: vec![0; span as usize],
            counts: if with_reads {
                vec![[0; 5]; span as usize]
            } else {
                Vec::new()
            },
            reads: Vec::new(),
            rows: 0,
            hidden: 0,
            no_md: true,
        };
        let Some(id) = self.ids[region.contig] else {
            return Ok(Some(d));
        };
        let path = self.path.clone();
        let fail = |e: io::Error| ReadsError::Io(crate::at(&path, e));
        let position = |p: u32| Position::new(p as usize).expect("Stellen beginnen bei 1");
        let interval: Interval = (position(region.start)..=position(region.end)).into();
        let chunks = self.index.query(id, interval).map_err(fail)?;
        let mut record = Record::default();
        let mut seen = 0usize;
        let mut md_seen = false;
        // Anfang des Unterschieds je Base; am Ende aufsummiert.
        let mut steps = vec![0i64; span as usize + 1];
        'chunks: for chunk in chunks {
            self.reader
                .get_mut()
                .seek_to_virtual_position(chunk.start())
                .map_err(fail)?;
            while self.reader.get_ref().virtual_position() < chunk.end() {
                if self.reader.read_record(&mut record).map_err(fail)? == 0 {
                    break;
                }
                seen += 1;
                if seen.is_multiple_of(4096) && stop() {
                    return Ok(None);
                }
                let flags = record.flags();
                let (Some(rid), Some(start)) =
                    (record.reference_sequence_id(), record.alignment_start())
                else {
                    continue;
                };
                if rid.map_err(fail)? != id || flags.is_unmapped() {
                    continue;
                }
                let start = usize::from(start.map_err(fail)?) as u32;
                if start > region.end {
                    // nach Ort sortiert: in diesem und jedem späteren Stück kommt nichts mehr
                    break 'chunks;
                }
                let (pieces, end) = pieces(&record, start).map_err(fail)?;
                if end < region.start {
                    continue;
                }
                let secondary = flags.is_secondary() || flags.is_supplementary();
                let counted = !(flags.is_secondary() || flags.is_duplicate() || flags.is_qc_fail());
                if counted {
                    for p in &pieces {
                        if let Piece::Match { start, len, .. } = *p
                            && let Some((a, b)) = clip(region, start, len)
                        {
                            steps[a] += 1;
                            steps[b] -= 1;
                        }
                    }
                }
                if !with_reads {
                    continue;
                }
                let bases: Vec<u8> = record.sequence().iter().collect();
                if counted {
                    count_bases(&mut d.counts, region, &pieces, &bases);
                }
                if d.reads.len() >= MAX_READS {
                    d.hidden += 1;
                    continue;
                }
                let md = match record.data().get(&Tag::MISMATCHED_POSITIONS) {
                    Some(Ok(Value::String(s))) => Some(s.to_vec()),
                    _ => None,
                };
                md_seen |= md.is_some();
                let haplotype = record
                    .data()
                    .get(&Tag::new(b'H', b'P'))
                    .and_then(|v| v.ok()?.as_int())
                    .and_then(|n| u8::try_from(n).ok());
                d.reads.push(Read {
                    start,
                    end,
                    forward: !flags.is_reverse_complemented(),
                    mapq: record.mapping_quality().map_or(255, u8::from),
                    duplicate: flags.is_duplicate(),
                    secondary,
                    haplotype,
                    mismatches: md
                        .map(|m| mismatches(&m, &pieces, &bases))
                        .unwrap_or_default(),
                    pieces,
                    bases,
                    row: 0,
                });
            }
        }
        let mut sum = 0i64;
        for (out, step) in d.depth.iter_mut().zip(&steps) {
            sum += step;
            *out = sum as u32;
        }
        d.no_md = !md_seen;
        d.rows = stack(&mut d.reads);
        Ok(Some(d))
    }

    /// Namen der Lesegruppen-Proben im Kopf der BAM (`SM`).
    pub fn sample_names(&self) -> Vec<String> {
        use sam::header::record::value::map::read_group::tag::SAMPLE;
        let mut names: Vec<String> = self
            .header
            .read_groups()
            .values()
            .filter_map(|g| g.other_fields().get(&SAMPLE))
            .map(|s| s.to_string())
            .collect();
        names.sort();
        names.dedup();
        names
    }
}

/// Zerlegt den CIGAR; liefert auch die letzte überdeckte Base.
fn pieces(record: &Record, start: u32) -> io::Result<(Vec<Piece>, u32)> {
    let (mut at, mut read) = (start, 0u32);
    let mut out = Vec::new();
    for op in record.cigar().iter() {
        let op = op?;
        let len = op.len() as u32;
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                out.push(Piece::Match {
                    start: at,
                    len,
                    read,
                });
                at += len;
                read += len;
            }
            Kind::Insertion => {
                out.push(Piece::Insertion { before: at, len });
                read += len;
            }
            Kind::Deletion => {
                out.push(Piece::Deletion { start: at, len });
                at += len;
            }
            Kind::Skip => {
                out.push(Piece::Skip { start: at, len });
                at += len;
            }
            Kind::SoftClip => read += len,
            Kind::HardClip | Kind::Pad => {}
        }
    }
    Ok((out, at.saturating_sub(1).max(start)))
}

/// Teil einer Strecke im Ausschnitt als Indizes `a..b` ab `region.start`.
fn clip(region: Region, start: u32, len: u32) -> Option<(usize, usize)> {
    let a = start.max(region.start);
    let b = (start + len).min(region.end + 1);
    (a < b).then(|| ((a - region.start) as usize, (b - region.start) as usize))
}

fn count_bases(counts: &mut [[u32; 5]], region: Region, pieces: &[Piece], bases: &[u8]) {
    for p in pieces {
        let Piece::Match { start, len, read } = *p else {
            continue;
        };
        let Some((a, b)) = clip(region, start, len) else {
            continue;
        };
        let shift = (region.start + a as u32 - start + read) as usize;
        for (slot, base) in counts[a..b]
            .iter_mut()
            .zip(bases.get(shift..).unwrap_or(&[]))
        {
            slot[base_index(*base)] += 1;
        }
    }
}

pub fn base_index(base: u8) -> usize {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Abweichungen aus dem MD-Feld (`10A5^AC6`): Zahl = gleiche Basen, Buchstabe = andere Base der
/// Referenz, `^` = gelöschte Basen.
fn mismatches(md: &[u8], pieces: &[Piece], bases: &[u8]) -> Vec<(u32, u8)> {
    // Abstand unter den ausgerichteten Basen, ohne Löschungen und Einfügungen
    let mut offsets = Vec::new();
    let (mut at, mut i) = (0u32, 0);
    while i < md.len() {
        match md[i] {
            b'0'..=b'9' => {
                let mut n = 0u32;
                while i < md.len() && md[i].is_ascii_digit() {
                    n = n.saturating_mul(10).saturating_add((md[i] - b'0') as u32);
                    i += 1;
                }
                at = at.saturating_add(n);
            }
            b'^' => {
                i += 1;
                while i < md.len() && md[i].is_ascii_alphabetic() {
                    i += 1;
                }
            }
            _ => {
                offsets.push(at);
                at += 1;
                i += 1;
            }
        }
    }
    let mut out = Vec::with_capacity(offsets.len());
    let mut next = offsets.into_iter().peekable();
    let mut before = 0u32;
    for p in pieces {
        if let Piece::Match { start, len, read } = *p {
            while let Some(o) = next.next_if(|&o| o < before + len) {
                if let Some(&b) = bases.get((read + o - before) as usize) {
                    out.push((start + o - before, b));
                }
            }
            before += len;
        }
    }
    out
}

/// Verteilt die Lesungen auf Zeilen ohne Überlappung (mit einer Base Abstand); liefert die Zahl
/// der Zeilen. Die Lesungen sind nach Anfang sortiert.
fn stack(reads: &mut [Read]) -> u32 {
    use std::cmp::Reverse;
    use std::collections::BinaryHeap;
    let mut busy: BinaryHeap<Reverse<(u32, u32)>> = BinaryHeap::new();
    let mut free: BinaryHeap<Reverse<u32>> = BinaryHeap::new();
    let mut rows = 0;
    for r in reads {
        while let Some(&Reverse((end, row))) = busy.peek()
            && end + 1 < r.start
        {
            busy.pop();
            free.push(Reverse(row));
        }
        r.row = free.pop().map_or_else(
            || {
                rows += 1;
                rows - 1
            },
            |Reverse(row)| row,
        );
        busy.push(Reverse((r.end, r.row)));
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mismatches_across_insertion_deletion_and_clip() {
        // 2S 4M 1I 3M 2D 3M; Referenzstelle 100
        let pieces = [
            Piece::Match {
                start: 100,
                len: 4,
                read: 2,
            },
            Piece::Insertion {
                before: 104,
                len: 1,
            },
            Piece::Match {
                start: 104,
                len: 3,
                read: 7,
            },
            Piece::Deletion { start: 107, len: 2 },
            Piece::Match {
                start: 109,
                len: 3,
                read: 10,
            },
        ];
        //           clip AAAA I CCC GGG
        let bases = b"NNACAATCCTGGA";
        // zweite Base des ersten Stücks, dritte des zweiten, dritte des letzten
        let m = mismatches(b"1A4C0^TT2T0", &pieces, bases);
        assert_eq!(m, [(101, b'C'), (106, b'T'), (111, b'A')]);
    }

    #[test]
    fn rows_do_not_overlap() {
        let read = |start, end| Read {
            start,
            end,
            forward: true,
            mapq: 60,
            duplicate: false,
            secondary: false,
            haplotype: None,
            pieces: vec![],
            bases: vec![],
            mismatches: vec![],
            row: 0,
        };
        let mut v = vec![
            read(1, 10),
            read(5, 7),
            read(8, 20),
            read(9, 12),
            read(12, 30),
        ];
        let rows = stack(&mut v);
        assert_eq!(rows, 3);
        for (i, a) in v.iter().enumerate() {
            for b in &v[i + 1..] {
                assert!(a.row != b.row || a.end + 1 < b.start);
            }
        }
    }
}
