//! BAM (und CRAM) lesen, BAM schreiben, mit paralleler BGZF-(De-)Kompression über alle Kerne.
//!
//! Die Arbeit macht das eigene Crate gc-io (pjlabsdev/gc-io, hier als `gcio` eingebunden):
//! eigener Deflate-Entpacker, BGZF-Blöcke wie htslib, CRAM 3.0/3.1 ohne htslib. Gelesen wird
//! BAM oder CRAM (erkannt am Dateianfang); die Datensätze kommen in beiden Fällen als BAM-Bytes.
//! noodles bleibt nur für den Kopf (`sam::Header`), den die Aufrufer weiterreichen.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use noodles::sam;

/// Nutzdaten je BGZF-Block beim Schreiben. 65.495 Byte wie noodles-bgzf 0.52 (mit dem bisher
/// geschrieben wurde), damit neue BAMs byte-gleich zu den alten bleiben. htslib nimmt 65.280.
const BLOCK: usize = 65_495;
/// Stufe der Deflate-Kompression, wenn nichts anderes verlangt ist (wie samtools und noodles).
pub const DEFAULT_LEVEL: u8 = 6;

enum Quelle {
    Bam(gcio::bgzf::MtReader),
    /// Die CRAM und ob eine FASTA mitkam.
    Cram(Box<gcio::cram::MtReader>, bool),
}

/// Lesende Seite: BAM oder CRAM.
pub struct MtReader {
    q: Quelle,
    rec: Vec<u8>,
}

/// Schreibende Seite: BAM mit BGZF auf mehreren Fäden.
pub struct MtWriter {
    w: gcio::bgzf::MtWriter<BufWriter<File>>,
}

impl MtWriter {
    /// Schreibt Bytes unverändert in den BGZF-Strom.
    pub fn get_mut(&mut self) -> &mut impl Write {
        &mut self.w
    }
}

fn kerne(threads: usize) -> usize {
    if threads == 0 {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
    } else {
        threads
    }
}

fn kaputt(e: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e.to_string())
}

fn parse_header(raw: &[u8], refs: &[(String, u32)]) -> io::Result<sam::Header> {
    use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
    use std::num::NonZero;
    // Der Text darf mit NUL aufgefüllt sein; für das Parsen zählt nur der Teil davor.
    let end = raw.iter().position(|&b| b == 0).unwrap_or(raw.len());
    let text = std::str::from_utf8(&raw[..end]).map_err(kaputt)?;
    let mut header: sam::Header = text.parse().map_err(kaputt)?;
    if header.reference_sequences().is_empty() {
        for (name, len) in refs {
            let len = NonZero::new(*len as usize)
                .ok_or_else(|| kaputt(format!("Contig {name} hat Länge 0")))?;
            header.reference_sequences_mut().insert(
                name.as_bytes().to_vec().into(),
                Map::<ReferenceSequence>::new(len),
            );
        }
    } else if header.reference_sequences().len() != refs.len()
        || header
            .reference_sequences()
            .keys()
            .zip(refs)
            .any(|(a, (b, _))| a.as_slice() != b.as_bytes())
    {
        return Err(kaputt(
            "Referenzliste im Kopftext passt nicht zur binären Referenzliste",
        ));
    }
    Ok(header)
}

/// Öffnet eine BAM zum Lesen; `threads == 0` heißt alle Kerne.
/// Fehlt einer CRAM die FASTA, sagt der Fehler, wie es weitergeht.
fn ohne_referenz(e: io::Error, reference: Option<&Path>) -> io::Error {
    if reference.is_none() && e.to_string().contains("GCIO-F001") {
        io::Error::new(
            e.kind(),
            format!("CRAM braucht die Referenz-FASTA, gegen die sie geschrieben wurde ({e})"),
        )
    } else {
        e
    }
}

pub fn open(path: impl AsRef<Path>, threads: usize) -> io::Result<(MtReader, sam::Header)> {
    let (r, h, _) = open_raw(path, threads)?;
    Ok((r, h))
}

/// Öffnet eine BAM oder CRAM und liefert zusätzlich den Kopftext Byte für Byte wie in der
/// Datei. Nötig, wenn eine Datei unverändert weitergegeben wird: die Reihenfolge der
/// Kopfzeilen (z. B. die `@PG`-Kette) bleibt nur über den Rohtext erhalten. CRAM wird ohne
/// Referenz gelesen (eingebettete oder referenzlose CRAMs); fehlt die Referenz, meldet gc-io
/// einen Fehlercode.
pub fn open_raw(
    path: impl AsRef<Path>,
    threads: usize,
) -> io::Result<(MtReader, sam::Header, Vec<u8>)> {
    open_raw_ref(path, None, threads)
}

/// Wie [`open_raw`], mit der FASTA (samt `.fai`), gegen die eine CRAM geschrieben wurde. Bei
/// einer BAM wird `reference` nicht gebraucht. Eine CRAM mit Referenzbasen lässt sich ohne
/// FASTA nicht lesen; der Fehler sagt das dann klar.
pub fn open_raw_ref(
    path: impl AsRef<Path>,
    reference: Option<&Path>,
    threads: usize,
) -> io::Result<(MtReader, sam::Header, Vec<u8>)> {
    let p = path.as_ref();
    let mut magic = [0u8; 4];
    let n = File::open(p)?.read(&mut magic)?;
    if n == 4 && &magic == b"CRAM" {
        let r = gcio::cram::MtReader::open(p, reference, kerne(threads), None)
            .map_err(|e| ohne_referenz(e, reference))?;
        let h = r.header().clone();
        let header = parse_header(&h.text, &h.refs)?;
        return Ok((
            MtReader {
                q: Quelle::Cram(Box::new(r), reference.is_some()),
                rec: Vec::new(),
            },
            header,
            h.text,
        ));
    }
    let file = BufReader::with_capacity(1 << 20, File::open(p)?);
    let mut r = gcio::bgzf::MtReader::new(file, kerne(threads));
    r.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(kaputt("keine BAM (BAM-Kennung fehlt)"));
    }
    let lt = read_u32(&mut r)? as usize;
    let mut raw = vec![0u8; lt];
    r.read_exact(&mut raw)?;
    let n_ref = read_u32(&mut r)? as usize;
    let mut refs = Vec::with_capacity(n_ref.min(1 << 20));
    for _ in 0..n_ref {
        let l = read_u32(&mut r)? as usize;
        let mut name = vec![0u8; l];
        r.read_exact(&mut name)?;
        if name.last() == Some(&0) {
            name.pop();
        }
        let len = read_u32(&mut r)?;
        refs.push((String::from_utf8(name).map_err(kaputt)?, len));
    }
    let header = parse_header(&raw, &refs)?;
    Ok((
        MtReader {
            q: Quelle::Bam(r),
            rec: Vec::new(),
        },
        header,
        raw,
    ))
}

fn read_u32(r: &mut impl Read) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn new_writer(path: impl AsRef<Path>, threads: usize, level: u8) -> io::Result<MtWriter> {
    if level > 9 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Kompressionsstufe muss 0 bis 9 sein",
        ));
    }
    let file = BufWriter::with_capacity(1 << 20, File::create(path)?);
    Ok(MtWriter {
        w: gcio::bgzf::MtWriter::with_block_size(file, kerne(threads), u32::from(level), BLOCK),
    })
}

/// Legt eine BAM zum Schreiben an und schreibt den Kopf (Text aus `header`).
pub fn create(
    path: impl AsRef<Path>,
    header: &sam::Header,
    threads: usize,
) -> io::Result<MtWriter> {
    let mut text = sam::io::Writer::new(Vec::new());
    text.write_header(header)?;
    create_raw(path, header, text.get_ref(), threads)
}

/// Schließt eine BAM sauber ab (letzte Blöcke und BGZF-Endmarke).
pub fn finish(writer: MtWriter) -> io::Result<()> {
    let mut inner = writer.w.finish()?;
    inner.flush()
}

/// Legt eine BAM an und schreibt den Kopftext unverändert (`raw_text`), dazu die
/// binäre Referenzliste aus `header`.
pub fn create_raw(
    path: impl AsRef<Path>,
    header: &sam::Header,
    raw_text: &[u8],
    threads: usize,
) -> io::Result<MtWriter> {
    create_raw_level(path, header, raw_text, threads, DEFAULT_LEVEL)
}

/// Wie [`create_raw`], mit Kompressionsstufe 0 (keine) bis 9 (kleinste Datei). Die Stufe ändert
/// nur die Bytes der Datei, nicht die Sätze.
pub fn create_raw_level(
    path: impl AsRef<Path>,
    header: &sam::Header,
    raw_text: &[u8],
    threads: usize,
    level: u8,
) -> io::Result<MtWriter> {
    let too_long = |_| io::Error::new(io::ErrorKind::InvalidInput, "BAM-Kopf zu groß");
    let mut writer = new_writer(path, threads, level)?;
    let w = &mut writer.w;
    w.write_all(b"BAM\x01")?;
    w.write_all(
        &u32::try_from(raw_text.len())
            .map_err(too_long)?
            .to_le_bytes(),
    )?;
    w.write_all(raw_text)?;
    let refs = header.reference_sequences();
    w.write_all(&u32::try_from(refs.len()).map_err(too_long)?.to_le_bytes())?;
    for (name, map) in refs {
        w.write_all(
            &u32::try_from(name.len() + 1)
                .map_err(too_long)?
                .to_le_bytes(),
        )?;
        w.write_all(name)?;
        w.write_all(&[0])?;
        let len = u32::try_from(usize::from(map.length())).map_err(too_long)?;
        w.write_all(&len.to_le_bytes())?;
    }
    Ok(writer)
}

/// Namen und Längen der Contigs aus dem Kopf, in der Reihenfolge der Contig-Nummern.
pub fn contigs(header: &sam::Header) -> Vec<(String, u64)> {
    header
        .reference_sequences()
        .iter()
        .map(|(name, map)| (name.to_string(), usize::from(map.length()) as u64))
        .collect()
}

/// Legt eine BAM an; der Kopf kommt als SAM-Text (`@SQ`-Zeilen usw.) und wird unverändert
/// geschrieben.
pub fn create_from_text(
    path: impl AsRef<Path>,
    header_text: &str,
    threads: usize,
) -> io::Result<MtWriter> {
    create_from_text_level(path, header_text, threads, DEFAULT_LEVEL)
}

/// Wie [`create_from_text`], mit Kompressionsstufe 0 bis 9.
pub fn create_from_text_level(
    path: impl AsRef<Path>,
    header_text: &str,
    threads: usize,
    level: u8,
) -> io::Result<MtWriter> {
    let header: sam::Header = header_text
        .parse()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    create_raw_level(path, &header, header_text.as_bytes(), threads, level)
}

/// Schreibt fertig kodierte BAM-Sätze (jeder mit seinem Längenfeld vorn) unverändert.
pub fn write_encoded(writer: &mut MtWriter, records: &[u8]) -> io::Result<()> {
    writer.w.write_all(records)
}

/// Liest den nächsten Datensatz roh (mit seinem Längenfeld) und hängt ihn an `out` an.
/// `false` am Ende der Datei. Der Kopf muss schon gelesen sein.
pub fn read_encoded(reader: &mut MtReader, out: &mut Vec<u8>) -> io::Result<bool> {
    let cut = || io::Error::new(io::ErrorKind::UnexpectedEof, "BAM-Datensatz abgeschnitten");
    match &mut reader.q {
        Quelle::Bam(inner) => {
            let mut len = [0u8; 4];
            let mut got = 0;
            while got < 4 {
                let n = inner.read(&mut len[got..])?;
                if n == 0 {
                    break;
                }
                got += n;
            }
            if got == 0 {
                return Ok(false);
            }
            if got < 4 {
                return Err(cut());
            }
            let n = u32::from_le_bytes(len) as usize;
            let start = out.len();
            out.extend_from_slice(&len);
            out.resize(start + 4 + n, 0);
            inner.read_exact(&mut out[start + 4..]).map_err(|_| cut())?;
            Ok(true)
        }
        Quelle::Cram(c, mit_ref) => {
            reader.rec.clear();
            let ja = c
                .read_record(&mut reader.rec)
                .map_err(|e| ohne_referenz(e, mit_ref.then_some(Path::new(""))))?;
            if !ja {
                return Ok(false);
            }
            out.extend_from_slice(&(reader.rec.len() as u32).to_le_bytes());
            out.extend_from_slice(&reader.rec);
            Ok(true)
        }
    }
}

/// Virtuelle Position der Lesestelle: Dateistelle des BGZF-Blocks mal 65.536 plus Stelle im
/// entpackten Block. So verweist ein Index auf Datensätze. Bei CRAM 0 (kein BGZF).
pub fn virtual_position(reader: &MtReader) -> u64 {
    match &reader.q {
        Quelle::Bam(r) => r.virtual_position(),
        Quelle::Cram(..) => 0,
    }
}

/// Liest eine BAM (oder CRAM) und schreibt Kopf und alle Datensätze unverändert als BAM.
/// Grundlage des Rundreise-Tests gegen samtools (M1).
pub fn roundtrip(src: impl AsRef<Path>, dst: impl AsRef<Path>, threads: usize) -> io::Result<u64> {
    let (mut reader, header, raw) = open_raw(src, threads)?;
    let mut writer = create_raw(dst, &header, &raw, threads)?;
    let mut rec = Vec::new();
    let mut n = 0u64;
    loop {
        rec.clear();
        if !read_encoded(&mut reader, &mut rec)? {
            break;
        }
        write_encoded(&mut writer, &rec)?;
        n += 1;
    }
    finish(writer)?;
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::io::Write as _;

    /// Ein unkartierter BAM-Datensatz mit Namen, Sequenz und Qualität (mit Längenfeld).
    fn record(name: &str, seq: &[u8]) -> Vec<u8> {
        let mut r = Vec::new();
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.push((name.len() + 1) as u8);
        r.push(0);
        r.extend_from_slice(&4680u16.to_le_bytes());
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&4u16.to_le_bytes());
        r.extend_from_slice(&(seq.len() as u32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name.as_bytes());
        r.push(0);
        let code = |b: u8| match b {
            b'A' => 1,
            b'C' => 2,
            b'G' => 4,
            b'T' => 8,
            _ => 15,
        };
        for c in seq.chunks(2) {
            r.push(code(c[0]) << 4 | c.get(1).map_or(0, |&b| code(b)));
        }
        r.extend(std::iter::repeat_n(30u8, seq.len()));
        let mut out = (r.len() as u32).to_le_bytes().to_vec();
        out.extend_from_slice(&r);
        out
    }

    #[test]
    fn roundtrip_keeps_records() {
        let dir = std::env::temp_dir().join(format!("gcio-bam-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (a, b) = (dir.join("a.bam"), dir.join("b.bam"));

        let header = sam::Header::default();
        let mut all = Vec::new();
        {
            let mut w = create(&a, &header, 2).unwrap();
            for i in 0..5000 {
                let r = record(&format!("r{i}"), b"ACGTACGT");
                write_encoded(&mut w, &r).unwrap();
                all.extend_from_slice(&r);
            }
            finish(w).unwrap();
        }
        assert_eq!(roundtrip(&a, &b, 3).unwrap(), 5000);

        let read_all = |p: &Path| {
            let (mut r, _) = open(p, 1).unwrap();
            let mut v = Vec::new();
            while read_encoded(&mut r, &mut v).unwrap() {}
            v
        };
        assert_eq!(read_all(&a), all);
        assert_eq!(read_all(&b), all);
        // gleiche Blöcke, gleiche Datei
        assert_eq!(std::fs::read(&a).unwrap(), std::fs::read(&b).unwrap());
        // noodles liest dieselben Sätze (Formatprüfung von außen)
        let mut nr = noodles::bam::io::reader::Builder
            .build_from_path(&a)
            .unwrap();
        let h = nr.read_header().unwrap();
        assert_eq!(nr.record_bufs(&h).count(), 5000);
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn roundtrip_keeps_header_line_order() {
        let dir = std::env::temp_dir().join(format!("gcio-bamhdr-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (a, b) = (dir.join("a.bam"), dir.join("b.bam"));

        // @PG vor @SQ: eine Reihenfolge, die beim Neuaufbau des Kopfes verloren ginge.
        let text =
            b"@HD\tVN:1.6\tSO:coordinate\n@PG\tID:x\tPN:x\n@SQ\tSN:chr1\tLN:1000\n@CO\thallo\n";
        let header: sam::Header = std::str::from_utf8(text).unwrap().parse().unwrap();
        let mut w = create_raw(&a, &header, text, 1).unwrap();
        w.get_mut().flush().unwrap();
        finish(w).unwrap();

        assert_eq!(roundtrip(&a, &b, 2).unwrap(), 0);
        let (_, parsed, raw) = open_raw(&b, 1).unwrap();
        assert_eq!(raw, text);
        assert_eq!(parsed.reference_sequences().len(), 1);
        std::fs::remove_dir_all(dir).ok();
    }

    /// Neue BAMs sind byte-gleich zu dem, was noodles-bgzf 0.52 bisher schrieb, auf jeder Stufe.
    #[test]
    fn same_bytes_as_noodles_writer() {
        for level in 0..=9u8 {
            same_bytes_as_noodles(level);
        }
    }

    fn same_bytes_as_noodles(level: u8) {
        use std::num::NonZero;
        let dir = std::env::temp_dir().join(format!("gcio-bamnood{level}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (a, b) = (dir.join("a.bam"), dir.join("b.bam"));
        let text = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
        let header: sam::Header = text.parse().unwrap();
        let mut recs = Vec::new();
        for i in 0..40000 {
            recs.extend_from_slice(&record(&format!("lesung{i}"), b"ACGTTGCAACGGTT"));
        }
        let mut w = create_from_text_level(&a, text, 3, level).unwrap();
        write_encoded(&mut w, &recs).unwrap();
        finish(w).unwrap();
        {
            let f = BufWriter::new(File::create(&b).unwrap());
            let mut w = noodles::bgzf::io::multithreaded_writer::Builder::default()
                .set_worker_count(NonZero::new(3).unwrap())
                .set_compression_level(
                    noodles::bgzf::io::writer::CompressionLevel::new(level).unwrap(),
                )
                .build_from_writer(f);
            w.write_all(b"BAM\x01").unwrap();
            w.write_all(&(text.len() as u32).to_le_bytes()).unwrap();
            w.write_all(text.as_bytes()).unwrap();
            w.write_all(&1u32.to_le_bytes()).unwrap();
            w.write_all(&5u32.to_le_bytes()).unwrap();
            w.write_all(b"chr1\0").unwrap();
            w.write_all(&1000u32.to_le_bytes()).unwrap();
            let _ = header;
            w.write_all(&recs).unwrap();
            w.finish().unwrap().flush().unwrap();
        }
        assert!(
            std::fs::read(&a).unwrap() == std::fs::read(&b).unwrap(),
            "Stufe {level}"
        );
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn level_out_of_range_is_an_error() {
        let p = std::env::temp_dir().join(format!("gcio-bamstufe-{}.bam", std::process::id()));
        assert!(create_from_text_level(&p, "@HD\tVN:1.6\n", 1, 10).is_err());
        std::fs::remove_file(p).ok();
    }

    /// Eine CRAM 3.1 wird als Eingabe gelesen wie eine BAM: dieselben Sätze wie bei samtools.
    #[test]
    fn cram_input_gives_the_same_records_as_samtools() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let (mut r, header, text) = open_raw(data.join("klein.cram"), 2).unwrap();
        assert_eq!(virtual_position(&r), 0);
        let dir = std::env::temp_dir().join(format!("gcio-cramein-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("k.bam");
        let mut w = create_raw(&out, &header, &text, 2).unwrap();
        let mut rec = Vec::new();
        let mut n = 0;
        while read_encoded(&mut r, &mut rec).unwrap() {
            n += 1;
        }
        write_encoded(&mut w, &rec).unwrap();
        finish(w).unwrap();
        let mut nr = noodles::bam::io::reader::Builder
            .build_from_path(&out)
            .unwrap();
        let h = nr.read_header().unwrap();
        let mut sw = sam::io::Writer::new(Vec::new());
        for b in nr.record_bufs(&h) {
            sw.write_alignment_record(&h, &b.unwrap()).unwrap();
        }
        let got = String::from_utf8(sw.get_ref().clone()).unwrap();
        let want = std::fs::read_to_string(data.join("klein.sam")).unwrap();
        assert_eq!(n, want.lines().count());
        let cols = |s: &str| -> Vec<String> {
            s.lines()
                .map(|l| l.split('\t').take(11).collect::<Vec<_>>().join("\t"))
                .collect()
        };
        assert_eq!(cols(&got), cols(&want));
        std::fs::remove_dir_all(dir).ok();
    }

    /// Ohne FASTA sagt der Fehler bei einer CRAM mit Referenzbasen, was fehlt.
    #[test]
    fn cram_without_reference_error_names_the_reference() {
        let e = ohne_referenz(
            io::Error::other("GCIO-F001: reference chr20 not in the FASTA"),
            None,
        );
        assert!(
            e.to_string().starts_with("CRAM braucht die Referenz-FASTA"),
            "{e}"
        );
        let e = ohne_referenz(io::Error::other("GCIO-F001: x"), Some(Path::new("a.fa")));
        assert!(e.to_string().starts_with("GCIO-F001"), "{e}");
    }

    #[test]
    fn level_changes_bytes_not_records() {
        let dir = std::env::temp_dir().join(format!("gcio-bamstufe-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";
        let mut recs = Vec::new();
        for i in 0..20_000u32 {
            recs.extend(record(&format!("r{i}"), b"ACGTACGTTTGACCA"));
        }
        let write = |p: &Path, level: Option<u8>| {
            let mut w = match level {
                None => create_from_text(p, text, 2).unwrap(),
                Some(l) => create_from_text_level(p, text, 2, l).unwrap(),
            };
            write_encoded(&mut w, &recs).unwrap();
            finish(w).unwrap();
        };
        let (d, l6, l1) = (dir.join("d.bam"), dir.join("6.bam"), dir.join("1.bam"));
        write(&d, None);
        write(&l6, Some(DEFAULT_LEVEL));
        write(&l1, Some(1));
        // Vorgabe und Stufe 6 sind dieselbe Datei
        assert_eq!(std::fs::read(&d).unwrap(), std::fs::read(&l6).unwrap());
        assert_ne!(std::fs::read(&d).unwrap(), std::fs::read(&l1).unwrap());
        let read_all = |p: &Path| {
            let mut r = noodles::bam::io::reader::Builder
                .build_from_path(p)
                .unwrap();
            let h = r.read_header().unwrap();
            r.record_bufs(&h).map(|x| x.unwrap()).collect::<Vec<_>>()
        };
        assert_eq!(read_all(&d), read_all(&l1));
        std::fs::remove_dir_all(dir).ok();
    }
}
