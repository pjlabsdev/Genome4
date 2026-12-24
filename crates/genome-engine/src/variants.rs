//! Varianten mit Wirkung aus der annotierten VCF (anno-wgs, auch VEP: `INFO/CSQ`).
//!
//! Ein ganzes Genom hat knapp 5 Millionen Varianten. Als Liste nützen nur die, zu denen es etwas
//! zu sagen gibt: Wirkung auf ein Transkript (hoch, mittel, gering) oder ein Eintrag in ClinVar.
//! Alle anderen werden gezählt; ihre Umgebung zeigt die Karte. Das Lesen läuft auf allen Kernen
//! und wird neben den Berichten abgelegt ([`CACHE`]), damit es nur einmal nötig ist.

use crate::genes::{Genome, Region};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Mutex};
use std::time::UNIX_EPOCH;

pub const CACHE: &str = "app.variants.json";
/// Steigt, wenn sich [`Variant`] oder die Auswahl ändert; ältere Ablagen gelten dann nicht mehr.
const FORMAT: u32 = 5;
const BLOCK: usize = 4 << 20;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Impact {
    #[default]
    Modifier,
    Low,
    Moderate,
    High,
}

impl Impact {
    fn parse(s: &str) -> Impact {
        match s {
            "HIGH" => Impact::High,
            "MODERATE" => Impact::Moderate,
            "LOW" => Impact::Low,
            _ => Impact::Modifier,
        }
    }
}

/// Einstufung in ClinVar, zusammengefasst. Der Wortlaut steht in [`ClinVar::text`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Class {
    Pathogenic,
    Conflicting,
    Uncertain,
    Benign,
    /// Arzneimittelwirkung, Risikofaktor, Schutz und anderes.
    Other,
}

impl Class {
    fn parse(s: &str) -> Class {
        let s = s.to_ascii_lowercase();
        if s.contains("conflicting") {
            Class::Conflicting
        } else if s.contains("pathogenic") {
            Class::Pathogenic
        } else if s.contains("uncertain") {
            Class::Uncertain
        } else if s.contains("benign") {
            Class::Benign
        } else {
            Class::Other
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ClinVar {
    pub id: String,
    pub class: Class,
    pub text: String,
    pub review: String,
    pub disease: String,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Variant {
    /// Nummer des Chromosoms in [`Genome::contigs`].
    pub contig: usize,
    pub pos: u32,
    pub reference: String,
    pub alt: String,
    pub rsid: String,
    pub gene: String,
    /// Schwerste Folge am gezeigten Transkript, Begriff der Sequence Ontology.
    pub consequence: String,
    pub impact: Impact,
    pub transcript: String,
    /// Das gezeigte Transkript ist MANE Select.
    pub mane: bool,
    pub coding: String,
    pub protein: String,
    /// Schwerere Folge an einem anderen Transkript: Folge, Transkript.
    pub elsewhere: Option<(String, String)>,
    /// Häufigkeit in gnomAD; `None`: dort nicht verzeichnet.
    pub frequency: Option<f32>,
    pub clinvar: Option<ClinVar>,
    pub genotype: String,
    pub homozygous: bool,
    pub depth: Option<u32>,
    pub alt_depth: Option<u32>,
    /// Reads mit einem der Allele (Summe von `AD`), sonst `depth`.
    pub reads: Option<u32>,
    /// Genotypqualität (`GQ`, Phred).
    pub quality: Option<f32>,
    /// Urteil der Variantensuche selbst, wenn sie eins abgibt.
    pub caller: Option<Caller>,
}

/// Was in den Reads gegen den Genotyp spricht (`DOUBT` von call-wgs).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Doubt {
    Share,
    Few,
    Length,
    Near,
    Overlap,
    Copies,
    Quality,
    Depth,
    Misfit,
    /// Ein Grund, den diese Fassung noch nicht kennt, im Wortlaut.
    Other(String),
}

impl Doubt {
    fn parse(s: &str) -> Doubt {
        match s {
            "SHARE" => Doubt::Share,
            "FEW" => Doubt::Few,
            "LENGTH" => Doubt::Length,
            "NEAR" => Doubt::Near,
            "OVERLAP" => Doubt::Overlap,
            "COPIES" => Doubt::Copies,
            "GQ" => Doubt::Quality,
            "DEPTH" => Doubt::Depth,
            "MISFIT" => Doubt::Misfit,
            other => Doubt::Other(other.into()),
        }
    }
}

/// Was call-wgs über einen Fund sagt (`PV`, `PG`, `UNSURE`, `DOUBT` in INFO).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Caller {
    pub unsure: bool,
    /// Wahrscheinlichkeit, dass es die Variante gibt und dass der Genotyp stimmt.
    pub variant: Option<f32>,
    pub genotype: Option<f32>,
    pub doubt: Option<Doubt>,
}

/// Wie gut die Reads den Genotyp belegen.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Support {
    Good,
    /// Tiefe, Qualität oder Anteil liegen unter der Grenze.
    Weak,
    /// Die VCF nennt Tiefe oder Qualität nicht.
    Unstated,
}

/// Grenzen für [`Support::Good`], wo die Variantensuche nichts sagt; dieselben wie in anno-wgs (`funde.rs`).
pub const MIN_DEPTH: u32 = 10;
pub const MIN_QUALITY: f32 = 20.0;
pub const MIN_SHARE: f64 = 0.2;

impl Variant {
    /// Hat eine Wirkung, die sie auch ohne ClinVar in die Liste bringt.
    pub fn has_effect(&self) -> bool {
        self.impact > Impact::Modifier || self.elsewhere.is_some()
    }

    pub fn support(&self) -> Support {
        // Ein teils offener Genotyp (`./1`) nennt nicht beide Kopien.
        if self.genotype.contains('.') {
            return Support::Weak;
        }
        // Die Variantensuche kennt ihre Fehler besser als feste Grenzen.
        if let Some(c) = &self.caller {
            return if c.unsure {
                Support::Weak
            } else {
                Support::Good
            };
        }
        let share = match (self.alt_depth, self.reads) {
            (Some(a), Some(d)) if d > 0 => f64::from(a) / f64::from(d),
            _ => 1.0,
        };
        let weak = self.depth.is_some_and(|d| d < MIN_DEPTH)
            || self.quality.is_some_and(|q| q < MIN_QUALITY)
            || share < MIN_SHARE;
        if weak {
            Support::Weak
        } else if self.depth.is_none() || self.quality.is_none() || self.genotype.is_empty() {
            Support::Unstated
        } else {
            Support::Good
        }
    }

    pub fn region(&self) -> Region {
        let len = self.reference.len() as u32;
        Region {
            contig: self.contig,
            start: self.pos,
            end: self.pos + len.max(1) - 1,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Variants {
    /// Alle Varianten der Probe, auch die nicht aufgeführten.
    pub total: u64,
    /// Allele der Probe, die den Filter der Variantensuche nicht bestanden; nicht in `total`.
    pub filtered: u64,
    pub list: Vec<Variant>,
    /// Die Datei enthält gnomAD- und ClinVar-Angaben.
    pub has_frequency: bool,
    pub has_clinvar: bool,
}

/// Ein Allel in zwei Proben, mit seiner Nummer in deren Listen.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pair {
    First(usize),
    Second(usize),
    Both(usize, usize),
}

/// Zwei Proben nebeneinander, nach Stellen sortiert. Gleich heißt gleiche Stelle,
/// gleiches Referenz- und gleiches anderes Allel.
pub fn pairs(a: &Variants, b: &Variants) -> Vec<Pair> {
    use std::cmp::Ordering::{Equal, Greater, Less};
    type Place<'a> = (usize, u32, &'a str, &'a str);
    fn sorted(v: &Variants) -> Vec<(Place<'_>, usize)> {
        let list = v.list.iter().enumerate();
        let mut k: Vec<_> = list
            .map(|(i, x)| ((x.contig, x.pos, &*x.reference, &*x.alt), i))
            .collect();
        k.sort_unstable();
        k
    }
    let (a, b) = (sorted(a), sorted(b));
    let (mut i, mut j) = (0, 0);
    let mut out = Vec::with_capacity(a.len().max(b.len()));
    loop {
        let order = match (a.get(i), b.get(j)) {
            (Some(x), Some(y)) => x.0.cmp(&y.0),
            (Some(_), None) => Less,
            (None, Some(_)) => Greater,
            (None, None) => return out,
        };
        out.push(match order {
            Less => Pair::First(a[i].1),
            Greater => Pair::Second(b[j].1),
            Equal => Pair::Both(a[i].1, b[j].1),
        });
        i += usize::from(order.is_le());
        j += usize::from(order.is_ge());
    }
}

/// Bei welchem Elternteil eine Variante des Kindes gefunden wurde.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Origin {
    First,
    Second,
    Either,
    Neither,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Inherited {
    pub origin: Origin,
    /// Nummern in den Listen der Eltern.
    pub parents: [Option<usize>; 2],
    /// Die Kopienzahlen passen nicht zu einer Vererbung mit je einer Kopie von jedem Elternteil.
    /// Nur für Chromosom 1 bis 22; „bei keinem gefunden“ ist eine eigene Aussage.
    pub conflict: bool,
}

/// Herkunft jeder Variante des Kindes, in der Reihenfolge seiner Liste.
pub fn family(child: &Variants, a: &Variants, b: &Variants) -> Vec<Inherited> {
    let mut parents = vec![[None; 2]; child.list.len()];
    for (k, parent) in [a, b].into_iter().enumerate() {
        for p in pairs(child, parent) {
            if let Pair::Both(i, j) = p {
                parents[i][k] = Some(j);
            }
        }
    }
    let genome = Genome::grch38();
    let autosome = |v: &Variant| {
        let name = &genome.contigs[v.contig].name;
        name.trim_start_matches("chr").parse::<u8>().is_ok()
    };
    let both = |v: &Variants, i: usize| v.list[i].homozygous;
    let list = child.list.iter().zip(parents);
    list.map(|(v, parents)| {
        let (origin, conflict) = match parents {
            [Some(i), Some(j)] => (Origin::Either, !v.homozygous && both(a, i) && both(b, j)),
            [Some(_), None] => (Origin::First, v.homozygous),
            [None, Some(_)] => (Origin::Second, v.homozygous),
            [None, None] => (Origin::Neither, false),
        };
        Inherited {
            origin,
            parents,
            conflict: conflict && autosome(v),
        }
    })
    .collect()
}

/// Varianten aus `kept`, bei denen beide Kopien eines Gens betroffen sind: dieselbe Variante auf
/// beiden Kopien, von jedem Elternteil eine, oder zwei verschiedene im selben Gen, von denen je
/// eine nur bei einem Elternteil gefunden wurde.
pub fn both_copies(child: &Variants, from: &[Inherited], kept: &[usize]) -> Vec<usize> {
    let mut genes: HashMap<&str, [bool; 2]> = HashMap::new();
    let side = |i: usize| match from[i].origin {
        _ if child.list[i].homozygous || child.list[i].gene.is_empty() => None,
        Origin::First => Some(0),
        Origin::Second => Some(1),
        _ => None,
    };
    for &i in kept {
        if let Some(k) = side(i) {
            genes.entry(&child.list[i].gene).or_default()[k] = true;
        }
    }
    let hit = |&i: &usize| {
        let v = &child.list[i];
        v.homozygous && from[i].origin == Origin::Either
            || side(i).is_some() && genes.get(&*v.gene) == Some(&[true; 2])
    };
    kept.iter().copied().filter(hit).collect()
}

#[derive(Debug, thiserror::Error)]
pub enum VariantsError {
    #[error("{0}")]
    Io(#[from] io::Error),
    #[error("{0}: no annotation (INFO/CSQ)")]
    NoAnnotation(PathBuf),
    #[error("{0}: not GRCh38")]
    OtherAssembly(PathBuf),
}

#[derive(Serialize, Deserialize)]
struct Cached {
    format: u32,
    size: u64,
    modified: u64,
    variants: Variants,
}

fn stamp(path: &Path) -> io::Result<(u64, u64)> {
    let m = std::fs::metadata(path).map_err(|e| crate::at(path, e))?;
    let t = m.modified()?.duration_since(UNIX_EPOCH).unwrap_or_default();
    Ok((m.len(), t.as_millis() as u64))
}

/// Liest die Ablage oder, wenn sie fehlt oder nicht mehr passt, die VCF.
pub fn load(path: &Path, dir: &Path, progress: &Progress) -> Result<Variants, VariantsError> {
    let (size, modified) = stamp(path)?;
    let cache = dir.join(CACHE);
    let known = std::fs::read(&cache)
        .ok()
        .and_then(|b| serde_json::from_slice::<Cached>(&b).ok())
        .filter(|c| (c.format, c.size, c.modified) == (FORMAT, size, modified));
    if let Some(c) = known {
        return Ok(c.variants);
    }
    let variants = scan(path, progress)?;
    let c = Cached {
        format: FORMAT,
        size,
        modified,
        variants,
    };
    // Ein schreibgeschützter Ordner kostet nur Zeit beim nächsten Öffnen.
    if let Ok(b) = serde_json::to_vec(&c) {
        let _ = crate::write_atomic(&cache, &b);
    }
    Ok(c.variants)
}

/// Verbindung zum lesenden Faden.
#[derive(Debug, Default)]
pub struct Progress {
    /// Gelesene Bytes der Datei.
    pub read: AtomicU64,
    /// Bricht das Lesen ab, wenn das Ergebnis niemand mehr braucht.
    pub stop: AtomicBool,
}

struct Counting<'a, R> {
    inner: R,
    count: &'a Progress,
}

impl<R: Read> Read for Counting<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.count.stop.load(Ordering::Relaxed) {
            return Err(io::Error::other("stopped"));
        }
        let n = self.inner.read(buf)?;
        self.count.read.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

/// Spalten von `CSQ` und was im Kopf steht.
#[derive(Clone, Debug, Default)]
struct Layout {
    csq: Vec<String>,
    frequency: bool,
    clinvar: bool,
    other_assembly: bool,
}

impl Layout {
    fn line(&mut self, line: &str) {
        if line.starts_with("##INFO=<ID=CSQ,") {
            if let Some((_, f)) = line.split_once("Format: ") {
                let f = f.trim_end_matches(['>', '"', '\r']);
                self.csq = f.split('|').map(|x| x.trim().to_string()).collect();
            }
        } else if line.starts_with("##INFO=<ID=gnomAD_AF,") {
            self.frequency = true;
        } else if line.starts_with("##INFO=<ID=ClinVar_CLNSIG,") {
            self.clinvar = true;
        } else if let Some(c) = line.strip_prefix("##contig=<ID=") {
            let g = Genome::grch38();
            let name = c.split([',', '>']).next().unwrap_or("");
            let length = c
                .split_once("length=")
                .and_then(|(_, l)| l.split([',', '>']).next()?.parse::<u32>().ok());
            if let (Some(i), Some(l)) = (g.contig(name), length)
                && i < 24
                && g.contigs[i].length != l
            {
                self.other_assembly = true;
            }
        }
    }

    fn column(&self, name: &str) -> usize {
        self.csq
            .iter()
            .position(|c| c == name)
            .unwrap_or(usize::MAX)
    }
}

struct Columns {
    allele: usize,
    consequence: usize,
    impact: usize,
    symbol: usize,
    feature: usize,
    biotype: usize,
    coding: usize,
    protein: usize,
    canonical: usize,
    mane: usize,
    clinical: usize,
}

pub fn scan(path: &Path, progress: &Progress) -> Result<Variants, VariantsError> {
    let file = File::open(path).map_err(|e| crate::at(path, e))?;
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    // Auspacken und Auswerten teilen sich die Kerne; keiner der beiden Teile darf warten müssen.
    let workers =
        std::num::NonZero::new(cores.div_ceil(2)).unwrap_or(std::num::NonZero::<usize>::MIN);
    let counted = Counting {
        inner: file,
        count: progress,
    };
    let plain = path.extension().is_none_or(|e| e != "gz" && e != "bgz");
    std::thread::scope(|scope| {
        let mut input: Box<dyn Read> = if plain {
            Box::new(counted)
        } else {
            Box::new(Bgzf::new(scope, counted, workers))
        };
        read(path, &mut *input, workers.get())
    })
}

/// Entpackt BGZF auf mehreren Kernen und liefert die Blöcke in ihrer Reihenfolge.
struct Bgzf {
    ready: std::sync::mpsc::Receiver<std::sync::mpsc::Receiver<io::Result<Vec<u8>>>>,
    block: Vec<u8>,
    at: usize,
}

impl Bgzf {
    fn new<'s, 'e, R: Read + Send + 's>(
        scope: &'s std::thread::Scope<'s, 'e>,
        mut input: R,
        workers: std::num::NonZero<usize>,
    ) -> Bgzf {
        type Job = (Vec<u8>, std::sync::mpsc::SyncSender<io::Result<Vec<u8>>>);
        let (jobs, todo) = sync_channel::<Job>(workers.get() * 2);
        let todo = Arc::new(Mutex::new(todo));
        let (order, ready) = sync_channel(workers.get() * 4);
        for _ in 0..workers.get() {
            let todo = todo.clone();
            scope.spawn(move || {
                loop {
                    let job = todo.lock().map(|t| t.recv());
                    let Ok(Ok((packed, back))) = job else { return };
                    let _ = back.send(unpack(&packed));
                }
            });
        }
        scope.spawn(move || {
            loop {
                let members = match members(&mut input) {
                    Ok(m) if m.is_empty() => return,
                    m => m,
                };
                let (back, result) = sync_channel(1);
                if order.send(result).is_err() {
                    return;
                }
                match members {
                    Ok(m) => {
                        if jobs.send((m, back)).is_err() {
                            return;
                        }
                    }
                    Err(e) => {
                        let _ = back.send(Err(e));
                        return;
                    }
                }
            }
        });
        Bgzf {
            ready,
            block: Vec::new(),
            at: 0,
        }
    }
}

/// Bis zu 64 ganze BGZF-Blöcke am Stück; leer am Ende der Datei.
fn members(input: &mut impl Read) -> io::Result<Vec<u8>> {
    let bad = |t: &str| io::Error::new(io::ErrorKind::InvalidData, t.to_string());
    let mut out = Vec::with_capacity(1 << 20);
    for _ in 0..64 {
        let start = out.len();
        // Fester Kopf: 12 Byte, dann XLEN Byte Zusatzfelder mit der Blockgröße in `BC`.
        input.by_ref().take(12).read_to_end(&mut out)?;
        if out.len() == start {
            break;
        }
        let head = &out[start..];
        if head.len() < 12 || head[..2] != [0x1f, 0x8b] || head[3] & 4 == 0 {
            return Err(bad("not a BGZF file"));
        }
        let extra = usize::from(u16::from_le_bytes([head[10], head[11]]));
        input.by_ref().take(extra as u64).read_to_end(&mut out)?;
        let mut fields = out.get(start + 12..start + 12 + extra).unwrap_or(&[]);
        let mut size = None;
        while let [a, b, l0, l1, rest @ ..] = fields {
            let l = usize::from(u16::from_le_bytes([*l0, *l1]));
            if (*a, *b, l) == (b'B', b'C', 2) && rest.len() >= 2 {
                size = Some(usize::from(u16::from_le_bytes([rest[0], rest[1]])) + 1);
            }
            fields = rest.get(l..).unwrap_or(&[]);
        }
        let left = size
            .and_then(|s| s.checked_sub(12 + extra))
            .ok_or_else(|| bad("not a BGZF file"))?;
        if input.by_ref().take(left as u64).read_to_end(&mut out)? < left {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
    }
    Ok(out)
}

fn unpack(packed: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::with_capacity(packed.len() * 6);
    flate2::bufread::MultiGzDecoder::new(packed).read_to_end(&mut out)?;
    Ok(out)
}

impl Read for Bgzf {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while self.at == self.block.len() {
            let Ok(next) = self.ready.recv() else {
                return Ok(0);
            };
            self.block = next
                .recv()
                .map_err(|_| io::Error::other("a worker stopped"))??;
            self.at = 0;
        }
        let n = buf.len().min(self.block.len() - self.at);
        buf[..n].copy_from_slice(&self.block[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

fn read(path: &Path, input: &mut dyn Read, workers: usize) -> Result<Variants, VariantsError> {
    let mut rest: Vec<u8> = Vec::new();
    let mut layout = Layout::default();
    let mut more = true;
    // Kopf: bis zur ersten Zeile ohne `#`.
    let body = loop {
        more &= fill(input, &mut rest)?;
        let mut at = 0;
        let mut found = None;
        while let Some(n) = memchr(&rest[at..]) {
            if rest[at] != b'#' {
                found = Some(at);
                break;
            }
            layout.line(&String::from_utf8_lossy(&rest[at..at + n]));
            at += n + 1;
        }
        rest.drain(..found.unwrap_or(at));
        if found.is_some() || !more {
            break found.is_some();
        }
    };
    if layout.other_assembly {
        return Err(VariantsError::OtherAssembly(path.into()));
    }
    if layout.csq.is_empty() {
        return Err(VariantsError::NoAnnotation(path.into()));
    }
    let mut out = Variants {
        has_frequency: layout.frequency,
        has_clinvar: layout.clinvar,
        ..Variants::default()
    };
    if !body {
        return Ok(out);
    }
    let columns = Columns {
        allele: layout.column("ALLELE_NUM"),
        consequence: layout.column("Consequence"),
        impact: layout.column("IMPACT"),
        symbol: layout.column("SYMBOL"),
        feature: layout.column("Feature"),
        biotype: layout.column("BIOTYPE"),
        coding: layout.column("HGVSc"),
        protein: layout.column("HGVSp"),
        canonical: layout.column("CANONICAL"),
        mane: layout.column("MANE_SELECT"),
        clinical: layout.column("MANE_PLUS_CLINICAL"),
    };
    let done: Mutex<Vec<(usize, Tally, Vec<Variant>)>> = Mutex::default();
    let (jobs, todo) = sync_channel::<(usize, Vec<u8>)>(workers * 2);
    let todo = Mutex::new(todo);
    std::thread::scope(|s| -> io::Result<()> {
        for _ in 0..workers {
            s.spawn(|| {
                loop {
                    let job = todo.lock().map(|t| t.recv());
                    let Ok(Ok((n, text))) = job else { return };
                    let (mut tally, mut list) = (Tally::default(), Vec::new());
                    for line in text.split(|&b| b == b'\n') {
                        parse_line(line, &columns, &mut tally, &mut list);
                    }
                    if let Ok(mut d) = done.lock() {
                        d.push((n, tally, list));
                    }
                }
            });
        }
        let jobs = jobs;
        let mut n = 0;
        loop {
            if more {
                more = fill(input, &mut rest)?;
            }
            // Nur ganze Zeilen weitergeben; am Ende auch eine ohne Zeilenende.
            let end = if more {
                match rest.iter().rposition(|&b| b == b'\n') {
                    Some(e) => e + 1,
                    None => continue,
                }
            } else {
                rest.len()
            };
            let tail = rest.split_off(end);
            let _ = jobs.send((n, std::mem::replace(&mut rest, tail)));
            n += 1;
            if !more {
                return Ok(());
            }
        }
    })?;
    let mut blocks = done.into_inner().unwrap_or_default();
    blocks.sort_by_key(|b| b.0);
    for (_, tally, list) in blocks {
        out.total += tally.total;
        out.filtered += tally.filtered;
        out.list.extend(list);
    }
    Ok(out)
}

/// Hängt bis zu [`BLOCK`] Bytes an; `false` am Ende der Datei.
fn fill(input: &mut dyn Read, buf: &mut Vec<u8>) -> io::Result<bool> {
    let n = input.take(BLOCK as u64).read_to_end(buf)?;
    Ok(n == BLOCK)
}

fn memchr(b: &[u8]) -> Option<usize> {
    b.iter().position(|&c| c == b'\n')
}

struct Info<'a> {
    csq: &'a str,
    rsid: &'a str,
    frequency: &'a str,
    clinvar: [&'a str; 4],
    caller: Option<Caller>,
}

fn info(text: &str) -> Info<'_> {
    let mut i = Info {
        csq: "",
        rsid: "",
        frequency: "",
        clinvar: [""; 4],
        caller: None,
    };
    let none = || Caller {
        unsure: false,
        variant: None,
        genotype: None,
        doubt: None,
    };
    for field in text.split(';') {
        let (k, v) = field.split_once('=').unwrap_or((field, ""));
        match k {
            "CSQ" => i.csq = v,
            "dbSNP" => i.rsid = v,
            "gnomAD_AF" => i.frequency = v,
            "UNSURE" => i.caller.get_or_insert_with(none).unsure = true,
            "PV" => i.caller.get_or_insert_with(none).variant = v.parse().ok(),
            "PG" => i.caller.get_or_insert_with(none).genotype = v.parse().ok(),
            "DOUBT" => {
                let c = i.caller.get_or_insert_with(none);
                (c.unsure, c.doubt) = (true, Some(Doubt::parse(v)));
            }
            "ClinVar_ID" => i.clinvar[0] = v,
            "ClinVar_CLNSIG" => i.clinvar[1] = v,
            "ClinVar_CLNREVSTAT" => i.clinvar[2] = v,
            "ClinVar_CLNDN" => i.clinvar[3] = v,
            _ => {}
        }
    }
    i
}

/// Wert eines Allels in einem Feld mit `Number=A`.
fn nth(v: &str, allele: usize) -> Option<&str> {
    v.split(',')
        .nth(allele)
        .filter(|x| !x.is_empty() && *x != ".")
}

fn decode(s: &str) -> String {
    s.replace("%3D", "=").replace("%2C", ",").replace('_', " ")
}

/// Gezählte Allele: mit bestandenem Filter und ohne.
#[derive(Clone, Copy, Debug, Default)]
struct Tally {
    total: u64,
    filtered: u64,
}

fn parse_line(line: &[u8], columns: &Columns, tally: &mut Tally, out: &mut Vec<Variant>) {
    let Ok(line) = std::str::from_utf8(line) else {
        return;
    };
    let line = line.trim_end_matches('\r');
    if line.is_empty() {
        return;
    }
    let mut t = line.split('\t');
    let mut next = || t.next().unwrap_or("");
    let (chrom, pos, id, reference, alts) = (next(), next(), next(), next(), next());
    let (_qual, filter, info_text, format, sample) = (next(), next(), next(), next(), next());
    let mut keys = format.split(':');
    let value = |name: &str, keys: &mut std::str::Split<'_, char>| {
        let i = keys.position(|k| k == name)?;
        sample.split(':').nth(i).filter(|v| *v != ".")
    };
    let genotype = value("GT", &mut keys).unwrap_or("");
    let called: Vec<Option<usize>> = genotype.split(['/', '|']).map(|a| a.parse().ok()).collect();
    // Ohne Spalte einer Probe zählt jedes Allel.
    let present = |allele: usize| sample.is_empty() || called.contains(&Some(allele + 1));
    let mine: Vec<usize> = alts
        .split(',')
        .enumerate()
        .filter(|(i, a)| present(*i) && *a != "." && *a != "*")
        .map(|(i, _)| i)
        .collect();
    if mine.is_empty() {
        return;
    }
    let count = mine.len() as u64;
    if !matches!(filter, "PASS" | "." | "") {
        tally.filtered += count;
        return;
    }
    tally.total += count;
    let i = info(info_text);
    let telling = ["|HIGH|", "|MODERATE|", "|LOW|"];
    if i.clinvar[1].is_empty() && !telling.iter().any(|x| i.csq.contains(x)) {
        return;
    }
    let (Some(contig), Ok(pos)) = (Genome::grch38().contig(chrom), pos.parse()) else {
        return;
    };
    let single = !alts.contains(',');
    let depth = value("DP", &mut format.split(':')).and_then(|x| x.parse().ok());
    let counts = value("AD", &mut format.split(':'));
    let all = counts.and_then(|x| x.split(',').map(|n| n.parse::<u32>().ok()).sum());
    for allele in mine {
        let clinvar = nth(i.clinvar[1], allele).map(|sig| {
            let get = |k: usize| nth(i.clinvar[k], allele).map(decode).unwrap_or_default();
            ClinVar {
                id: get(0),
                class: Class::parse(sig),
                text: decode(sig),
                review: get(2),
                disease: get(3).replace('|', ", "),
            }
        });
        let mut v = Variant {
            contig,
            pos,
            reference: reference.into(),
            alt: alts.split(',').nth(allele).unwrap_or("").into(),
            rsid: nth(i.rsid, allele)
                .or(Some(id).filter(|x| x.starts_with("rs")))
                .unwrap_or("")
                .replace('&', ", "),
            clinvar,
            frequency: nth(i.frequency, allele).and_then(|x| x.parse().ok()),
            genotype: genotype.into(),
            homozygous: called.len() > 1 && called.iter().all(|c| *c == Some(allele + 1)),
            depth,
            alt_depth: counts.and_then(|x| x.split(',').nth(allele + 1)?.parse().ok()),
            reads: all.or(depth),
            caller: i.caller.clone(),
            quality: value("GQ", &mut format.split(':')).and_then(|x| x.parse().ok()),
            ..Variant::default()
        };
        effect(&mut v, i.csq, columns, (!single).then_some(allele + 1));
        if v.clinvar.is_some() || v.has_effect() {
            out.push(v);
        }
    }
}

/// Wählt das Transkript für die Anzeige: MANE vor kanonisch vor den übrigen, darin die schwerste
/// Folge. Trifft ein anderes Transkript schwerer, steht das in `elsewhere`.
fn effect(v: &mut Variant, csq: &str, c: &Columns, allele: Option<usize>) {
    struct Best<'a> {
        rank: (u8, Impact, usize),
        fields: Vec<&'a str>,
    }
    let mut best: Option<Best> = None;
    let mut worst: Option<(Impact, usize, &str, &str)> = None;
    for entry in csq.split(',').filter(|e| !e.is_empty()) {
        let f: Vec<&str> = entry.split('|').collect();
        let get = |i: usize| f.get(i).copied().unwrap_or("");
        if allele.is_some_and(|a| get(c.allele).parse() != Ok(a)) {
            continue;
        }
        let impact = Impact::parse(get(c.impact));
        let (term, severity) = severest(get(c.consequence));
        let feature = get(c.feature);
        // Transkripte ohne vollständigen Leserahmen (nonsense-mediated decay) sind kein Maßstab.
        let kind = match get(c.biotype) {
            _ if !get(c.mane).is_empty() || !get(c.clinical).is_empty() => 3,
            "protein_coding" if get(c.canonical) == "YES" => 2,
            "protein_coding" => 1,
            _ => 0,
        };
        if impact > Impact::Modifier
            && kind > 0
            && worst.is_none_or(|w| (impact, severity) > (w.0, w.1))
        {
            worst = Some((impact, severity, term, feature));
        }
        // Eine Folge ohne Wirkung am MANE-Transkript des einen Gens verdeckt nicht die Wirkung am
        // MANE-Transkript des Nachbargens.
        let rank = (kind, impact, severity);
        if best.as_ref().is_none_or(|b| rank > b.rank) {
            best = Some(Best { rank, fields: f });
        }
    }
    let Some(b) = best else { return };
    let get = |i: usize| b.fields.get(i).copied().unwrap_or("");
    v.gene = get(c.symbol).into();
    v.consequence = severest(get(c.consequence)).0.into();
    v.impact = b.rank.1;
    v.transcript = get(c.feature).into();
    v.mane = !get(c.mane).is_empty();
    let short = |s: &str| s.rsplit_once(':').map_or(s, |x| x.1).replace("%3D", "=");
    v.coding = short(get(c.coding));
    v.protein = short(get(c.protein));
    v.elsewhere = worst
        .filter(|w| w.0 > v.impact)
        .map(|w| (w.2.into(), w.3.into()));
}

/// Folgen nach Schwere, Reihenfolge von Ensembl; vorn die leichteste.
pub const CONSEQUENCES: [&str; 41] = [
    "sequence_variant",
    "intergenic_variant",
    "regulatory_region_variant",
    "regulatory_region_amplification",
    "regulatory_region_ablation",
    "TF_binding_site_variant",
    "TFBS_amplification",
    "TFBS_ablation",
    "downstream_gene_variant",
    "upstream_gene_variant",
    "coding_transcript_variant",
    "non_coding_transcript_variant",
    "NMD_transcript_variant",
    "intron_variant",
    "non_coding_transcript_exon_variant",
    "3_prime_UTR_variant",
    "5_prime_UTR_variant",
    "mature_miRNA_variant",
    "coding_sequence_variant",
    "synonymous_variant",
    "stop_retained_variant",
    "start_retained_variant",
    "incomplete_terminal_codon_variant",
    "splice_polypyrimidine_tract_variant",
    "splice_donor_region_variant",
    "splice_region_variant",
    "splice_donor_5th_base_variant",
    "protein_altering_variant",
    "missense_variant",
    "inframe_deletion",
    "inframe_insertion",
    "feature_truncation",
    "feature_elongation",
    "transcript_amplification",
    "start_lost",
    "stop_lost",
    "frameshift_variant",
    "stop_gained",
    "splice_donor_variant",
    "splice_acceptor_variant",
    "transcript_ablation",
];

fn severest(terms: &str) -> (&str, usize) {
    terms
        .split('&')
        .map(|t| {
            let s = CONSEQUENCES.iter().position(|c| *c == t).unwrap_or(0);
            (t, s)
        })
        .max_by_key(|x| x.1)
        .unwrap_or(("", 0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    const HEAD: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr19,length=58617616>\n\
        ##INFO=<ID=gnomAD_AF,Number=A,Type=Float,Description=\"x\">\n\
        ##INFO=<ID=ClinVar_CLNSIG,Number=A,Type=String,Description=\"x\">\n\
        ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations. Format: Allele|Consequence|IMPACT|SYMBOL|Feature|BIOTYPE|HGVSc|HGVSp|ALLELE_NUM|CANONICAL|MANE_SELECT|MANE_PLUS_CLINICAL\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n";

    fn scan_text(name: &str, text: &str) -> Result<Variants, VariantsError> {
        let path = std::env::temp_dir().join(format!("var-{name}-{}.vcf", std::process::id()));
        std::fs::write(&path, text).unwrap();
        let r = scan(&path, &Progress::default());
        std::fs::remove_file(&path).unwrap();
        r
    }

    #[test]
    fn transcript_allele_and_clinvar() {
        let body = "chr19\t44908822\t.\tC\tT\t50\tPASS\tCSQ=T|missense_variant&splice_region_variant|MODERATE|APOE|ENST1|protein_coding|ENST1:c.526C>T|ENSP1:p.Arg176Cys|1|YES|NM_1|,T|stop_gained|HIGH|APOE|ENST2|protein_coding|||1|||,T|upstream_gene_variant|MODIFIER|APOC1|ENST3|protein_coding|||1|YES|NM_2|;gnomAD_AF=0.07;ClinVar_ID=17848;ClinVar_CLNSIG=Conflicting_classifications_of_pathogenicity;ClinVar_CLNDN=A_b|C%2C_d\tGT:AD:DP\t0/1:14,16:30\n\
            chr19\t100\t.\tA\tG,T\t50\tPASS\tCSQ=G|synonymous_variant|LOW|X|E1|protein_coding||E1:p.Ala1%3D|1|YES||,T|missense_variant|MODERATE|X|E1|protein_coding|||2|YES||\tGT\t2|2\n\
            chr19\t200\t.\tA\tG\t50\tPASS\tCSQ=G|intron_variant|MODIFIER|X|E1|protein_coding|||1|YES||\tGT\t0/1\n\
            chr19\t300\t.\tA\tG\t50\tLowQual\tCSQ=G|missense_variant|MODERATE|X|E1|protein_coding|||1|YES||\tGT\t0/1\n\
            chr19\t400\t.\tA\tG\t50\tPASS\tCSQ=G|missense_variant|MODERATE|X|E1|protein_coding|||1|YES||\tGT\t0/0\n";
        let v = scan_text("a", &(HEAD.to_string() + body)).unwrap();
        assert!(v.has_clinvar && v.has_frequency);
        assert_eq!((v.total, v.filtered, v.list.len()), (3, 1, 2));
        let a = &v.list[0];
        assert_eq!(
            (a.gene.as_str(), a.protein.as_str()),
            ("APOE", "p.Arg176Cys")
        );
        assert_eq!(a.consequence, "missense_variant");
        assert_eq!(a.elsewhere, Some(("stop_gained".into(), "ENST2".into())));
        assert!(a.mane && !a.homozygous);
        assert_eq!((a.depth, a.alt_depth), (Some(30), Some(16)));
        let c = a.clinvar.as_ref().unwrap();
        assert_eq!(
            (c.class, c.disease.as_str()),
            (Class::Conflicting, "A b, C, d")
        );
        let b = &v.list[1];
        assert_eq!((b.alt.as_str(), b.impact), ("T", Impact::Moderate));
        assert!(b.homozygous && b.clinvar.is_none());
    }

    #[test]
    fn bgzf_in_order_and_the_same_as_plain() {
        let line = |i: u32| {
            format!(
                "chr19\t{i}\t.\tA\tG\t50\tPASS\tCSQ=G|missense_variant|MODERATE|X|E1|protein_coding|||1|YES||\tGT\t0/1\n"
            )
        };
        let text: String = HEAD.to_string() + &(1..40_000).map(line).collect::<String>();
        let dir = std::env::temp_dir().join(format!("var-bgzf-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("x.vcf.gz");
        let mut w = noodles::bgzf::io::Writer::new(File::create(&path).unwrap());
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap();
        let read = Progress::default();
        let v = load(&path, &dir, &read).unwrap();
        assert_eq!(
            read.read.load(Ordering::Relaxed),
            path.metadata().unwrap().len()
        );
        assert_eq!(v, scan_text("b", &text).unwrap());
        assert_eq!(v.list.len(), 39_999);
        assert!(v.list.windows(2).all(|w| w[0].pos < w[1].pos));
        // zweites Mal aus der Ablage, ohne die VCF zu lesen
        let again = Progress::default();
        assert_eq!(load(&path, &dir, &again).unwrap(), v);
        assert_eq!(again.read.load(Ordering::Relaxed), 0);
        // abgeschnittene Datei: Fehler, kein halbes Ergebnis
        let b = std::fs::read(&path).unwrap();
        std::fs::write(&path, &b[..b.len() / 2]).unwrap();
        assert!(load(&path, &dir, &Progress::default()).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn two_samples_side_by_side() {
        let of = |all: &[(u32, &str)]| Variants {
            list: all
                .iter()
                .map(|(pos, alt)| Variant {
                    pos: *pos,
                    reference: "A".into(),
                    alt: (*alt).into(),
                    ..Variant::default()
                })
                .collect(),
            ..Variants::default()
        };
        let a = of(&[(10, "C"), (20, "T"), (20, "G"), (40, "C")]);
        let b = of(&[(10, "C"), (20, "G"), (30, "C")]);
        let want = [
            Pair::Both(0, 0),
            Pair::Both(2, 1),
            Pair::First(1),
            Pair::Second(2),
            Pair::First(3),
        ];
        assert_eq!(pairs(&a, &b), want);
        assert_eq!(pairs(&of(&[]), &of(&[])), []);
    }

    #[test]
    fn child_and_parents() {
        // Stelle, Gen, beide Kopien; Chromosom 1, ab Stelle 1000 Chromosom X.
        let of = |all: &[(u32, &str, bool)]| Variants {
            list: all
                .iter()
                .map(|&(pos, gene, homozygous)| Variant {
                    contig: if pos < 1000 { 0 } else { 22 },
                    pos,
                    gene: gene.into(),
                    homozygous,
                    ..Variant::default()
                })
                .collect(),
            ..Variants::default()
        };
        assert_eq!(Genome::grch38().contigs[22].name, "chrX");
        let child = of(&[
            (10, "G1", false),
            (20, "G1", false),
            (30, "G2", true),
            (40, "G2", false),
            (50, "G3", true),
            (60, "G3", false),
            (70, "", false),
            (80, "", false),
            (1000, "G4", true),
        ]);
        let a = of(&[
            (10, "G1", false),
            (30, "G2", false),
            (50, "G3", false),
            (60, "G3", true),
            (70, "", false),
            (1000, "G4", false),
        ]);
        let b = of(&[
            (20, "G1", true),
            (30, "G2", false),
            (60, "G3", true),
            (80, "", false),
        ]);
        let from = family(&child, &a, &b);
        use Origin::*;
        let want = [
            (First, false),
            (Second, false),
            (Either, false),
            (Neither, false),
            (First, true),
            (Either, true),
            (First, false),
            (Second, false),
            // Ein Sohn hat sein einziges X von der Mutter.
            (First, false),
        ];
        let got: Vec<_> = from.iter().map(|x| (x.origin, x.conflict)).collect();
        assert_eq!(got, want);
        assert_eq!(from[5].parents, [Some(3), Some(2)]);
        let all: Vec<usize> = (0..child.list.len()).collect();
        assert_eq!(both_copies(&child, &from, &all), [0, 1, 2]);
        // Ist der Partner ausgefiltert, bleibt ein Treffer allein.
        assert_eq!(both_copies(&child, &from, &all[1..]), [2]);
    }

    #[test]
    fn unsuitable_files() {
        let plain = "##fileformat=VCFv4.2\n#CHROM\tPOS\nchr1\t1\t.\tA\tG\t.\t.\t.\n";
        let e = scan_text("c", plain).unwrap_err();
        assert!(matches!(e, VariantsError::NoAnnotation(_)));
        let old = HEAD.replace("58617616", "59128983");
        let e = scan_text("d", &old).unwrap_err();
        assert!(matches!(e, VariantsError::OtherAssembly(_)));
    }

    #[test]
    fn a_genotype_with_few_or_poor_reads_is_weak() {
        let of = |format: &str, sample: &str| {
            let line = format!(
                "chr19\t100\t.\tA\tG\t50\tPASS\tCSQ=G|missense_variant|MODERATE|X|E1|protein_coding|||1|YES||\t{format}\t{sample}\n"
            );
            let v = scan_text("beleg", &(HEAD.to_string() + &line)).unwrap();
            v.list[0].support()
        };
        for (sample, want) in [
            ("0/1:14,16:30:99", Support::Good),
            ("0/1:5,5:10:20", Support::Good),
            ("0/1:5,4:9:99", Support::Weak),
            ("0/1:14,16:30:19", Support::Weak),
            ("0/1:41,10:51:99", Support::Weak),
            ("./1:0,30:30:99", Support::Weak),
            ("0/1:14,16:30:.", Support::Unstated),
        ] {
            assert_eq!(of("GT:AD:DP:GQ", sample), want, "{sample}");
        }
        assert_eq!(of("GT", "0/1"), Support::Unstated);
    }

    #[test]
    fn the_caller_decides_what_is_unsure() {
        let of = |mark: &str, sample: &str| {
            let line = format!(
                "chr19\t100\t.\tA\tG\t50\tPASS\t{mark};CSQ=G|missense_variant|MODERATE|X|E1|protein_coding|||1|YES||\tGT:AD:DP:GQ\t{sample}\n"
            );
            scan_text("urteil", &(HEAD.to_string() + &line))
                .unwrap()
                .list
                .remove(0)
        };
        let v = of("PV=0.9800;PG=0.9971;UNSURE", "0/1:14,16:30:99");
        assert_eq!(v.support(), Support::Weak);
        let c = v.caller.unwrap();
        assert_eq!((c.variant, c.genotype), (Some(0.98), Some(0.9971)));
        assert_eq!(c.doubt, None);
        for (name, doubt) in [
            ("OVERLAP", Some(Doubt::Overlap)),
            ("COPIES", Some(Doubt::Copies)),
            ("GQ", Some(Doubt::Quality)),
            ("SPAETER", Some(Doubt::Other("SPAETER".into()))),
        ] {
            let mark = format!("PV=0.9990;PG=0.9990;UNSURE;DOUBT={name}");
            let v = of(&mark, "0/1:14,16:30:99");
            assert_eq!(v.support(), Support::Weak, "{name}");
            assert_eq!(v.caller.unwrap().doubt, doubt, "{name}");
        }
        // Sicher trotz neun Reads: feste Grenzen gelten nur ohne Urteil.
        let v = of("PV=0.9990;PG=0.9990", "0/1:5,4:9:18");
        assert_eq!(v.support(), Support::Good);
        assert_eq!(of("X=1", "0/1:5,4:9:18").support(), Support::Weak);
    }
}
