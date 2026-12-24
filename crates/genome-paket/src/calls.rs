//! Startet `genome run` mit den eingepackten Programmen auf einer winzigen Probe. Fällt ein
//! Aufruf auf, den ein Werkzeug nicht (mehr) versteht, wird das Paket nicht fertig.
//!
//! Die Datenbanken sind Attrappen, denn die echten haben viele GB. Deshalb darf ein Schritt
//! scheitern, aber nur mit genau dem Fehlercode in [`DATA_ERRORS`]: Er belegt, dass das Werkzeug
//! seinen Aufruf angenommen hat und erst an Reads oder Datenbank hängen blieb. Jeder andere
//! Fehler zählt als Aufruffehler, auch einer, den es heute noch nicht gibt.

use crate::layout::Layout;
use crate::system;
use anyhow::{Context, Result, bail, ensure};
use gc_run::layout::Part;
use gc_run::steps::{self, with};
use gc_run::{DataDir, Run, State};
use std::fs::{self, File};
use std::io::{Seek, SeekFrom, Write};
use std::path::Path;
use std::process::Command;

/// Schritte, die mit der Probe nicht fertig werden können, und ihr einziger erlaubter Fehler.
const DATA_ERRORS: &[(&str, &str)] = &[
    ("apoe", "AW-E018"),   // keine Reads in APOE
    ("lpa", "LW-E018"),    // keine Reads in LPA
    ("brca12", "BW-E018"), // keine Reads in BRCA1/BRCA2
    ("hla", "HW-E003"),    // Datenbank nicht lesbar
    ("kir", "KW-E003"),    // Datenbank nicht lesbar
    ("loci", "LO-E034"),   // Datenordner unvollständig
    ("anno", "NW-E014"),   // Datenpaket nicht lesbar
];

const SAMPLE: &str = "Probe";

const CONTIGS: [(&str, u64); 25] = [
    ("chr1", 248_956_422),
    ("chr2", 242_193_529),
    ("chr3", 198_295_559),
    ("chr4", 190_214_555),
    ("chr5", 181_538_259),
    ("chr6", 170_805_979),
    ("chr7", 159_345_973),
    ("chr8", 145_138_636),
    ("chr9", 138_394_717),
    ("chr10", 133_797_422),
    ("chr11", 135_086_622),
    ("chr12", 133_275_309),
    ("chr13", 114_364_328),
    ("chr14", 107_043_718),
    ("chr15", 101_991_189),
    ("chr16", 90_338_345),
    ("chr17", 83_257_441),
    ("chr18", 80_373_285),
    ("chr19", 58_617_616),
    ("chr20", 64_444_167),
    ("chr21", 46_709_983),
    ("chr22", 50_818_468),
    ("chrX", 156_040_895),
    ("chrY", 57_227_415),
    ("chrM", 16_569),
];

/// So lang ist das erfundene Stück am Anfang von chr1, aus dem die Reads stammen.
const GENOME: usize = 200_000;
const PAIRS: usize = 2_000;
const READ: usize = 150;
const INSERT: usize = 400;

/// `work` muss leer oder neu sein und wird am Ende gelöscht.
pub fn check(l: &Layout, work: &Path) -> Result<()> {
    fs::create_dir_all(work)?;
    let sample = Sample::new();
    let data = DataDir {
        root: work.join("daten"),
    };
    dummies(&data)?;
    reference(&data, &sample.bases)?;
    let bam = work.join("probe.bam");
    sample.write_bam(&bam)?;
    let out = work.join("bam");
    let run = genome_run(l, &data, &out, &[("--bam", &bam)], None)?;
    judge(&run, &out)?;
    // Jeder Schritt außer dem Ausrichten muss dabei gewesen sein.
    for s in steps::ALL.iter().filter(|s| s.id != "fq2bam") {
        ensure!(run.step(s.id).is_some(), "Schritt {} lief nicht", s.id);
    }

    // Ab FASTQ rechnet qc-wgs aus den Zahlen von fq2bam, das ist ein anderer Aufruf.
    let fasta = work.join("klein.fa");
    fs::write(
        &fasta,
        [b">chr1\n", sample.bases.as_slice(), b"\n"].concat(),
    )?;
    system::output(
        program(l)
            .args(["index", "build", "--pruefen", "0"])
            .args([&fasta, &data.align_index()]),
    )?;
    let (r1, r2) = (work.join("R1.fastq"), work.join("R2.fastq"));
    sample.write_fastq(&r1, &r2)?;
    let out = work.join("fastq");
    let reads = [("--fastq1", r1.as_path()), ("--fastq2", r2.as_path())];
    let run = genome_run(l, &data, &out, &reads, Some("qc"))?;
    judge(&run, &out)?;
    fs::remove_dir_all(work)?;
    Ok(())
}

fn program(l: &Layout) -> Command {
    let mut cmd = Command::new(l.genome());
    cmd.env("PATH", "").env_remove("GENOME_TOOLS");
    cmd
}

fn genome_run(
    l: &Layout,
    data: &DataDir,
    out: &Path,
    input: &[(&str, &Path)],
    only: Option<&str>,
) -> Result<Run> {
    let mut cmd = program(l);
    cmd.args(["run", "--sample", SAMPLE, "--out"]).arg(out);
    cmd.arg("--data-dir").arg(&data.root);
    for (option, path) in input {
        cmd.arg(option).arg(path);
    }
    if let Some(only) = only {
        cmd.args(["--tools", only]);
    }
    let ended = cmd.output().context("genome run nicht startbar")?;
    // 0 alles fertig, 3 Bericht fertig, aber Schritte fehlen; mehr sagt run.json.
    ensure!(
        matches!(ended.status.code(), Some(0 | 3)),
        "genome run: {}\n{}",
        ended.status,
        String::from_utf8_lossy(&ended.stderr)
    );
    Run::load(out).context("run.json")
}

/// Alle Schritte fertig oder am erwarteten Datenfehler gescheitert?
fn judge(run: &Run, out: &Path) -> Result<()> {
    let mut wrong = Vec::new();
    for s in &run.steps {
        let expected = DATA_ERRORS.iter().find(|(id, _)| *id == s.id);
        let code = s.error.as_ref().map(|e| e.code.as_str());
        let stopped_at_data =
            s.state == State::Failed && expected.is_some_and(|(_, data)| code == Some(data));
        if s.state == State::Done || stopped_at_data {
            continue;
        }
        let stderr = with(&out.join(&s.id).join(SAMPLE), ".stderr.txt");
        wrong.push(format!(
            "{} ({} {}): {:?} {}, erwartet {}\n{}{}",
            s.id,
            s.tool,
            s.version.as_deref().unwrap_or("-"),
            s.state,
            code.unwrap_or("ohne Fehlercode"),
            expected.map_or("fertig", |e| e.1),
            s.reason.as_ref().map_or("", |r| &r.de),
            fs::read_to_string(stderr).map_or(String::new(), |t| format!("\n{}", t.trim_end())),
        ));
    }
    if !wrong.is_empty() {
        bail!(
            "genome run und die Werkzeuge im Paket passen nicht zusammen:\n\n{}",
            wrong.join("\n\n")
        );
    }
    Ok(())
}

/// Dateien, die da sind, aber keine Datenbank sind.
fn dummies(data: &DataDir) -> Result<()> {
    for part in Part::ALL {
        let mut files = part.files(data);
        if files.is_empty() {
            files.push(part.path(data).join("attrappe"));
        }
        for f in files {
            fs::create_dir_all(f.parent().context("Ordner der Daten")?)?;
            fs::write(f, b"x")?;
        }
    }
    Ok(())
}

/// Referenz mit den echten Namen und Längen. Alle Contigs zeigen auf dieselbe eine Zeile, und
/// hinter dem erfundenen Stück bleibt die Datei leer: So ist sie in Millisekunden geschrieben.
fn reference(data: &DataDir, bases: &[u8]) -> Result<()> {
    let head = b">chr1\n";
    let mut f = File::create(data.fasta())?;
    f.write_all(head)?;
    f.write_all(bases)?;
    f.set_len(head.len() as u64 + CONTIGS[0].1)?;
    f.seek(SeekFrom::End(0))?;
    f.write_all(b"\n")?;
    let index: String = CONTIGS
        .iter()
        .map(|(name, n)| format!("{name}\t{n}\t{}\t{n}\t{}\n", head.len(), n + 1))
        .collect();
    fs::write(data.fasta_index(), index)?;
    Ok(())
}

struct Sample {
    bases: Vec<u8>,
    /// Beginn jedes Paars auf chr1, aufsteigend
    starts: Vec<usize>,
}

impl Sample {
    /// Bei jedem Aufruf dieselbe Probe.
    fn new() -> Self {
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 33) as usize % n
        };
        let bases = (0..GENOME).map(|_| b"ACGT"[next(4)]).collect();
        let mut starts: Vec<usize> = (0..PAIRS).map(|_| next(GENOME - INSERT)).collect();
        starts.sort_unstable();
        Self { bases, starts }
    }

    fn write_bam(&self, path: &Path) -> Result<()> {
        let mut head = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        for (name, n) in CONTIGS {
            head += &format!("@SQ\tSN:{name}\tLN:{n}\n");
        }
        head += &format!("@RG\tID:{SAMPLE}\tSM:{SAMPLE}\tPL:ILLUMINA\n");
        let back = INSERT - READ;
        let mut reads: Vec<(usize, usize, bool)> = self
            .starts
            .iter()
            .enumerate()
            .flat_map(|(i, &at)| [(at, i, false), (at + back, i, true)])
            .collect();
        reads.sort_unstable();
        let mut records = Vec::new();
        for (at, pair, second) in reads {
            let mate = if second { at - back } else { at + back };
            records.extend(record(&self.bases[at..at + READ], at, mate, pair, second));
        }
        let mut w = gc_io::bam::create_from_text(path, &head, 1)?;
        gc_io::bam::write_encoded(&mut w, &records)?;
        gc_io::bam::finish(w)?;
        Ok(())
    }

    fn write_fastq(&self, r1: &Path, r2: &Path) -> Result<()> {
        let (mut a, mut b) = (String::new(), String::new());
        let quality = "F".repeat(READ);
        for (i, &at) in self.starts.iter().enumerate() {
            let fragment = &self.bases[at..at + INSERT];
            let first: String = fragment[..READ].iter().map(|&x| char::from(x)).collect();
            let second: String = fragment[INSERT - READ..]
                .iter()
                .rev()
                .map(|x| match x {
                    b'A' => 'T',
                    b'C' => 'G',
                    b'G' => 'C',
                    _ => 'A',
                })
                .collect();
            a += &format!("@p{i}/1\n{first}\n+\n{quality}\n");
            b += &format!("@p{i}/2\n{second}\n+\n{quality}\n");
        }
        fs::write(r1, a)?;
        fs::write(r2, b)?;
        Ok(())
    }
}

/// Ein BAM-Satz: ganz passender Read auf chr1 mit Partner, samt Längenfeld.
fn record(bases: &[u8], at: usize, mate: usize, pair: usize, second: bool) -> Vec<u8> {
    let name = format!("p{pair}\0");
    let flag: u16 = if second { 147 } else { 99 };
    let insert = if second {
        -(INSERT as i32)
    } else {
        INSERT as i32
    };
    // Fach des Index (SAM-Format, Abschnitt 5.3); das Stück liegt ganz im ersten Fach zu 1 Mb.
    let (first, last) = (at, at + bases.len() - 1);
    let bin = if first >> 14 == last >> 14 {
        4681 + (first >> 14)
    } else if first >> 17 == last >> 17 {
        585 + (first >> 17)
    } else {
        73
    };
    let mut r = Vec::new();
    r.extend(0i32.to_le_bytes());
    r.extend((at as i32).to_le_bytes());
    r.extend([name.len() as u8, 60]);
    r.extend((bin as u16).to_le_bytes());
    r.extend(1u16.to_le_bytes());
    r.extend(flag.to_le_bytes());
    r.extend((bases.len() as i32).to_le_bytes());
    r.extend(0i32.to_le_bytes());
    r.extend((mate as i32).to_le_bytes());
    r.extend(insert.to_le_bytes());
    r.extend(name.as_bytes());
    r.extend(((bases.len() as u32) << 4).to_le_bytes());
    let code = |b: u8| match b {
        b'A' => 1u8,
        b'C' => 2,
        b'G' => 4,
        _ => 8,
    };
    r.extend(
        bases
            .chunks(2)
            .map(|p| code(p[0]) << 4 | p.get(1).map_or(0, |&b| code(b))),
    );
    r.extend(std::iter::repeat_n(37u8, bases.len()));
    r.extend(format!("RGZ{SAMPLE}\0MCZ{READ}M\0MDZ{READ}\0NMC\0").as_bytes());
    [(r.len() as u32).to_le_bytes().to_vec(), r].concat()
}
