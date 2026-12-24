//! Führt die Schritte nacheinander aus und hält `run.json` und `run.log.jsonl` aktuell.

use std::collections::BTreeMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant};

use anyhow::{Context as _, Result, bail};
use serde_json::json;

use crate::history::{self, History};
use crate::layout::{DataDir, Part};
use crate::logs::{Event, Tail};
use crate::model::{
    CANCEL, Input, InputFile, LOCK, LOG, Progress, Run, RunError, SCHEMA, State, Step, Text,
};
use crate::steps::{self, Context, Spec, with};
use crate::tools;

#[derive(Clone)]
pub struct Options {
    pub sample: String,
    pub dir: PathBuf,
    pub fastq1: Option<PathBuf>,
    pub fastq2: Option<PathBuf>,
    pub bam: Option<PathBuf>,
    pub cram: Option<PathBuf>,
    pub reference: Option<PathBuf>,
    pub data: DataDir,
    /// 0 = alle Kerne
    pub threads: usize,
    /// Nur diese Schritte (und was sie brauchen); leer = alle
    pub only: Vec<String>,
    pub temp: Option<PathBuf>,
    pub version: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    Complete,
    /// Bericht fertig, aber einzelne Schritte fehlgeschlagen oder ausgelassen
    Partial,
    Failed,
    Cancelled,
}

impl Outcome {
    pub fn exit_code(self) -> i32 {
        match self {
            Outcome::Complete => 0,
            Outcome::Failed => 1,
            Outcome::Partial => 3,
            Outcome::Cancelled => 4,
        }
    }
}

/// Wie oft nach dem Kindprogramm und seinem Protokoll gesehen wird.
const POLL: Duration = Duration::from_millis(200);
/// Fortschritt höchstens so oft in `run.json` und das Protokoll.
const PROGRESS: Duration = Duration::from_secs(2);

fn valid_sample(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 100
        && !s.starts_with(['.', '-'])
        && s.chars()
            .all(|c| c.is_alphanumeric() || matches!(c, '_' | '-' | '.' | '+'))
}

/// Absolut, ohne die Verweise aufzulösen; die Kindprogramme laufen im selben Arbeitsordner.
fn absolute(p: &Path) -> Result<PathBuf> {
    std::path::absolute(p).with_context(|| format!("{}: Pfad nicht auflösbar", p.display()))
}

/// Für die Kennung: Verweise in der vorhandenen Strecke aufgelöst. Auf dem Mac zeigt etwa
/// `/var` auf `/private/var`; beide Schreibweisen meinen denselben Ordner.
fn resolved(p: &Path) -> PathBuf {
    for a in p.ancestors() {
        if let Ok(real) = a.canonicalize() {
            return match p.strip_prefix(a) {
                Ok(rest) if !rest.as_os_str().is_empty() => real.join(rest),
                _ => real,
            };
        }
    }
    p.to_path_buf()
}

fn same_input(a: &Input, b: &Input) -> bool {
    a.kind == b.kind
        && a.files.len() == b.files.len()
        && a.files.iter().zip(&b.files).all(|(a, b)| {
            a.role == b.role
                && a.bytes == b.bytes
                && resolved(Path::new(&a.path)) == resolved(Path::new(&b.path))
        })
}

/// Alle Pfade absolut: Derselbe Lauf, einmal mit relativen und einmal mit absoluten Pfaden
/// aufgerufen, muss dieselbe Kennung haben, sonst rechnet er stundenlang neu.
fn with_absolute_paths(o: &Options) -> Result<Options> {
    let mut o = o.clone();
    o.dir = absolute(&o.dir)?;
    o.data.root = absolute(&o.data.root)?;
    for p in [
        &mut o.fastq1,
        &mut o.fastq2,
        &mut o.bam,
        &mut o.cram,
        &mut o.reference,
        &mut o.temp,
    ]
    .into_iter()
    .flatten()
    {
        *p = absolute(p)?;
    }
    Ok(o)
}

fn input(o: &Options) -> Result<Input> {
    let mut files = Vec::new();
    let mut add = |role: &str, p: &Option<PathBuf>| -> Result<()> {
        if let Some(p) = p {
            let m = std::fs::metadata(p)
                .with_context(|| format!("Eingabedatei nicht lesbar: {}", p.display()))?;
            if !m.is_file() || m.len() == 0 {
                bail!("Eingabedatei ist leer oder ein Ordner: {}", p.display());
            }
            files.push(InputFile {
                role: role.into(),
                path: p.display().to_string(),
                bytes: m.len(),
            });
        }
        Ok(())
    };
    add("fastq1", &o.fastq1)?;
    add("fastq2", &o.fastq2)?;
    add("bam", &o.bam)?;
    add("cram", &o.cram)?;
    let kind = match (&o.fastq1, &o.bam, &o.cram) {
        (Some(_), None, None) => "fastq",
        (None, Some(_), None) if o.fastq2.is_none() => "bam",
        (None, None, Some(_)) if o.fastq2.is_none() => "cram",
        _ => bail!("genau eine Eingabe angeben: --fastq1 (mit --fastq2), --bam oder --cram"),
    };
    Ok(Input {
        kind: kind.into(),
        files,
    })
}

/// Referenz der BAM nach der Länge von Chromosom 1.
fn assembly(bam: &Path) -> Result<Option<(String, bool)>> {
    let (_, header) = gc_io::bam::open(bam, 1)
        .with_context(|| format!("{}: kein lesbarer BAM-Kopf", bam.display()))?;
    Ok(gc_io::bam::contigs(&header)
        .iter()
        .find_map(|(name, len)| match (name.as_str(), *len) {
            ("chr1" | "1", 248_956_422) => Some(("GRCh38".to_string(), name == "chr1")),
            ("chr1" | "1", 249_250_621) => Some(("GRCh37".to_string(), name == "chr1")),
            _ => None,
        }))
}

/// FNV-1a, 64 Bit: stabile Kennung, kein Schutz gegen Absicht.
fn fnv(text: &str) -> String {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in text.bytes() {
        h = (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
    }
    format!("{h:016x}")
}

fn signature(p: &Path) -> String {
    let m = std::fs::metadata(p).ok();
    let changed = m
        .as_ref()
        .and_then(|m| m.modified().ok())
        .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
        .map_or(0, |d| d.as_secs());
    let place = resolved(p);
    format!("{}:{}:{changed}", place.display(), m.map_or(0, |m| m.len()))
}

/// Pfad relativ zum Ordner des Laufs, mit `/` auf jedem System.
fn relative(dir: &Path, p: &Path) -> String {
    p.strip_prefix(dir).map_or_else(
        |_| p.display().to_string(),
        |r| {
            r.components()
                .map(|c| c.as_os_str().to_string_lossy())
                .collect::<Vec<_>>()
                .join("/")
        },
    )
}

struct Engine<'a> {
    o: &'a Options,
    dir: PathBuf,
    run: Run,
    history: History,
    last_cancel_check: Instant,
}

impl Engine<'_> {
    fn save(&self) {
        if let Err(e) = self.run.save(&self.dir) {
            gc_log::warn(
                "ABLAUF.STAND_NICHT_GESCHRIEBEN",
                "run.json nicht geschrieben",
                json!({ "ursache": e.to_string(), "was_tun": "freien Platz und Schreibrecht im Ordner des Laufs prüfen" }),
            );
        }
    }

    fn cancelled(&mut self) -> bool {
        if gc_sys::stop_requested() {
            return true;
        }
        if self.last_cancel_check.elapsed() < Duration::from_millis(800) {
            return false;
        }
        self.last_cancel_check = Instant::now();
        self.dir.join(CANCEL).exists()
    }

    fn skip(&mut self, i: usize, reason: Text) {
        let s = &mut self.run.steps[i];
        gc_log::warn(
            "SCHRITT.AUSGELASSEN",
            &format!("{}: {}", s.name.de, reason.de),
            json!({ "schritt": s.id, "grund": reason.de, "reason": reason.en }),
        );
        s.state = State::Skipped;
        s.reason = Some(reason);
        self.save();
    }

    fn fail(&mut self, i: usize, mut error: RunError) {
        let mut reason = error.message.clone();
        // Wer nur den Fehlschlag sieht, soll das vorige Ergebnis nicht für verloren halten.
        if let Some(folder) = self.history.folder_of(&self.run.steps[i].id) {
            let folder = relative(&self.dir, &folder);
            for t in [&mut error.action, &mut reason] {
                t.en += &format!(". The previous result is kept in {folder}");
                t.de += &format!(". Das vorige Ergebnis liegt in {folder}");
            }
        }
        let s = &mut self.run.steps[i];
        gc_log::failure(gc_log::Failure {
            code: "SCHRITT.FEHLGESCHLAGEN",
            what: &format!("{}: {}", s.name.de, error.message.de),
            location: json!({ "schritt": s.id, "code": error.code }),
            cause: &error.cause.de,
            action: &error.action.de,
        });
        s.state = State::Failed;
        s.progress = None;
        s.reason = Some(reason);
        s.error = Some(error);
        s.finished = Some(gc_log::now_rfc3339());
        self.save();
    }
}

/// Fehlt etwas, bevor der Schritt starten kann?
fn obstacle(
    spec: &Spec,
    program: Option<&Path>,
    data: &DataDir,
    reference_given: bool,
    assembly: Option<&(String, bool)>,
) -> Option<Text> {
    if program.is_none() {
        return Some(Text::new(
            format!("the program {} is not installed", spec.bin),
            format!("das Programm {} ist nicht installiert", spec.bin),
        ));
    }
    if spec.grch38_only
        && spec.id != "fq2bam"
        && let Some((name, chr)) = assembly
        && (name != "GRCh38" || !chr)
    {
        return Some(Text::new(
            format!("needs GRCh38 with chr names, the input is {name}"),
            format!("braucht GRCh38 mit chr-Namen, die Eingabe ist {name}"),
        ));
    }
    let missing: Vec<Part> = spec
        .data
        .iter()
        .copied()
        .filter(|p| !(p.present(data) || (*p == Part::Ref && reference_given)))
        .collect();
    if missing.is_empty() {
        return None;
    }
    let list = |de: bool| {
        missing
            .iter()
            .map(|p| if de { p.name().1 } else { p.name().0 })
            .collect::<Vec<_>>()
            .join(", ")
    };
    let get = missing
        .iter()
        .map(|p| p.command())
        .collect::<Vec<_>>()
        .join(" && ");
    Some(Text::new(
        format!("missing: {} ({get})", list(false)),
        format!("es fehlt: {} ({get})", list(true)),
    ))
}

/// Gewünschte Schritte samt allem, was sie brauchen, in fester Reihenfolge.
fn plan(only: &[String], kind: &str, needs_index: bool) -> Result<Vec<&'static Spec>> {
    for id in only {
        if steps::spec(id).is_none() && id != "report" {
            bail!(
                "unbekannter Schritt {id}; möglich: {}",
                steps::ALL
                    .iter()
                    .map(|s| s.id)
                    .collect::<Vec<_>>()
                    .join(",")
            );
        }
    }
    let mut wanted: Vec<&str> = only.iter().map(String::as_str).collect();
    let mut at = 0;
    while at < wanted.len() {
        if let Some(s) = steps::spec(wanted[at]) {
            for n in s.needs {
                if !wanted.contains(n) {
                    wanted.push(n);
                }
            }
        }
        at += 1;
    }
    Ok(steps::ALL
        .iter()
        .filter(|s| match s.id {
            "fq2bam" => kind == "fastq",
            "index" => needs_index,
            id => only.is_empty() || wanted.contains(&id),
        })
        .collect())
}

/// Der ganze Ablauf. Fehler hier heißen: der Lauf konnte nicht beginnen (falscher Aufruf,
/// Ordner nicht beschreibbar, zweiter Lauf im selben Ordner).
/// Nimmt die Sperre des Ordners. Die App prüft sie jede Sekunde und hält sie dabei für einen
/// Augenblick selbst; erst was länger besteht, ist ein anderer Lauf.
fn hold(lock: &File) -> bool {
    for _ in 0..10 {
        if lock.try_lock().is_ok() {
            return true;
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    false
}

pub fn run(o: &Options) -> Result<Outcome> {
    if !valid_sample(&o.sample) {
        bail!(
            "Probenname {:?} nicht erlaubt: Buchstaben, Ziffern, _ - . + (höchstens 100 Zeichen)",
            o.sample
        );
    }
    let o = &with_absolute_paths(o)?;
    let input = input(o)?;
    std::fs::create_dir_all(&o.dir)
        .with_context(|| format!("{} nicht anlegbar", o.dir.display()))?;
    let dir = o.dir.clone();
    let lock = File::options()
        .create(true)
        .truncate(false)
        .write(true)
        .open(dir.join(LOCK))
        .with_context(|| format!("{} nicht beschreibbar", dir.display()))?;
    if !hold(&lock) {
        bail!("in {} läuft schon ein Ablauf", dir.display());
    }
    // Ein liegen gebliebener Abbruchwunsch gilt nicht für diesen Lauf.
    let _ = std::fs::remove_file(dir.join(CANCEL));
    gc_log::init(gc_log::Config {
        tool: "run".to_string(),
        version: o.version.clone(),
        level: gc_log::Level::Info,
        jsonl: Some(dir.join(LOG)),
        stderr: true,
    })?;
    gc_log::install_panic_hook();
    gc_sys::catch_stop_signals();
    let _awake = gc_sys::keep_awake();

    let threads = if o.threads == 0 {
        std::thread::available_parallelism().map_or(1, usize::from)
    } else {
        o.threads
    };
    gc_log::run_header(json!({
        "probe": o.sample,
        "ordner": dir.display().to_string(),
        "eingabe": input,
        "datenordner": o.data.root.display().to_string(),
        "referenz": o.reference.as_ref().map(|p| p.display().to_string()),
        "kerne": threads,
        "schritte": o.only,
    }));
    for f in &input.files {
        gc_log::input_file(&f.role, Path::new(&f.path));
    }

    let before = Run::load(&dir)
        .ok()
        .filter(|r| r.schema == SCHEMA && r.sample == o.sample);
    let previous = before
        .as_ref()
        .filter(|r| same_input(&r.input, &input))
        .cloned();
    let of = |role: &str| {
        input
            .files
            .iter()
            .find(|f| f.role == role)
            .map(|f| PathBuf::from(&f.path))
    };
    let (fastq1, fastq2) = (of("fastq1"), of("fastq2"));
    let given = of("bam").or_else(|| of("cram"));
    let cram = input.kind == "cram";
    let genome = match &given {
        Some(p) if !cram => assembly(p)?,
        Some(_) => None,
        None => Some(("GRCh38".to_string(), true)),
    };
    // `x.bam.bai` und `x.bai` sind beide üblich.
    let needs_index = given
        .as_ref()
        .is_some_and(|p| !cram && !with(p, ".bai").is_file() && !p.with_extension("bai").is_file());
    let plan = plan(&o.only, &input.kind, needs_index)?;

    let new_step = |id: &str, name: Text, tool: &str, needs: Vec<String>| Step {
        id: id.into(),
        name,
        tool: tool.into(),
        version: None,
        state: State::Waiting,
        needs,
        started: None,
        finished: None,
        seconds: None,
        reason: None,
        error: None,
        progress: None,
        files: BTreeMap::new(),
        fingerprint: None,
    };
    let first = plan
        .iter()
        .find(|s| matches!(s.id, "fq2bam" | "index"))
        .map(|s| s.id);
    let mut list: Vec<Step> = plan
        .iter()
        .map(|s| {
            let mut needs: Vec<String> = s.needs.iter().map(|n| n.to_string()).collect();
            if s.reads_alignment {
                needs.extend(first.map(str::to_string));
            }
            new_step(s.id, s.text(), s.bin, needs)
        })
        .collect();
    // Mit `--tools` bleibt stehen, was ein früherer Aufruf zur selben Eingabe schon ergeben hat:
    // Der Gesamtbericht soll wachsen, nicht schrumpfen.
    if let Some(p) = &previous {
        let kept: Vec<Step> = p
            .steps
            .iter()
            .filter(|s| s.state == State::Done && s.id != "report")
            .filter(|s| list.iter().all(|x| x.id != s.id))
            .filter(|s| s.files.values().all(|f| dir.join(f).is_file()))
            .cloned()
            .collect();
        list.extend(kept);
    }
    let all = list.iter().map(|s| s.id.clone()).collect();
    list.push(new_step(
        "report",
        Text::new("Overall report", "Gesamtbericht"),
        "genome",
        all,
    ));

    let started = gc_log::now_rfc3339();
    let mut e = Engine {
        o,
        run: Run {
            schema: SCHEMA.into(),
            version: o.version.clone(),
            run: gc_log::run_id().unwrap_or_default().to_string(),
            sample: o.sample.clone(),
            input,
            assembly: genome.as_ref().map(|g| g.0.clone()),
            data_dir: o.data.root.display().to_string(),
            threads,
            started: started.clone(),
            finished: None,
            state: State::Running,
            error: None,
            overall: BTreeMap::new(),
            steps: list,
        },
        dir: dir.clone(),
        history: History::new(&dir, before.as_ref(), &started),
        last_cancel_check: Instant::now(),
    };
    e.save();

    let alignment = given
        .clone()
        .unwrap_or_else(|| with(&dir.join("fq2bam").join(&o.sample), ".bam"));
    let reference = o.reference.clone().unwrap_or_else(|| o.data.fasta());
    let context = Context {
        dir: &dir,
        sample: &o.sample,
        threads,
        data: &o.data,
        reference: &reference,
        fastq: fastq1.as_deref().map(|a| (a, fastq2.as_deref())),
        alignment: &alignment,
        cram,
        temp: o.temp.as_deref(),
    };

    let mut stop = false;
    for (i, spec) in plan.iter().enumerate() {
        if stop || e.cancelled() {
            stop = true;
            break;
        }
        let failed = e.run.steps[i]
            .needs
            .iter()
            .find(|n| e.run.step(n).is_some_and(|s| s.state != State::Done))
            .cloned();
        if let Some(n) = failed {
            let name = e.run.step(&n).map(|s| s.name.clone()).unwrap_or_default();
            e.skip(
                i,
                Text::new(
                    format!("needs the step \"{}\", which has no result", name.en),
                    format!("braucht den Schritt „{}“, der kein Ergebnis hat", name.de),
                ),
            );
            continue;
        }
        let program = if spec.bin == "genome" {
            std::env::current_exe().ok()
        } else {
            tools::find(spec.bin)
        };
        if let Some(why) = obstacle(
            spec,
            program.as_deref(),
            &o.data,
            o.reference.is_some(),
            genome.as_ref(),
        ) {
            e.skip(i, why);
            continue;
        }
        let program = program.expect("oben geprüft");
        stop = e.step(
            i,
            spec,
            &program,
            &context,
            previous.as_ref(),
            before.as_ref(),
        );
    }

    if stop {
        return Ok(e.cancel());
    }
    Ok(e.report())
}

impl Engine<'_> {
    /// Führt einen Schritt aus. `true` = der Lauf soll abbrechen.
    fn step(
        &mut self,
        i: usize,
        spec: &Spec,
        program: &Path,
        c: &Context<'_>,
        previous: Option<&Run>,
        before: Option<&Run>,
    ) -> bool {
        let id = spec.id;
        let arguments = steps::arguments(id, c);
        let version = if spec.bin == "genome" {
            Some(self.o.version.clone())
        } else {
            tools::version(program)
        };
        let upstream: Vec<String> = self.run.steps[i]
            .needs
            .iter()
            .filter_map(|n| self.run.step(n).and_then(|s| s.fingerprint.clone()))
            .collect();
        // Kernzahl und Ordner für Zwischendateien ändern kein Ergebnis und gehören deshalb
        // nicht in die Kennung.
        let temp = c.temp.map(|t| t.display().to_string());
        let relevant: Vec<String> = arguments
            .iter()
            .map(|a| a.to_string_lossy().into_owned())
            .filter(|a| *a != c.threads.to_string() && *a != "--temp" && Some(a) != temp.as_ref())
            .map(|a| match Path::new(&a) {
                p if p.is_absolute() => resolved(p).display().to_string(),
                _ => a,
            })
            .collect();
        // Die Programmdatei von `genome` ändert sich mit jedem Bau; dort zählt die Fassung.
        let tool = if spec.bin == "genome" {
            self.o.version.clone()
        } else {
            signature(program)
        };
        let source = if c.fastq.is_some() {
            self.run
                .input
                .files
                .iter()
                .map(|f| signature(Path::new(&f.path)))
                .collect::<Vec<_>>()
                .join("|")
        } else {
            signature(c.alignment)
        };
        let data = spec
            .data
            .iter()
            .flat_map(|p| p.files(c.data))
            .map(|p| signature(&p))
            .collect::<Vec<_>>();
        let fingerprint = fnv(&format!(
            "{tool}\n{version:?}\n{relevant:?}\n{source}\n{data:?}\n{upstream:?}"
        ));
        self.run.steps[i].version = version;
        self.run.steps[i].fingerprint = Some(fingerprint.clone());

        // Schon fertig aus einem früheren Aufruf?
        if let Some(old) = previous.and_then(|p| p.step(id)).filter(|s| {
            s.state == State::Done
                && s.fingerprint.as_deref() == Some(&fingerprint)
                && s.files.values().all(|f| self.dir.join(f).is_file())
        }) {
            let s = &mut self.run.steps[i];
            *s = Step {
                name: s.name.clone(),
                ..old.clone()
            };
            gc_log::info(
                "SCHRITT.UEBERNOMMEN",
                &format!("{}: schon fertig, wird übernommen", s.name.de),
                json!({ "schritt": id, "fertig": s.finished }),
            );
            self.save();
            return false;
        }

        let folder = c.folder(id);
        let prefix = c.prefix(id);
        if let Err(e) = std::fs::create_dir_all(&folder) {
            self.fail(i, io_error("ABLAUF.ORDNER", &folder, &e));
            return false;
        }
        if let Some(old) = before.and_then(|p| p.step(id)) {
            self.keep(old);
        }
        // Reste eines früheren Versuchs: sonst sähe ein Fehlschlag wie ein Ergebnis aus.
        for (_, ending) in steps::FILES {
            let _ = std::fs::remove_file(with(&prefix, ending));
        }
        let stdout = with(&prefix, ".stdout.txt");
        let stderr = with(&prefix, ".stderr.txt");
        let started = Instant::now();
        {
            let s = &mut self.run.steps[i];
            s.state = State::Running;
            s.started = Some(gc_log::now_rfc3339());
            gc_log::info(
                "SCHRITT.START",
                &format!("{} beginnt", s.name.de),
                json!({
                    "schritt": id,
                    "programm": program.display().to_string(),
                    "fassung": s.version,
                    "argumente": arguments.iter().map(|a| a.to_string_lossy()).collect::<Vec<_>>(),
                }),
            );
        }
        self.save();

        let spawned = File::create(&stdout)
            .and_then(|out| File::create(&stderr).map(|err| (out, err)))
            .and_then(|(out, err)| {
                Command::new(program)
                    .args(&arguments)
                    // Die Werkzeuge fragen in einem Ablauf nie nach neuen Fassungen.
                    .env("HLA_WGS_NO_UPDATE", "1")
                    .env("KIR_WGS_NO_UPDATE", "1")
                    .env("LPA_WGS_NO_UPDATE", "1")
                    .env("BRCA12_NO_UPDATE", "1")
                    .env("APOE_WGS_NO_UPDATE", "1")
                    .env("LOCI_NO_UPDATE", "1")
                    .stdin(Stdio::null())
                    .stdout(out)
                    .stderr(err)
                    .spawn()
            });
        let mut child = match spawned {
            Ok(c) => c,
            Err(e) => {
                self.fail(i, io_error("ABLAUF.PROGRAMM_START", program, &e));
                return false;
            }
        };
        let mut tail = Tail::new(with(&prefix, ".log.jsonl"));
        let mut error = None;
        let mut shown = Instant::now();
        let mut pending = false;
        let status = loop {
            let done = child.try_wait();
            for ev in tail.poll() {
                match ev {
                    Event::Stage(stage) => {
                        self.run.steps[i].progress = Some(Progress {
                            stage,
                            ..Progress::default()
                        });
                        pending = true;
                    }
                    Event::Progress(p) => {
                        self.run.steps[i].progress = Some(p);
                        pending = true;
                    }
                    Event::Error(e) => error = Some(e),
                }
            }
            if pending && shown.elapsed() >= PROGRESS {
                pending = false;
                shown = Instant::now();
                if let Some(p) = &self.run.steps[i].progress {
                    gc_log::info(
                        "SCHRITT.FORTSCHRITT",
                        &p.stage,
                        json!({ "schritt": id, "stufe": p.stage, "done": p.done,
                            "total": p.total, "unit": p.unit, "eta_s": p.eta_s }),
                    );
                }
                self.save();
            }
            match done {
                Ok(Some(status)) => break Ok(status),
                Ok(None) => {}
                Err(e) => break Err(e),
            }
            if self.cancelled() {
                stop_child(&mut child);
                let s = &mut self.run.steps[i];
                s.seconds = Some(started.elapsed().as_secs_f64());
                return true;
            }
            std::thread::sleep(POLL);
        };

        let seconds = started.elapsed().as_secs_f64();
        self.run.steps[i].seconds = Some(seconds);
        for (key, ending) in steps::FILES {
            let p = with(&prefix, ending);
            if p.is_file() {
                self.run.steps[i]
                    .files
                    .insert(key.to_string(), relative(&self.dir, &p));
            }
        }
        // 3 heißt bei den Werkzeugen mit mehreren Teilen: Bericht fertig, ein Teil fehlt.
        let code = status.as_ref().ok().and_then(|s| s.code());
        let finished = code == Some(0) || (code == Some(3) && id == "loci");
        let lacking = steps::required(id)
            .map(|x| with(&prefix, x))
            .filter(|p| !p.is_file());
        if !finished || lacking.is_some() {
            // Strg-C und das Ende einer Sitzung treffen das Werkzeug im selben Augenblick wie
            // uns. Dann ist es nicht gescheitert, sondern abgebrochen.
            if gc_sys::stop_requested() || self.dir.join(CANCEL).exists() {
                return true;
            }
            let e = error.unwrap_or_else(|| {
                let tail = last_lines(&stderr, 5);
                let how = match (&status, &lacking) {
                    (Ok(s), Some(p)) if s.success() => {
                        format!("{} is missing", relative(&self.dir, p))
                    }
                    (Ok(s), _) => s.to_string(),
                    (Err(e), _) => e.to_string(),
                };
                RunError {
                    code: "ABLAUF.PROGRAMM_ENDE".into(),
                    message: Text::new(
                        format!("{} ended without a result ({how})", spec.bin),
                        format!("{} endete ohne Ergebnis ({how})", spec.bin),
                    ),
                    cause: Text::same(tail),
                    action: Text::new(
                        format!(
                            "read {} and start the run again; finished steps are kept",
                            relative(&self.dir, &stderr)
                        ),
                        format!(
                            "{} lesen und den Lauf neu starten; fertige Schritte bleiben erhalten",
                            relative(&self.dir, &stderr)
                        ),
                    ),
                }
            });
            self.fail(i, e);
            return false;
        }
        let s = &mut self.run.steps[i];
        s.state = State::Done;
        s.progress = None;
        s.finished = Some(gc_log::now_rfc3339());
        if code == Some(3) {
            s.reason = Some(Text::new(
                "finished, but one part has no result",
                "fertig, aber ein Teil hat kein Ergebnis",
            ));
        }
        gc_log::info(
            "SCHRITT.FERTIG",
            &format!("{} fertig", s.name.de),
            json!({ "schritt": id, "sekunden": seconds, "dateien": s.files }),
        );
        self.save();
        false
    }

    fn cancel(&mut self) -> Outcome {
        let reason = Text::new("cancelled by the user", "vom Nutzer abgebrochen");
        for s in &mut self.run.steps {
            if matches!(s.state, State::Waiting | State::Running) {
                s.state = State::Cancelled;
                s.progress = None;
                s.reason = Some(reason.clone());
            }
        }
        self.run.state = State::Cancelled;
        self.run.finished = Some(gc_log::now_rfc3339());
        gc_log::warn("LAUF.ABGEBROCHEN", "Lauf vom Nutzer abgebrochen", json!({}));
        self.save();
        let _ = std::fs::remove_file(self.dir.join(CANCEL));
        Outcome::Cancelled
    }

    /// Hebt das vorige Ergebnis eines Schritts auf. Misslingt das, rechnet der Lauf trotzdem.
    fn keep(&self, old: &Step) {
        match self.history.keep(&self.dir, old) {
            Ok(true) => gc_log::info(
                "SCHRITT.AUFGEHOBEN",
                &format!("{}: voriges Ergebnis aufgehoben", old.name.de),
                json!({ "schritt": old.id, "fertig": old.finished, "ordner": history::FOLDER }),
            ),
            Ok(false) => {}
            Err(e) => gc_log::warn(
                "ABLAUF.VORIGES_ERGEBNIS",
                &format!("{}: voriges Ergebnis nicht aufgehoben", old.name.de),
                json!({ "schritt": old.id, "ursache": e.to_string() }),
            ),
        }
    }

    /// Nimmt heraus, was aus einem früheren Aufruf stammt und auf einem Schritt beruht, der
    /// seither neu gerechnet wurde, und stellt die feste Reihenfolge her.
    fn settle(&mut self) {
        let times: Vec<(String, Option<String>)> = self
            .run
            .steps
            .iter()
            .map(|s| (s.id.clone(), s.finished.clone()))
            .collect();
        let (kept, dropped): (Vec<Step>, Vec<Step>) = self.run.steps.drain(..).partition(|s| {
            s.state != State::Done
                || s.needs.iter().all(|n| {
                    times
                        .iter()
                        .find(|(id, _)| id == n)
                        .is_none_or(|(_, t)| *t <= s.finished)
                })
        });
        self.run.steps = kept;
        for s in &dropped {
            self.keep(s);
        }
        let place = |id: &str| {
            steps::ALL
                .iter()
                .position(|x| x.id == id)
                .unwrap_or(usize::MAX)
        };
        self.run.steps.sort_by_key(|s| place(&s.id));
    }

    fn report(&mut self) -> Outcome {
        self.settle();
        let last = self.run.steps.len() - 1;
        let t = Instant::now();
        self.run.steps[last].state = State::Running;
        self.run.steps[last].started = Some(gc_log::now_rfc3339());
        self.save();
        let useful = self.run.steps[..last]
            .iter()
            .any(|s| s.state == State::Done && !matches!(s.id.as_str(), "index"));
        let written = serde_json::to_value(&self.run)
            .map_err(anyhow::Error::from)
            .and_then(|v| gc_report::write(&self.dir, &v));
        let all_done = self.run.steps[..last]
            .iter()
            .all(|s| s.state == State::Done && s.reason.is_none());
        let outcome = match written {
            Ok(files) => {
                let s = &mut self.run.steps[last];
                s.state = State::Done;
                s.finished = Some(gc_log::now_rfc3339());
                s.seconds = Some(t.elapsed().as_secs_f64());
                for (k, p) in files {
                    let r = relative(&self.dir, &p);
                    s.files.insert(k.clone(), r.clone());
                    self.run.overall.insert(k, r);
                }
                match (useful, all_done) {
                    (true, true) => Outcome::Complete,
                    (true, false) => Outcome::Partial,
                    _ => Outcome::Failed,
                }
            }
            Err(e) => {
                self.fail(
                    last,
                    RunError {
                        code: "ABLAUF.BERICHT".into(),
                        message: Text::new(
                            "the overall report was not written",
                            "der Gesamtbericht wurde nicht geschrieben",
                        ),
                        cause: Text::same(format!("{e:#}")),
                        action: Text::new(
                            "check free space, then run genome report FOLDER",
                            "freien Platz prüfen, dann genome report ORDNER aufrufen",
                        ),
                    },
                );
                Outcome::Failed
            }
        };
        self.run.state = if outcome == Outcome::Failed {
            self.run.error = self.run.steps.iter().find_map(|s| s.error.clone());
            State::Failed
        } else {
            State::Done
        };
        self.run.finished = Some(gc_log::now_rfc3339());
        self.save();
        let count = |st: State| self.run.steps.iter().filter(|s| s.state == st).count();
        gc_log::run_end(
            outcome != Outcome::Failed,
            json!({
                "fertig": count(State::Done),
                "fehlgeschlagen": count(State::Failed),
                "ausgelassen": count(State::Skipped),
                "bericht": self.run.overall.get("html"),
            }),
        );
        outcome
    }
}

/// Erst höflich, nach fünf Sekunden hart.
fn stop_child(child: &mut Child) {
    gc_sys::terminate(child.id());
    let t = Instant::now();
    while t.elapsed() < Duration::from_secs(5) {
        if let Ok(Some(_)) = child.try_wait() {
            return;
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    let _ = child.kill();
    let _ = child.wait();
}

fn io_error(code: &str, path: &Path, e: &std::io::Error) -> RunError {
    RunError {
        code: code.into(),
        message: Text::new(
            format!("{} cannot be used", path.display()),
            format!("{} ist nicht nutzbar", path.display()),
        ),
        cause: Text::same(e.to_string()),
        action: Text::new(
            "check permissions and free space, then start the run again",
            "Rechte und freien Platz prüfen, dann den Lauf neu starten",
        ),
    }
}

fn last_lines(p: &Path, n: usize) -> String {
    let bytes = std::fs::read(p).unwrap_or_default();
    let from = bytes.len().saturating_sub(16 << 10);
    let text = String::from_utf8_lossy(&bytes[from..]).into_owned();
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    lines[lines.len().saturating_sub(n)..].join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_short_look_at_the_lock_is_not_a_second_run() {
        let path = std::env::temp_dir().join(format!("sperre-{}", std::process::id()));
        let open = || {
            let mut o = File::options();
            o.create(true).truncate(false).write(true).open(&path)
        };
        let look = open().unwrap();
        look.lock().unwrap();
        let (tx, rx) = std::sync::mpsc::channel();
        let app = std::thread::spawn(move || {
            rx.recv().unwrap();
            drop(look);
        });
        let mine = open().unwrap();
        assert!(!hold(&mine));
        tx.send(()).unwrap();
        app.join().unwrap();
        assert!(hold(&mine));
        drop(mine);
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn plan_adds_what_a_step_needs_and_keeps_the_order() {
        let ids = |only: &[&str], kind: &str, index: bool| -> Vec<&str> {
            let only: Vec<String> = only.iter().map(|s| s.to_string()).collect();
            plan(&only, kind, index)
                .unwrap()
                .iter()
                .map(|s| s.id)
                .collect()
        };
        assert_eq!(ids(&["anno"], "bam", false), ["call", "anno"]);
        assert_eq!(ids(&["apoe"], "fastq", false), ["fq2bam", "apoe"]);
        assert_eq!(ids(&["apoe"], "bam", true), ["index", "apoe"]);
        assert_eq!(ids(&[], "bam", false).len(), steps::ALL.len() - 2);
        assert!(plan(&["nix".to_string()], "bam", false).is_err());
    }

    #[test]
    fn sample_names_stay_inside_the_folder() {
        assert!(valid_sample("HG002") && valid_sample("Müller_1.a"));
        for bad in ["", "../x", "a/b", "a b", ".x", "-x", "a\\b"] {
            assert!(!valid_sample(bad), "{bad}");
        }
    }
}
