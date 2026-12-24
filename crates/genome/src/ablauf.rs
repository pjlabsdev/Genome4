//! Befehle `run`, `tools` und `report`: der Ablauf bis zum Gesamtbericht (Crate `gc-run`).

use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::Args;
use gc_run::layout::Part;
use gc_run::{DataDir, Options, steps, tools};
use serde_json::{Value, json};

#[derive(Args)]
pub struct RunArgs {
    /// Name der Probe; so heißen die Ergebnisdateien
    #[arg(long)]
    sample: String,
    /// Ordner für alle Ergebnisse. Ein zweiter Aufruf mit demselben Ordner setzt fort
    #[arg(long)]
    out: PathBuf,
    /// Reads 1 (oder alle, wenn nicht gepaart), FASTQ, auch gzip
    #[arg(long, group = "eingabe")]
    fastq1: Option<PathBuf>,
    /// Reads 2
    #[arg(long, requires = "fastq1")]
    fastq2: Option<PathBuf>,
    /// Nach Ort sortierte BAM statt FASTQ
    #[arg(long, group = "eingabe")]
    bam: Option<PathBuf>,
    /// CRAM mit Index statt FASTQ
    #[arg(long, group = "eingabe")]
    cram: Option<PathBuf>,
    /// Referenz-FASTA mit .fai (Vorgabe: die aus dem Datenordner)
    #[arg(long = "ref")]
    reference: Option<PathBuf>,
    /// Ordner mit Referenz und Datenbanken (Vorgabe: GENOME_DATA, sonst der des Systems)
    #[arg(long)]
    data_dir: Option<PathBuf>,
    /// Kerne (0 = alle)
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// Nur diese Schritte, mit Komma getrennt, z. B. hla,kir; was sie brauchen, läuft mit
    #[arg(long, value_delimiter = ',')]
    tools: Vec<String>,
    /// Ordner für Zwischendateien beim Ausrichten (Vorgabe: im Ergebnisordner)
    #[arg(long)]
    temp: Option<PathBuf>,
}

/// Rückgabewert: 0 alles fertig, 1 fehlgeschlagen, 2 nicht begonnen
/// (falscher Aufruf oder Ordner belegt), 3 Bericht fertig, aber
/// Schritte fehlen, 4 abgebrochen.
pub fn run(a: RunArgs) -> i32 {
    if a.fastq1.is_none() && a.bam.is_none() && a.cram.is_none() {
        eprintln!("error: one input is needed: --fastq1 (with --fastq2), --bam or --cram");
        return 2;
    }
    let options = Options {
        sample: a.sample,
        dir: a.out,
        fastq1: a.fastq1,
        fastq2: a.fastq2,
        bam: a.bam,
        cram: a.cram,
        reference: a.reference,
        data: DataDir::resolve(a.data_dir),
        threads: a.threads,
        only: a.tools.into_iter().filter(|t| !t.is_empty()).collect(),
        temp: a.temp,
        version: env!("CARGO_PKG_VERSION").to_string(),
    };
    match gc_run::run(&options) {
        Ok(o) => {
            if let Ok(r) = gc_run::Run::load(&options.dir)
                && let Some(h) = r.overall.get("html")
            {
                println!("{}", options.dir.join(h).display());
            }
            o.exit_code()
        }
        Err(e) => {
            // Der Lauf hat nicht begonnen: falsche Angaben oder ein zweiter Lauf im selben Ordner.
            eprintln!("error: {e:#}");
            2
        }
    }
}

#[derive(Args)]
pub struct ToolsArgs {
    /// Als JSON (Schema genome.tools-status.v1)
    #[arg(long)]
    json: bool,
    /// Ordner mit Referenz und Datenbanken (Vorgabe: GENOME_DATA, sonst der des Systems)
    #[arg(long)]
    data_dir: Option<PathBuf>,
}

pub fn tools(a: ToolsArgs) -> Result<()> {
    let data = DataDir::resolve(a.data_dir);
    let pins = tools::pins();
    let list: Vec<Value> = steps::ALL
        .iter()
        .filter(|s| s.id != "index")
        .map(|s| {
            // Ein Werkzeug kann mehrere Schritte rechnen (call-wgs: call, cnv, sv).
            let pin = pins.iter().find(|p| p.bin == s.bin);
            let program = if s.bin == "genome" {
                std::env::current_exe().ok()
            } else {
                tools::find(s.bin)
            };
            let version = match &program {
                _ if s.bin == "genome" => Some(env!("CARGO_PKG_VERSION").to_string()),
                Some(p) => tools::version(p),
                None => None,
            };
            let missing: Vec<Value> = s
                .data
                .iter()
                .filter(|p: &&Part| !p.present(&data))
                .map(|p| {
                    json!({
                        "part": p.id(),
                        "name": { "en": p.name().0, "de": p.name().1 },
                        "path": p.path(&data).display().to_string(),
                        "command": p.command(),
                    })
                })
                .collect();
            json!({
                "id": s.id,
                "name": { "en": s.name.0, "de": s.name.1 },
                "tool": s.bin,
                "version": version,
                "pinned": pin.map(|p| json!({
                    "version": p.version, "commit": p.commit, "repo": p.repo,
                })),
                "program": program.as_ref().map(|p| p.display().to_string()),
                "available": program.is_some() && missing.is_empty(),
                "inputs": if s.id == "fq2bam" { json!(["fastq"]) }
                    else if s.reads_alignment { json!(["bam", "cram"]) }
                    else { json!(["vcf"]) },
                "needs": s.needs,
                "missing": missing,
            })
        })
        .collect();
    if a.json {
        let all = json!({
            "schema": "genome.tools-status.v1",
            "version": env!("CARGO_PKG_VERSION"),
            "data_dir": data.root.display().to_string(),
            "tools": list,
        });
        println!("{}", serde_json::to_string_pretty(&all)?);
        return Ok(());
    }
    println!("data: {}", data.root.display());
    for t in &list {
        let state = if t["available"] == true {
            "ready".to_string()
        } else if t["program"].is_null() {
            "program not installed".to_string()
        } else {
            let get: Vec<&str> = t["missing"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|m| m["command"].as_str())
                .collect();
            format!("data missing: {}", get.join(" && "))
        };
        println!(
            "{:<8} {:<12} {:<8} {state}",
            t["id"].as_str().unwrap_or_default(),
            t["tool"].as_str().unwrap_or_default(),
            t["version"].as_str().unwrap_or("-"),
        );
    }
    Ok(())
}

#[derive(Args)]
pub struct ReportArgs {
    /// Ordner eines Laufs von `genome run`
    folder: PathBuf,
}

pub fn report(a: ReportArgs) -> Result<()> {
    let run = gc_run::Run::load(&a.folder)
        .with_context(|| format!("{}: kein Lauf (run.json fehlt)", a.folder.display()))?;
    for (_, path) in gc_report::write(&a.folder, &serde_json::to_value(&run)?)? {
        println!("{}", path.display());
    }
    Ok(())
}
