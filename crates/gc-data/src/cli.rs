//! Der Unterbefehl `genome data`.

use std::path::PathBuf;

use clap::{Args, Subcommand};
use gc_schema::Envelope;
use serde_json::json;

use crate::{DataError, GetOptions, IndexBuilder, Part, PartState, Result, Status};

#[derive(Args)]
pub struct DataArgs {
    /// Datenordner (Vorgabe: GENOME_DATA, sonst der Datenordner des Systems)
    #[arg(long, global = true)]
    data_dir: Option<PathBuf>,
    /// Zustand als JSON (Schema `genome.data.v1`) statt als Tabelle ausgeben
    #[arg(long, global = true)]
    json: bool,
    #[command(subcommand)]
    command: DataCommand,
}

#[derive(Subcommand)]
enum DataCommand {
    /// Zeigen, was da ist und was fehlt. Lädt nichts und rechnet keine Prüfsummen.
    Status,
    /// Fehlende Teile laden, prüfen und bauen. Ein abgebrochener Lauf wird fortgesetzt.
    Get {
        /// ref, index, hla, kir, anno, loci oder all
        #[arg(required = true, value_parser = parts)]
        teile: Vec<Parts>,
        /// Vorhandenes statt eines Downloads: für `ref` eine FASTA (auch gzip), für `anno` der Ordner
        /// mit den Stücken des Datenpakets. Geprüft wird beides.
        #[arg(long)]
        from: Option<PathBuf>,
        /// Protokoll als JSON-Zeilen (Vorgabe: `genome-data.log.jsonl` im Datenordner)
        #[arg(long)]
        log: Option<PathBuf>,
    },
    /// Alle Prüfsummen nachrechnen.
    Verify {
        /// Protokoll als JSON-Zeilen (Vorgabe: `genome-data.log.jsonl` im Datenordner)
        #[arg(long)]
        log: Option<PathBuf>,
    },
}

#[derive(Clone)]
struct Parts(Vec<Part>);

fn parts(s: &str) -> std::result::Result<Parts, String> {
    if s == "all" {
        return Ok(Parts(Part::ALL.to_vec()));
    }
    Part::parse(s)
        .map(|p| Parts(vec![p]))
        .ok_or_else(|| "erlaubt sind ref, index, hla, kir, anno, loci und all".to_string())
}

/// Rückgabewert: 0 = fertig, 3 = ein Teil von mehreren gescheitert, 1 = gescheitert,
/// 2 = falscher Aufruf.
pub fn run(args: DataArgs, build_index: IndexBuilder<'_>) -> i32 {
    match execute(&args, build_index) {
        Ok(code) => code,
        Err(e) => {
            // Ohne Protokoll (etwa bei `status`) steht der Fehler sonst nirgends.
            if gc_log::run_id().is_some() {
                e.log();
                gc_log::run_end(false, json!({ "fehler": e.to_string() }));
            } else {
                eprintln!("Fehler: {e}");
            }
            1
        }
    }
}

fn execute(args: &DataArgs, build_index: IndexBuilder<'_>) -> Result<i32> {
    let dir = crate::data_dir(args.data_dir.clone())?;
    let (requested, failed) = match &args.command {
        DataCommand::Status => (0, Vec::new()),
        DataCommand::Get { teile, from, log } => {
            let chosen: Vec<Part> = Part::ALL
                .iter()
                .copied()
                .filter(|p| teile.iter().any(|t| t.0.contains(p)))
                .collect();
            if let Some(p) = from {
                let (part, kind) = if p.is_dir() {
                    (
                        Part::Anno,
                        "Ein Ordner bei --from gilt nur für den Teil anno",
                    )
                } else {
                    (Part::Ref, "Eine Datei bei --from gilt nur für den Teil ref")
                };
                if !chosen.contains(&part) {
                    eprintln!("Fehler: {kind}");
                    return Ok(2);
                }
            }
            let lock = crate::lock(&dir)?;
            start_log(&dir, "data.get", log)?;
            gc_log::run_header(json!({
                "ordner": dir.display().to_string(),
                "teile": chosen.iter().map(|p| p.id()).collect::<Vec<_>>(),
                "from": from.as_ref().map(|p| p.display().to_string()),
            }));
            let n = chosen.len();
            let options = GetOptions {
                parts: chosen,
                from: from.clone(),
                build_index,
            };
            (n, crate::get(&dir, &lock, &options)?)
        }
        DataCommand::Verify { log } => {
            let lock = crate::lock(&dir)?;
            start_log(&dir, "data.verify", log)?;
            gc_log::run_header(json!({ "ordner": dir.display().to_string() }));
            (1, crate::verify(&dir, &lock)?)
        }
    };
    let status = crate::status(&dir);
    if gc_log::run_id().is_some() {
        gc_log::run_end(
            failed.is_empty(),
            json!({
                "gescheitert": failed.iter().map(|(p, e)| json!({ "teil": p.id(), "code": e.code })).collect::<Vec<_>>(),
                "bereit": status.parts.iter().filter(|p| p.state == PartState::Ready).map(|p| p.id).collect::<Vec<_>>(),
            }),
        );
    }
    if args.json {
        let text = Envelope::new("genome.data.v1", &status)
            .to_json()
            .expect("Zustand ist immer JSON");
        println!("{text}");
    } else {
        print!("{}", table(&status));
        for (part, e) in &failed {
            println!("\n{} gescheitert: {e}", part.id());
        }
    }
    Ok(match failed.len() {
        0 => 0,
        n if n < requested => 3,
        _ => 1,
    })
}

fn start_log(dir: &std::path::Path, tool: &str, log: &Option<PathBuf>) -> Result<()> {
    let path = log
        .clone()
        .unwrap_or_else(|| dir.join("genome-data.log.jsonl"));
    gc_log::init(gc_log::Config {
        tool: tool.to_string(),
        version: env!("CARGO_PKG_VERSION").to_string(),
        level: gc_log::Level::Info,
        jsonl: Some(path.clone()),
        stderr: true,
    })
    .map_err(|e: std::io::Error| -> DataError { crate::error::io(&path, &e) })?;
    gc_log::install_panic_hook();
    Ok(())
}

fn table(s: &Status) -> String {
    let mut out = format!("Datenordner: {}\n", s.data_dir);
    if let Some(free) = s.free_bytes {
        out.push_str(&format!("Frei: {}\n", crate::human(free)));
    }
    out.push('\n');
    for p in &s.parts {
        let state = match p.state {
            PartState::Missing => "fehlt",
            PartState::Partial => "unvollständig",
            PartState::Ready => "bereit",
            PartState::Outdated => "veraltet",
        };
        let size = match (p.state, p.bytes_needed) {
            (PartState::Ready, _) | (_, None) => crate::human(p.bytes_present),
            (_, Some(n)) => format!("{} von {}", crate::human(p.bytes_present), crate::human(n)),
        };
        out.push_str(&format!(
            "{:<6} {state:<14} {size:<20} {}\n",
            p.id, p.version
        ));
        if let Some(note) = &p.note {
            out.push_str(&format!("       {note}\n"));
        }
        if p.state != PartState::Ready {
            out.push_str(&format!("       {}\n", p.command));
        }
    }
    out
}
