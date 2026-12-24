//! Die eigenen Werkzeuge finden und als Kindprozess starten.

use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::mpsc;
use std::time::{Duration, Instant};

use serde_json::{Value, json};

use crate::error::{self, DataError, Result};

/// `GENOME_TOOLS`, dann `tools/` neben `genome`, dann neben `genome`. Bewusst nicht im PATH:
/// So läuft nie unbemerkt eine andere Version.
pub fn find(name: &str) -> Option<PathBuf> {
    let file = format!("{name}{}", std::env::consts::EXE_SUFFIX);
    let mut folders = Vec::new();
    if let Some(d) = std::env::var_os("GENOME_TOOLS").filter(|d| !d.is_empty()) {
        folders.push(PathBuf::from(d));
    }
    if let Some(d) = std::env::current_exe()
        .ok()
        .and_then(|p| p.parent().map(Path::to_path_buf))
    {
        folders.push(d.join("tools"));
        folders.push(d);
    }
    folders
        .into_iter()
        .map(|d| d.join(&file))
        .find(|p| p.is_file())
}

pub fn need(name: &str) -> Result<PathBuf> {
    find(name).ok_or_else(|| {
        DataError::new(
            "DATEN.PROGRAMM_FEHLT",
            format!("Das Programm {name} fehlt"),
            json!({ "programm": name }),
            "Es liegt weder in GENOME_TOOLS noch im Ordner tools neben genome noch neben genome",
            "Das vollständige Genome-Paket verwenden oder GENOME_TOOLS auf den Ordner mit den Programmen setzen",
        )
    })
}

/// Kurze Abfrage: Rückgabewert und Standardausgabe, `None`, wenn das Programm nicht startet.
pub fn ask(program: &Path, args: &[&str]) -> Option<(i32, String)> {
    let out = Command::new(program)
        .args(args)
        .stdin(Stdio::null())
        .stderr(Stdio::null())
        .output()
        .ok()?;
    Some((
        out.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&out.stdout).trim().to_string(),
    ))
}

/// Liest, was ein Programm seit dem letzten Mal an sein eigenes Protokoll angehängt hat.
struct Follower {
    path: PathBuf,
    at: u64,
    rest: Vec<u8>,
}

impl Follower {
    fn lines(&mut self) -> Vec<String> {
        let Ok(mut f) = std::fs::File::open(&self.path) else {
            return Vec::new();
        };
        if f.seek(SeekFrom::Start(self.at)).is_err() {
            return Vec::new();
        }
        self.at += f.read_to_end(&mut self.rest).unwrap_or(0) as u64;
        // Eine angefangene Zeile bleibt für das nächste Mal liegen.
        let Some(end) = self.rest.iter().rposition(|&b| b == b'\n') else {
            return Vec::new();
        };
        let whole: Vec<u8> = self.rest.drain(..=end).collect();
        String::from_utf8_lossy(&whole)
            .lines()
            .map(str::to_string)
            .collect()
    }
}

/// Startet ein Programm, schreibt seine Ausgabe nach `log` und gibt sie an das Protokoll weiter.
/// `own_log`: eigenes Protokoll des Programms (`genome.log.v1`), aus dem der Fortschritt kommt.
pub fn run(
    part: &'static str,
    program: &Path,
    args: &[&std::ffi::OsStr],
    log: &Path,
    own_log: Option<&Path>,
) -> Result<()> {
    let name = program
        .file_stem()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_default();
    let mut stage = gc_log::stage(
        &format!("daten.{part}.{name}"),
        json!({ "programm": program.display().to_string(),
                "argumente": args.iter().map(|a| a.to_string_lossy()).collect::<Vec<_>>(),
                "ausgabe": log.display().to_string() }),
    );
    let failed = |what: String, last: &str| {
        DataError::new(
            "DATEN.KINDPROZESS",
            what,
            json!({ "programm": program.display().to_string(), "ausgabe": log.display().to_string() }),
            if last.is_empty() {
                "Das Programm hat keinen Grund genannt".to_string()
            } else {
                last.to_string()
            },
            "Ausgabe des Programms ansehen und denselben Befehl noch einmal starten",
        )
    };
    let mut out = std::fs::File::create(log).map_err(|e| error::io(log, &e))?;
    let mut child = Command::new(program)
        .args(args)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| failed(format!("{name} startet nicht: {e}"), ""))?;
    // Beide Ausgaben gleichzeitig lesen, sonst bleibt das Kind an einer vollen Leitung stehen.
    let (tx, rx) = mpsc::channel::<String>();
    let mut readers = Vec::new();
    let streams: [Option<Box<dyn Read + Send>>; 2] = [
        child.stdout.take().map(|s| Box::new(s) as _),
        child.stderr.take().map(|s| Box::new(s) as _),
    ];
    for stream in streams.into_iter().flatten() {
        let tx = tx.clone();
        readers.push(std::thread::spawn(move || {
            for line in BufReader::new(stream).split(b'\n').map_while(|l| l.ok()) {
                let _ = tx.send(String::from_utf8_lossy(&line).trim_end().to_string());
            }
        }));
    }
    drop(tx);
    let mut last = String::new();
    let mut follower = own_log.map(|p| Follower {
        path: p.to_path_buf(),
        at: 0,
        rest: Vec::new(),
    });
    let mut quiet = Instant::now();
    loop {
        let line = match rx.recv_timeout(Duration::from_secs(2)) {
            Ok(line) => line,
            Err(mpsc::RecvTimeoutError::Timeout) => {
                let news = follower.as_mut().map(Follower::lines).unwrap_or_default();
                // Von mehreren Meldungen seit dem letzten Blick zählt nur die neueste.
                if let Some(f) = news.iter().rev().find_map(|l| progress_line(part, l)) {
                    gc_log::info("DATEN.FORTSCHRITT", &name, f);
                    quiet = Instant::now();
                } else if quiet.elapsed() >= Duration::from_secs(10) {
                    stage.heartbeat(0, || json!({ "letzte_zeile": last }));
                    quiet = Instant::now();
                }
                continue;
            }
            Err(mpsc::RecvTimeoutError::Disconnected) => break,
        };
        writeln!(out, "{line}").map_err(|e| error::io(log, &e))?;
        if line.trim().is_empty() {
            continue;
        }
        match progress_line(part, &line) {
            Some(fields) => gc_log::info("DATEN.FORTSCHRITT", &name, fields),
            None => {
                gc_log::debug("DATEN.PROGRAMMZEILE", &line, json!({ "programm": name }));
                last = line;
            }
        }
    }
    for r in readers {
        let _ = r.join();
    }
    let status = child
        .wait()
        .map_err(|e| failed(format!("{name}: {e}"), ""))?;
    if !status.success() {
        return Err(failed(format!("{name} ist gescheitert ({status})"), &last));
    }
    stage.finish(json!({}));
    Ok(())
}

/// Fortschritt aus einer Zeile `genome.log.v1` eines Werkzeugs, gleich ob die Felder oben oder
/// unter `fields` stehen.
fn progress_line(part: &str, line: &str) -> Option<Value> {
    let v: Value = serde_json::from_str(line).ok()?;
    let f = if v["fields"]["done"].is_number() {
        &v["fields"]
    } else {
        &v
    };
    let (done, total) = (f["done"].as_f64()?, f["total"].as_f64()?);
    let step = f["stage"]
        .as_str()
        .or(f["step"].as_str())
        .or(f["stufe"].as_str());
    let step = step.unwrap_or("");
    // anno-wgs nennt beim Laden keine Einheit, es sind Bytes.
    let unit = if step == "pack_download" { "bytes" } else { "" };
    Some(json!({
        "teil": part,
        "stufe": step,
        "done": done as u64, "total": total as u64,
        "unit": f["unit"].as_str().unwrap_or(unit), "eta_s": f["eta_s"],
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Das Testprogramm selbst dient als Kindprozess, damit der Test auf jedem System läuft.
    #[test]
    fn a_failing_program_is_reported_with_its_last_words() {
        let me = std::env::current_exe().unwrap();
        let log = std::env::temp_dir().join(format!("gc-data-kind-{}.txt", std::process::id()));
        run("kir", &me, &["--list".as_ref()], &log, None).unwrap();
        assert!(std::fs::read_to_string(&log).unwrap().contains(": test"));
        let e = run("kir", &me, &["--gibt-es-nicht".as_ref()], &log, None).unwrap_err();
        assert_eq!(e.code, "DATEN.KINDPROZESS");
        assert!(e.cause.contains("gibt-es-nicht"), "{}", e.cause);
        std::fs::remove_file(log).unwrap();
    }

    #[test]
    fn a_growing_log_is_read_line_by_line() {
        let p = std::env::temp_dir().join(format!("gc-data-folgen-{}.jsonl", std::process::id()));
        let mut f = Follower {
            path: p.clone(),
            at: 0,
            rest: Vec::new(),
        };
        assert!(f.lines().is_empty());
        std::fs::write(&p, "eins\nzw").unwrap();
        assert_eq!(f.lines(), ["eins"]);
        std::fs::write(&p, "eins\nzwei\ndrei\n").unwrap();
        assert_eq!(f.lines(), ["zwei", "drei"]);
        std::fs::remove_file(p).unwrap();
    }

    #[test]
    fn progress_of_both_dialects_is_understood() {
        let a = progress_line(
            "anno",
            r#"{"kind":"progress","step":"packs","done":3,"total":9,"unit":"bytes","eta_s":4}"#,
        )
        .unwrap();
        assert_eq!(
            (a["done"].as_u64(), a["stufe"].as_str()),
            (Some(3), Some("packs"))
        );
        let b = progress_line("loci", r#"{"fields":{"done":1,"total":2,"stufe":"x"}}"#).unwrap();
        assert_eq!(b["total"], 2);
        assert!(progress_line("loci", "3 von 9").is_none());
    }
}
