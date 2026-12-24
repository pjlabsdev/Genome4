//! `gc-report`: der Gesamtbericht eines Laufs.
//!
//! Er rechnet nichts. Jede Aussage und jede Zahl stammt aus genau einem Berichtsteil
//! (`genome.report.v1`) eines Werkzeugs. Fehlt ein Teil, ist er beschädigt oder gehört er zu einer
//! anderen Eingabe, steht das im Bericht.

mod chart;
mod html;
mod part;

pub use part::{Part, crc32, resolve};

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use serde_json::{Value, json};

pub const SCHEMA: &str = "genome.overall.v1";

/// Reihenfolge der Kapitel. Schritte, die hier fehlen, folgen danach.
const ORDER: &[&str] = &[
    "qc", "anno", "call", "sv", "cnv", "brca12", "loci", "hla", "kir", "lpa", "apoe",
];
/// Schritte ohne eigenes Kapitel; sie stehen nur in der Übersicht.
const NO_CHAPTER: &[&str] = &["report", "index", "fq2bam"];

/// Text in beiden Sprachen: (englisch, deutsch).
pub(crate) type Both = (String, String);

pub(crate) struct Chapter {
    pub id: String,
    pub name: Both,
    pub step: Value,
    pub part: Option<Part>,
}

pub(crate) struct Report {
    pub run: Value,
    pub chapters: Vec<Chapter>,
    /// (Kapitel, Text)
    pub warnings: Vec<(String, Both)>,
}

fn both(v: &Value) -> Both {
    (
        v["en"].as_str().unwrap_or_default().to_string(),
        v["de"].as_str().unwrap_or_default().to_string(),
    )
}

/// Alle Dateigrößen, die zu diesem Lauf gehören: Eingaben und Ergebnisse der Schritte.
fn known_sizes(dir: &Path, run: &Value) -> Vec<u64> {
    let mut out: Vec<u64> = run["input"]["files"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|f| f["bytes"].as_u64())
        .collect();
    for s in run["steps"].as_array().into_iter().flatten() {
        for f in s["files"].as_object().into_iter().flatten() {
            if let Some(m) = f.1.as_str().and_then(|p| dir.join(p).metadata().ok()) {
                out.push(m.len());
            }
        }
    }
    out
}

fn collect(dir: &Path, run: &Value) -> Report {
    let steps: Vec<&Value> = run["steps"].as_array().into_iter().flatten().collect();
    let place = |s: &Value| {
        let id = s["id"].as_str().unwrap_or_default();
        ORDER.iter().position(|o| *o == id).unwrap_or(ORDER.len())
    };
    let mut wanted: Vec<&Value> = steps
        .iter()
        .copied()
        .filter(|s| !NO_CHAPTER.contains(&s["id"].as_str().unwrap_or_default()))
        .collect();
    wanted.sort_by_key(|s| place(s));
    let sizes = known_sizes(dir, run);
    let mut warnings = Vec::new();
    let mut chapters = Vec::new();
    for s in steps
        .iter()
        .filter(|s| NO_CHAPTER.contains(&s["id"].as_str().unwrap_or_default()))
    {
        if s["state"] == "failed" {
            warnings.push((String::new(), both(&s["reason"])));
        }
    }
    for s in wanted {
        let id = s["id"].as_str().unwrap_or_default().to_string();
        let mut warn = |en: String, de: String| warnings.push((id.clone(), (en, de)));
        let mut part = None;
        if s["state"] == "done" {
            match s["files"]["report"].as_str() {
                None => warn(
                    "the tool wrote no report part; see its own files".into(),
                    "das Werkzeug hat keinen Berichtsteil geschrieben, siehe seine Dateien".into(),
                ),
                Some(p) => match Part::load(&dir.join(p)) {
                    Ok(x) => {
                        if x.intact == Some(false) {
                            warn(
                                "the checksum of the report part does not match: it was changed after the run".into(),
                                "die Prüfsumme des Berichtsteils passt nicht: Er wurde nach dem Lauf verändert".into(),
                            );
                        }
                        let inputs: Vec<u64> = x.value["head"]["inputs"]
                            .as_array()
                            .into_iter()
                            .flatten()
                            .filter_map(|i| i["bytes"].as_u64())
                            .collect();
                        if !inputs.is_empty() && !inputs.iter().any(|b| sizes.contains(b)) {
                            warn(
                                "the report part was made from another input file".into(),
                                "der Berichtsteil stammt von einer anderen Eingabedatei".into(),
                            );
                        }
                        if x.value["quality"]["ok"] == false {
                            let failing = |de: bool| {
                                x.value["quality"]["items"]
                                    .as_array()
                                    .into_iter()
                                    .flatten()
                                    .filter(|q| q["ok"] == false)
                                    .map(|q| resolve(x.messages(de), &q["label"]))
                                    .collect::<Vec<_>>()
                                    .join(", ")
                            };
                            warn(
                                format!("run quality outside the requirement: {}", failing(false)),
                                format!("Qualität außerhalb der Vorgabe: {}", failing(true)),
                            );
                        }
                        part = Some(x);
                    }
                    Err(e) => warn(
                        format!("the report part cannot be read: {e:#}"),
                        format!("der Berichtsteil ist nicht lesbar: {e:#}"),
                    ),
                },
            }
            if !s["reason"].is_null() {
                let r = both(&s["reason"]);
                warn(r.0, r.1);
            }
        } else {
            let r = both(&s["reason"]);
            let failed = s["state"] == "failed";
            warn(
                format!("{}: {}", if failed { "failed" } else { "not run" }, r.0),
                format!(
                    "{}: {}",
                    if failed {
                        "fehlgeschlagen"
                    } else {
                        "nicht gelaufen"
                    },
                    r.1
                ),
            );
        }
        chapters.push(Chapter {
            name: both(&s["name"]),
            step: s.clone(),
            id,
            part,
        });
    }
    Report {
        run: run.clone(),
        chapters,
        warnings,
    }
}

/// Setzt den Gesamtbericht aus dem Stand des Laufs (`run.json`) und schreibt
/// `<Probe>.genome.html` und `<Probe>.genome.report.json` in den Ordner.
pub fn write(dir: &Path, run: &Value) -> Result<Vec<(String, PathBuf)>> {
    if run["schema"] != "genome.run.v1" {
        bail!("kein Lauf: schema ist {}", run["schema"]);
    }
    let sample = run["sample"].as_str().context("Probe fehlt in run.json")?;
    let report = collect(dir, run);
    let html_path = dir.join(format!("{sample}.genome.html"));
    let json_path = dir.join(format!("{sample}.genome.report.json"));
    let summary = overview(&report);
    let mut text = serde_json::to_string_pretty(&summary)?;
    text.push('\n');
    replace(&json_path, text.as_bytes())?;
    replace(&html_path, html::page(&report).as_bytes())?;
    Ok(vec![
        ("html".into(), html_path),
        ("report".into(), json_path),
    ])
}

fn replace(path: &Path, bytes: &[u8]) -> Result<()> {
    let mut part = path.as_os_str().to_owned();
    part.push(".part");
    std::fs::write(&part, bytes).with_context(|| format!("{} schreiben", path.display()))?;
    std::fs::rename(&part, path).with_context(|| format!("{} umbenennen", path.display()))
}

/// Maschinenlesbare Fassung: Kernaussagen in beiden Sprachen mit Verweis auf ihren Teil.
fn overview(r: &Report) -> Value {
    let chapters: Vec<Value> = r
        .chapters
        .iter()
        .map(|c| {
            let findings: Vec<Value> = c
                .part
                .iter()
                .flat_map(|p| {
                    p.value["findings"]
                        .as_array()
                        .into_iter()
                        .flatten()
                        .map(|f| {
                            json!({
                                "id": f["id"],
                                "text": {
                                    "en": resolve(p.messages(false), &f["text"]),
                                    "de": resolve(p.messages(true), &f["text"]),
                                },
                                "level": f["certainty"]["level"],
                                "source": f["source"],
                            })
                        })
                })
                .collect();
            json!({
                "id": c.id,
                "name": c.step["name"],
                "tool": c.step["tool"],
                "version": c.step["version"],
                "state": c.step["state"],
                "reason": c.step["reason"],
                "report": c.step["files"]["report"],
                "html": c.step["files"]["html"],
                "checksum": c.part.as_ref().map(|p| p.value["checksum"]["value"].clone()),
                "intact": c.part.as_ref().and_then(|p| p.intact),
                "quality_ok": c.part.as_ref().map(|p| p.value["quality"]["ok"].clone()),
                "findings": findings,
            })
        })
        .collect();
    json!({
        "schema": SCHEMA,
        "version": r.run["version"],
        "run": r.run["run"],
        "sample": r.run["sample"],
        "input": r.run["input"],
        "assembly": r.run["assembly"],
        "started": r.run["started"],
        "warnings": r.warnings.iter().map(|(id, t)| json!({
            "chapter": id, "text": { "en": t.0, "de": t.1 }
        })).collect::<Vec<_>>(),
        "chapters": chapters,
    })
}

#[cfg(test)]
mod tests;
