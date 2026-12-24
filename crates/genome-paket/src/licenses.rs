//! Lizenztexte der eingebauten Crates. MIT, BSD und Apache verlangen, dass sie mitgeliefert
//! werden. Grundlage ist der aufgelöste Abhängigkeitsbaum, ohne Test-Abhängigkeiten.

use crate::system;
use anyhow::{Context, Result};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::path::Path;
use std::process::Command;

pub fn metadata(source: &Path, triple: &str) -> Result<Value> {
    let text = system::output(
        Command::new("cargo")
            .current_dir(source)
            .args(["metadata", "--format-version", "1", "--locked"])
            .args(["--filter-platform", triple]),
    )?;
    Ok(serde_json::from_str(&text)?)
}

fn is_license(name: &str) -> bool {
    let n = name.to_uppercase();
    [
        "LICENSE",
        "LICENCE",
        "COPYING",
        "NOTICE",
        "UNLICENSE",
        "OFL",
    ]
    .iter()
    .any(|p| n.starts_with(p))
}

/// Ein Text mit allen Lizenzen der Crates, die in `root` (Paketname) eingebaut sind.
/// Gleiche Texte stehen nur einmal, mit den Crates darüber.
pub fn collect(meta: &Value, root: &str) -> Result<String> {
    let list = |v: &Value| v.as_array().cloned().unwrap_or_default();
    let packages: HashMap<String, Value> = list(&meta["packages"])
        .into_iter()
        .map(|p| (p["id"].as_str().unwrap_or("").to_string(), p))
        .collect();
    let nodes: HashMap<String, Value> = list(&meta["resolve"]["nodes"])
        .into_iter()
        .map(|n| (n["id"].as_str().unwrap_or("").to_string(), n))
        .collect();
    // Nur Mitglieder des Arbeitsbereichs: eine fremde Crate könnte denselben Namen tragen.
    let start = list(&meta["workspace_members"])
        .iter()
        .filter_map(|m| m.as_str())
        .find(|id| packages[*id]["name"] == root)
        .map(str::to_string)
        .with_context(|| format!("Paket {root} nicht im Abhängigkeitsbaum"))?;

    let mut todo = vec![start];
    let mut seen = BTreeSet::new();
    while let Some(id) = todo.pop() {
        if !seen.insert(id.clone()) {
            continue;
        }
        for dep in list(&nodes[&id]["deps"]) {
            // kind: null = normal, "build" = nur beim Bauen, "dev" = nur in Tests
            if list(&dep["dep_kinds"]).iter().any(|k| k["kind"].is_null()) {
                todo.push(dep["pkg"].as_str().unwrap_or("").to_string());
            }
        }
    }

    let mut texts: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut table = BTreeSet::new();
    for id in &seen {
        let p = &packages[id];
        let label = format!(
            "{} {}",
            p["name"].as_str().unwrap_or("?"),
            p["version"].as_str().unwrap_or("?")
        );
        let spdx = p["license"].as_str().unwrap_or("ohne Angabe");
        // Eigene Crates ohne Lizenzangabe sind kein fremder Teil, ihre Schriften schon.
        if !(p["source"].is_null() && p["license"].is_null()) {
            table.insert(format!("{label}: {spdx}"));
        }
        let dir = Path::new(p["manifest_path"].as_str().unwrap_or(""))
            .parent()
            .context("Ordner der Crate")?;
        let mut entries: Vec<_> = std::fs::read_dir(dir)?.collect::<Result<_, _>>()?;
        if let Ok(fonts) = std::fs::read_dir(dir.join("fonts")) {
            entries.extend(fonts.collect::<Result<Vec<_>, _>>()?);
        }
        for entry in entries {
            if entry.path().is_file() && is_license(&entry.file_name().to_string_lossy()) {
                let text = String::from_utf8_lossy(&std::fs::read(entry.path())?)
                    .replace("\r\n", "\n")
                    .trim()
                    .to_string();
                texts.entry(text).or_default().insert(label.clone());
            }
        }
    }
    let mut out = format!("Third-party crates built into {root}\n\n");
    for line in table {
        writeln!(out, "{line}")?;
    }
    for (text, crates) in texts {
        let names: Vec<String> = crates.into_iter().collect();
        writeln!(out, "\n{}\n{}\n\n{text}", "=".repeat(78), names.join(", "))?;
    }
    Ok(out)
}
