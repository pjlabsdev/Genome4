//! Werkzeuge am festgelegten Commit bauen. Fertige Programme liegen im Zwischenspeicher, damit
//! ein neuer Pin nur das eine Werkzeug neu baut und nicht alle.

use crate::pins::Tool;
use crate::{licenses, system};
use anyhow::{Context, Result, ensure};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Bei jeder Änderung an Bauschaltern oder am Inhalt eines Eintrags erhöhen.
const RECIPE: u32 = 1;

/// Alle Werkzeuge bauen, `parallel` zugleich: das Binden mit LTO nutzt je Werkzeug nur einen
/// Kern. Fertige bleiben im Zwischenspeicher, auch wenn ein anderes scheitert.
pub fn tools(list: &[Tool], cache: &Path, work: &Path, parallel: usize) -> Result<Vec<PathBuf>> {
    let next = AtomicUsize::new(0);
    let done: Vec<OnceLock<Result<PathBuf>>> = list.iter().map(|_| OnceLock::new()).collect();
    std::thread::scope(|scope| {
        for _ in 0..parallel.clamp(1, list.len().max(1)) {
            scope.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(t) = list.get(i) else { break };
                    let _ = done[i].set(tool(t, cache, work));
                }
            });
        }
    });
    done.into_iter()
        .zip(list)
        .map(|(d, t)| {
            d.into_inner()
                .context("nicht gebaut")?
                .with_context(|| t.bin.clone())
        })
        .collect()
}

/// Ordner mit `<bin>[.exe]`, `LICENSE.txt` und `THIRD-PARTY.txt`.
fn tool(t: &Tool, cache: &Path, work: &Path) -> Result<PathBuf> {
    let (triple, release) = system::rustc()?;
    let dir = cache.join(format!(
        "{}-{}-{triple}-{release}-r{RECIPE}",
        t.bin,
        &t.commit[..12]
    ));
    if dir.is_dir() {
        eprintln!("{}: aus dem Zwischenspeicher", t.bin);
        return Ok(dir);
    }

    let source = work.join(&t.id);
    if source.exists() {
        fs::remove_dir_all(&source)?;
    }
    checkout(t, &source)?;
    let meta = licenses::metadata(&source, &triple)?;
    let package = find_bin(&meta, &t.bin)
        .with_context(|| format!("{}: Programm {} nicht gefunden", t.repo, t.bin))?;
    ensure!(
        package.version == t.version,
        "{}: tools.json nennt Version {}, der Commit hat {}",
        t.bin,
        t.version,
        package.version
    );

    let target = source.join("target");
    let variable = format!("{}_COMMIT", t.bin.to_uppercase().replace('-', "_"));
    system::cargo_build(
        &source,
        &target,
        &["--bin", &t.bin],
        (&variable, &t.commit[..12]),
    )?;

    // Erst vollständig füllen, dann umbenennen: ein abgebrochener Bau gilt nie als fertig.
    let part = dir.with_extension("teil");
    if part.exists() {
        fs::remove_dir_all(&part)?;
    }
    fs::create_dir_all(&part)?;
    let exe = system::exe(&t.bin);
    fs::copy(target.join("release").join(&exe), part.join(&exe))?;
    fs::copy(source.join("LICENSE"), part.join("LICENSE.txt"))
        .with_context(|| format!("{}: LICENSE fehlt", t.repo))?;
    fs::write(
        part.join("THIRD-PARTY.txt"),
        licenses::collect(&meta, &package.name)?,
    )?;
    fs::rename(&part, &dir)?;
    fs::remove_dir_all(&source).ok();
    Ok(dir)
}

/// Trägt der Ordner den Namen eines Eintrags im Zwischenspeicher (`…-r<Nummer>`)?
pub fn is_entry(path: &Path) -> bool {
    path.join("THIRD-PARTY.txt").is_file()
        && path
            .file_name()
            .and_then(|n| n.to_str()?.rsplit_once("-r"))
            .is_some_and(|(_, n)| n.parse::<u32>().is_ok())
}

pub struct Package {
    pub name: String,
    pub version: String,
}

/// Paket des Arbeitsbereichs, das das Programm `bin` baut.
pub fn find_bin(meta: &serde_json::Value, bin: &str) -> Option<Package> {
    let members = meta["workspace_members"].as_array()?;
    meta["packages"]
        .as_array()?
        .iter()
        .filter(|p| members.contains(&p["id"]))
        .find(|p| {
            p["targets"].as_array().is_some_and(|ts| {
                ts.iter().any(|t| {
                    t["name"] == bin
                        && t["kind"]
                            .as_array()
                            .is_some_and(|k| k.iter().any(|k| k == "bin"))
                })
            })
        })
        .map(|p| Package {
            name: p["name"].as_str().unwrap_or("").to_string(),
            version: p["version"].as_str().unwrap_or("").to_string(),
        })
}

fn checkout(t: &Tool, dir: &Path) -> Result<()> {
    fs::create_dir_all(dir)?;
    let git = |args: &[&str]| {
        // Ohne autocrlf=false bekämen eingebaute Datendateien unter Windows andere Bytes.
        let mut cmd = Command::new("git");
        cmd.arg("-C").arg(dir);
        cmd.args([
            "-c",
            "core.autocrlf=false",
            "-c",
            "advice.detachedHead=false",
        ]);
        cmd.args(args);
        cmd
    };
    system::run(&mut git(&["init", "--quiet"]))?;
    let url = format!("https://github.com/{}", t.repo);
    system::run(&mut git(&[
        "fetch", "--quiet", "--depth", "1", &url, &t.commit,
    ]))?;
    system::run(&mut git(&["checkout", "--quiet", "FETCH_HEAD"]))?;
    let head = system::output(&mut git(&["rev-parse", "HEAD"]))?;
    ensure!(
        head.trim().eq_ignore_ascii_case(&t.commit),
        "{}: Commit {} erwartet, erhalten {}",
        t.repo,
        t.commit,
        head.trim()
    );
    Ok(())
}
