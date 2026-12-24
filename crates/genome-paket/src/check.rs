//! Prüft ein fertiges Archiv so, wie es beim Nutzer ankommt: auspacken in einen Ordner mit
//! Leerzeichen und Umlaut, Prüfsummen vergleichen, jedes Programm ohne `PATH` starten.

use crate::layout::{FOLDER, Layout};
use crate::lock::{self, Lock};
use crate::{archive, calls, system};
use anyhow::{Context, Result, bail, ensure};
use serde_json::Value;
use std::fs;
use std::path::Path;
use std::process::Command;

pub fn archive_file(file: &Path, work: &Path) -> Result<()> {
    let dir = work.join("Prüfung mit Leerzeichen");
    if dir.exists() {
        fs::remove_dir_all(&dir)?;
    }
    fs::create_dir_all(&dir)?;
    archive::unpack(file, &dir)?;
    folder(&dir.join(FOLDER))?;
    fs::remove_dir_all(&dir)?;
    Ok(())
}

pub fn folder(root: &Path) -> Result<()> {
    let root = std::path::absolute(root)?;
    let l = Layout::detect(&root);
    let lock = Lock::read(&l.lock)?;
    ensure!(lock.schema == lock::SCHEMA, "Schema {}", lock.schema);
    ensure!(
        lock.system == system::name(),
        "Paket für {} auf {}",
        lock.system,
        system::name()
    );

    let entries = lock
        .tools
        .iter()
        .map(|e| (e, l.tools.join(system::exe(&e.bin))))
        .chain([(&lock.genome, l.genome())]);
    for (entry, path) in entries {
        ensure!(
            lock::sha256(&path)? == entry.sha256,
            "{}: Prüfsumme stimmt nicht",
            entry.bin
        );
        libraries(&path)?;
        let version = system::output(isolated(&path).arg("--version"))
            .with_context(|| format!("{} startet nicht", entry.bin))?;
        let first = version.lines().next().unwrap_or("").trim();
        ensure!(
            first
                .split(|c: char| !(c.is_ascii_alphanumeric() || matches!(c, '.' | '-' | '_')))
                .any(|w| w == entry.version || w.strip_prefix('v') == Some(&entry.version)),
            "{} meldet {first:?}, erwartet {}",
            entry.bin,
            entry.version
        );
        println!("ok  {:<12} {first}", entry.bin);
    }
    if l.gui().is_file() {
        libraries(&l.gui())?;
        // Nur dort hat jeder Rechner der CI einen Bildschirm mit Grafiktreiber.
        if system::MACOS {
            gui_starts(&l.gui(), &root.with_file_name("Heimordner"))?;
            println!("ok  Oberfläche startet");
        } else {
            println!("ok  Oberfläche vorhanden, Start hier nicht geprüft");
        }
    }

    let help = system::output(isolated(&l.genome()).arg("--help"))?;
    if help.lines().any(|x| x.trim_start().starts_with("tools ")) {
        tools_found(&l, &lock)?;
        println!("ok  genome findet alle Werkzeuge");
    } else {
        println!("--  genome kennt den Befehl tools noch nicht, Suche der Werkzeuge ungeprüft");
    }
    calls::check(&l, &root.with_file_name("Probelauf"))?;
    println!("ok  genome run und alle Werkzeuge verstehen sich");
    if system::MACOS {
        for path in l.bundle.iter().cloned().chain([l.genome()]) {
            system::run(
                Command::new("codesign")
                    .args(["--verify", "--deep", "--strict"])
                    .arg(path),
            )?;
        }
        println!("ok  Signaturen gültig");
    }
    Ok(())
}

/// Kein `PATH`: ein Werkzeug, das ein fremdes Programm bräuchte, fiele hier auf.
fn isolated(path: &Path) -> Command {
    let mut cmd = Command::new(path);
    cmd.env("PATH", "").env_remove("GENOME_TOOLS");
    cmd
}

/// `genome` muss jedes Werkzeug im Paket selbst finden. `available` zählt hier nicht: es ist
/// erst wahr, wenn auch Referenz und Datenbanken geladen sind.
fn tools_found(l: &Layout, lock: &Lock) -> Result<()> {
    let text = system::output(isolated(&l.genome()).args(["tools", "--json"]))?;
    let json: Value = serde_json::from_str(&text).context("genome tools --json")?;
    let list = json["tools"]
        .as_array()
        .context("genome tools --json ohne Liste tools")?;
    let folder = l.tools.canonicalize()?;
    for entry in &lock.tools {
        let found = list
            .iter()
            .find(|t| t["id"] == entry.id.as_str())
            .with_context(|| format!("genome kennt {} nicht", entry.id))?;
        let program = found["program"]
            .as_str()
            .with_context(|| format!("genome findet {} nicht: {found}", entry.id))?;
        ensure!(
            Path::new(program).canonicalize()?.parent() == Some(&folder),
            "{program} liegt nicht im Paket"
        );
        ensure!(
            found["version"] == entry.version.as_str(),
            "{}: genome liest Version {}, erwartet {}",
            entry.id,
            found["version"],
            entry.version
        );
    }
    Ok(())
}

/// Startet die Oberfläche und beendet sie nach fünf Sekunden wieder. Mit eigenem Heimordner,
/// damit die Prüfung auf einem Arbeitsrechner nie an vorhandene Proben kommt.
fn gui_starts(path: &Path, home: &Path) -> Result<()> {
    fs::create_dir_all(home)?;
    let mut child = isolated(path).env("HOME", home).spawn()?;
    std::thread::sleep(std::time::Duration::from_secs(5));
    if let Some(status) = child.try_wait()? {
        bail!("Oberfläche hat sich gleich beendet: {status}");
    }
    child.kill()?;
    child.wait()?;
    Ok(())
}

/// Nur Bibliotheken, die jedes System mitbringt.
fn libraries(path: &Path) -> Result<()> {
    let foreign: Vec<String> = match std::env::consts::OS {
        "macos" => system::output(Command::new("otool").arg("-L").arg(path))?
            .lines()
            .skip(1)
            .map(|l| l.trim().to_string())
            .filter(|l| !l.starts_with("/usr/lib/") && !l.starts_with("/System/"))
            .collect(),
        "linux" => system::output(Command::new("ldd").arg(path))?
            .lines()
            .map(|l| l.trim().to_string())
            .filter(|l| {
                let name = l.split_whitespace().next().unwrap_or("");
                let name = name.rsplit('/').next().unwrap_or("");
                ![
                    "linux-vdso.so",
                    "ld-linux",
                    "libc.so",
                    "libm.so",
                    "libgcc_s.so",
                    "libdl.so",
                    "libpthread.so",
                    "librt.so",
                    "statically",
                ]
                .iter()
                .any(|ok| name.starts_with(ok))
            })
            .collect(),
        "windows" => {
            let data = fs::read(path)?.to_ascii_uppercase();
            ["VCRUNTIME140", "MSVCP140"]
                .into_iter()
                .filter(|n| {
                    let dll = format!("{n}.DLL");
                    data.windows(dll.len()).any(|w| w == dll.as_bytes())
                })
                .map(str::to_string)
                .collect()
        }
        _ => Vec::new(),
    };
    ensure!(
        foreign.is_empty(),
        "{} braucht fremde Bibliotheken: {}",
        path.display(),
        foreign.join("; ")
    );
    Ok(())
}
