//! Paket zusammenstellen, unter macOS signieren und packen.

use crate::layout::{FOLDER, GUI, Layout};
use crate::lock::{self, Entry, Lock};
use crate::pins::Pins;
use crate::{archive, build, calls, licenses, system};
use anyhow::{Context, Result};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

pub struct Options {
    /// Arbeitsbereich Genome 4 (Ordner mit `tools.json`).
    pub root: PathBuf,
    pub out: PathBuf,
    pub cache: PathBuf,
    /// So viele Werkzeuge werden gleichzeitig gebaut.
    pub parallel: usize,
    /// Nicht mehr gebrauchte Einträge im Zwischenspeicher löschen.
    pub prune: bool,
}

pub fn make(options: &Options) -> Result<PathBuf> {
    let pins = Pins::read(&options.root.join("tools.json"))?;
    fs::create_dir_all(&options.out)?;
    fs::create_dir_all(&options.cache)?;
    let out = std::path::absolute(&options.out)?;
    let cache = std::path::absolute(&options.cache)?;
    // Außerhalb des Repos: cargo rechnet die Werkzeuge sonst zum Arbeitsbereich von Genome 4.
    let work = std::env::temp_dir().join(format!("genome-paket-bau-{}", std::process::id()));
    fs::create_dir_all(&work)?;

    let (triple, rustc) = system::rustc()?;
    let meta = licenses::metadata(&options.root, &triple)?;
    let genome = build::find_bin(&meta, "genome").context("Programm genome nicht gefunden")?;
    let gui = build::find_bin(&meta, GUI);
    let commit = system::output(
        Command::new("git")
            .arg("-C")
            .arg(&options.root)
            .args(["rev-parse", "HEAD"]),
    )?
    .trim()
    .to_string();

    let target = std::path::absolute(options.root.join("target"))?;
    for bin in ["genome"].into_iter().chain(gui.as_ref().map(|_| GUI)) {
        system::cargo_build(
            &options.root,
            &target,
            &["--bin", bin],
            ("GENOME_COMMIT", &commit),
        )?;
    }

    let root = out.join(FOLDER);
    if root.exists() {
        fs::remove_dir_all(&root)?;
    }
    let l = Layout::new(&root, system::MACOS && gui.is_some());
    fs::create_dir_all(&l.tools)?;
    fs::create_dir_all(&l.licenses)?;
    fs::create_dir_all(l.lock.parent().context("Ordner der Liste")?)?;

    let release = target.join("release");
    fs::copy(release.join(system::exe("genome")), l.genome())?;
    fs::write(
        l.licenses.join("genome-THIRD-PARTY.txt"),
        licenses::collect(&meta, &genome.name)?,
    )?;
    if let Some(g) = &gui {
        fs::copy(release.join(system::exe(GUI)), l.gui())?;
        fs::write(
            l.licenses.join(format!("{GUI}-THIRD-PARTY.txt")),
            licenses::collect(&meta, &g.name)?,
        )?;
    }

    let built = build::tools(&pins.tools, &cache, &work, options.parallel)?;
    if options.prune {
        for entry in fs::read_dir(&cache)? {
            let path = entry?.path();
            // Nur eigene Einträge: der Ordner ist frei wählbar und könnte anderes enthalten.
            if build::is_entry(&path) && !built.contains(&path) {
                fs::remove_dir_all(&path)?;
            }
        }
    }
    for (t, built) in pins.tools.iter().zip(&built) {
        let exe = system::exe(&t.bin);
        fs::copy(built.join(&exe), l.tools.join(&exe))?;
        for file in ["LICENSE.txt", "THIRD-PARTY.txt"] {
            fs::copy(
                built.join(file),
                l.licenses.join(format!("{}-{file}", t.bin)),
            )?;
        }
    }

    // Erst signieren, dann Prüfsummen: die Signatur ändert die Datei.
    let identity = std::env::var("GENOME_SIGN_IDENTITY").unwrap_or_default();
    if system::MACOS {
        for t in &pins.tools {
            sign(&l.tools.join(&t.bin), &identity)?;
        }
        sign(&l.genome(), &identity)?;
    }
    let lock = Lock {
        schema: lock::SCHEMA.into(),
        system: system::name(),
        rustc,
        genome: Entry {
            id: "genome".into(),
            repo: "https://github.com/pjlabsdev/genome4".into(),
            bin: "genome".into(),
            version: genome.version.clone(),
            commit,
            sha256: lock::sha256(&l.genome())?,
        },
        tools: pins
            .tools
            .iter()
            .map(|t| {
                Ok(Entry {
                    id: t.id.clone(),
                    repo: t.repo.clone(),
                    bin: t.bin.clone(),
                    version: t.version.clone(),
                    commit: t.commit.clone(),
                    sha256: lock::sha256(&l.tools.join(system::exe(&t.bin)))?,
                })
            })
            .collect::<Result<_>>()?,
    };
    lock.write(&l.lock)?;
    write_texts(&root, &genome.version, l.bundle.is_some(), gui.is_some())?;
    if let Some(app) = &l.bundle {
        let plist = include_str!("../vorlagen/Info.plist").replace("{VERSION}", &genome.version);
        fs::write(app.join("Contents").join("Info.plist"), plist)?;
        let symbol = options.root.join("crates").join("genome-ui").join("symbol");
        fs::write(
            app.join("Contents").join("Resources").join("Genome.icns"),
            icns(&[
                (b"ic08", fs::read(symbol.join("genome-256.png"))?),
                (b"ic10", fs::read(symbol.join("genome-1024.png"))?),
            ]),
        )?;
        // Zuletzt die Hülle: ihre Signatur schließt Programme, Liste und Info.plist ein.
        sign(app, &identity)?;
        notarize(app, &work)?;
    }

    // Vor dem Packen: Ein Paket, dessen Werkzeuge `genome run` nicht versteht, soll es nicht geben.
    calls::check(&l, &work.join("probelauf"))?;

    let archive = out.join(format!(
        "genome-{}-{}.{}",
        genome.version,
        system::name(),
        archive::extension()
    ));
    archive::pack(&root, &archive)?;
    fs::remove_dir_all(&work).ok();
    Ok(archive)
}

/// Symboldatei für macOS: Kopf und je Größe Kennung, Länge (mit Kopf) und das PNG selbst.
/// `ic08` steht für 256, `ic10` für 1024 Punkte Kantenlänge.
fn icns(images: &[(&[u8; 4], Vec<u8>)]) -> Vec<u8> {
    let mut body = Vec::new();
    for (kind, png) in images {
        body.extend_from_slice(*kind);
        body.extend_from_slice(&(png.len() as u32 + 8).to_be_bytes());
        body.extend_from_slice(png);
    }
    let mut out = b"icns".to_vec();
    out.extend_from_slice(&(body.len() as u32 + 8).to_be_bytes());
    out.extend(body);
    out
}

/// Ohne Kennung ad hoc: Apple-Prozessoren starten nichts Unsigniertes. Mit einer Developer ID
/// zusätzlich gehärtete Laufzeit und Zeitstempel, beides verlangt die Notarisierung.
fn sign(path: &Path, identity: &str) -> Result<()> {
    let mut cmd = Command::new("codesign");
    cmd.arg("--force");
    if identity.is_empty() {
        cmd.args(["--sign", "-"]);
    } else {
        cmd.args(["--sign", identity, "--options", "runtime", "--timestamp"]);
    }
    system::run(cmd.arg(path))
}

/// Bei Apple anmelden, wenn Zugangsdaten gesetzt sind: `GENOME_NOTARY_KEY` (Pfad der
/// .p8-Datei), `GENOME_NOTARY_KEY_ID`, `GENOME_NOTARY_ISSUER`. Lehnt Apple ab, gibt es keine
/// Marke zum Anheften und `stapler` bricht den Bau ab.
fn notarize(app: &Path, work: &Path) -> Result<()> {
    let value = |name: &str| std::env::var(name).ok().filter(|v| !v.is_empty());
    let (Some(key), Some(id), Some(issuer)) = (
        value("GENOME_NOTARY_KEY"),
        value("GENOME_NOTARY_KEY_ID"),
        value("GENOME_NOTARY_ISSUER"),
    ) else {
        eprintln!("Ohne Notarisierung: keine Zugangsdaten gesetzt");
        return Ok(());
    };
    let zip = work.join("notar.zip");
    system::run(
        Command::new("ditto")
            .args(["-c", "-k", "--keepParent"])
            .args([app, &zip]),
    )?;
    system::run(
        Command::new("xcrun")
            .args(["notarytool", "submit", "--wait"])
            .args(["--key", &key, "--key-id", &id, "--issuer", &issuer])
            .arg(&zip),
    )?;
    system::run(Command::new("xcrun").args(["stapler", "staple"]).arg(app))
}

fn write_texts(root: &Path, version: &str, app: bool, gui: bool) -> Result<()> {
    for (name, text) in [
        ("README.txt", readme("en", version, app, gui)),
        ("LIESMICH.txt", readme("de", version, app, gui)),
    ] {
        let text = if system::WINDOWS {
            text.replace('\n', "\r\n")
        } else {
            text
        };
        fs::write(root.join(name), text)?;
    }
    Ok(())
}

/// Vorlage mit Abschnitten `[[schluessel]]`: `alle` gilt immer, sonst nur der passende.
pub fn readme(lang: &str, version: &str, app: bool, gui: bool) -> String {
    let template = match lang {
        "de" => include_str!("../vorlagen/LIESMICH.txt"),
        _ => include_str!("../vorlagen/README.txt"),
    };
    let start = match (std::env::consts::OS, gui) {
        ("macos", _) if app => "macos-app",
        ("macos", _) => "macos",
        ("windows", true) => "windows-app",
        ("windows", false) => "windows",
        (_, true) => "linux-app",
        (_, false) => "linux",
    };
    let mut keep = true;
    let mut out = String::new();
    for line in template.lines() {
        if let Some(key) = line.strip_prefix("[[").and_then(|l| l.strip_suffix("]]")) {
            keep = key == "alle" || key == start;
        } else if keep {
            out.push_str(line);
            out.push('\n');
        }
    }
    out.replace("{VERSION}", version)
}

#[cfg(test)]
mod tests {
    #[test]
    fn icns_laengen_zaehlen_den_kopf_mit() {
        let f = super::icns(&[(b"ic08", vec![1; 5]), (b"ic10", vec![2; 7])]);
        assert_eq!(f.len(), 8 + 13 + 15);
        assert_eq!(f[4..8], 36u32.to_be_bytes());
        assert_eq!(f[8..16], *b"ic08\0\0\0\x0d");
    }
}
