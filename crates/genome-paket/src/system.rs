//! Zielsystem des Pakets und Aufruf fremder Bauprogramme (cargo, git, codesign).
//! Gebaut wird immer auf dem Zielsystem selbst, nie über Kreuz.

use anyhow::{Context, Result, bail};
use std::path::Path;
use std::process::Command;

pub const MACOS: bool = cfg!(target_os = "macos");
pub const WINDOWS: bool = cfg!(windows);

/// Name im Dateinamen des Pakets, z. B. `macos-arm64`.
pub fn name() -> String {
    let arch = match std::env::consts::ARCH {
        "aarch64" => "arm64",
        a => a,
    };
    format!("{}-{arch}", std::env::consts::OS)
}

pub fn exe(name: &str) -> String {
    format!("{name}{}", std::env::consts::EXE_SUFFIX)
}

/// Zieltripel und Version des Compilers.
pub fn rustc() -> Result<(String, String)> {
    let text = output(Command::new("rustc").arg("-vV"))?;
    let field = |key: &str| {
        text.lines()
            .find_map(|l| l.strip_prefix(key))
            .map(|v| v.trim().to_string())
            .with_context(|| format!("rustc -vV ohne {key}"))
    };
    Ok((field("host:")?, field("release:")?))
}

pub fn run(cmd: &mut Command) -> Result<()> {
    eprintln!("+ {cmd:?}");
    let status = cmd
        .status()
        .with_context(|| format!("{cmd:?} nicht startbar"))?;
    if !status.success() {
        bail!("{cmd:?}: {status}");
    }
    Ok(())
}

/// Standardausgabe eines erfolgreichen Aufrufs.
pub fn output(cmd: &mut Command) -> Result<String> {
    let out = cmd
        .output()
        .with_context(|| format!("{cmd:?} nicht startbar"))?;
    if !out.status.success() {
        bail!(
            "{cmd:?}: {}\n{}{}",
            out.status,
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
    }
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}

/// `cargo build --release --locked` für ein Programm im Ordner `source`.
///
/// Windows bekommt die C-Laufzeit fest eingebaut, sonst fehlt auf frischen Rechnern
/// `VCRUNTIME140.dll`. Die Angabe je Ziel ergänzt die `.cargo/config.toml` der Werkzeuge,
/// `RUSTFLAGS` würde sie ersetzen.
pub fn cargo_build(
    source: &Path,
    target: &Path,
    args: &[&str],
    commit: (&str, &str),
) -> Result<()> {
    let mut cmd = Command::new("cargo");
    cmd.current_dir(source)
        .args(["build", "--release", "--locked"])
        .args(args)
        .env("CARGO_TARGET_DIR", target)
        .env(commit.0, commit.1);
    if WINDOWS {
        let triple = rustc()?.0.to_uppercase().replace('-', "_");
        cmd.env(
            format!("CARGO_TARGET_{triple}_RUSTFLAGS"),
            "-C target-feature=+crt-static",
        );
    }
    run(&mut cmd)
}
