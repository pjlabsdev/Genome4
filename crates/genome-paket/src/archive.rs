//! Ein- und Auspacken: `.tar.gz` für macOS und Linux, `.zip` für Windows.
//! Beide Wege behalten die Ausführungsrechte, das Verpacken durch GitHub täte das nicht.

use anyhow::{Context, Result, bail};
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

pub fn extension() -> &'static str {
    if cfg!(windows) { "zip" } else { "tar.gz" }
}

fn files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    for entry in fs::read_dir(dir)? {
        let path = entry?.path();
        if path.is_dir() {
            files(&path, out)?;
        } else {
            out.push(path);
        }
    }
    Ok(())
}

/// Packt den Ordner `dir` samt seinem Namen. Feste Reihenfolge, Zeit und Besitzer: gleicher
/// Inhalt ergibt dasselbe Archiv.
pub fn pack(dir: &Path, target: &Path) -> Result<()> {
    let base = dir.parent().context("Ordner ohne Elternordner")?;
    let mut list = Vec::new();
    files(dir, &mut list)?;
    list.sort();
    let out = BufWriter::new(File::create(target)?);
    if target.extension().is_some_and(|e| e == "zip") {
        let mut zip = zip::ZipWriter::new(out);
        for path in &list {
            let options = zip::write::SimpleFileOptions::default()
                .compression_method(zip::CompressionMethod::Deflated)
                .unix_permissions(mode(path)?);
            zip.start_file(name(base, path)?, options)?;
            zip.write_all(&fs::read(path)?)?;
        }
        zip.finish()?.flush()?;
    } else {
        let gz = flate2::write::GzEncoder::new(out, flate2::Compression::new(6));
        let mut tar = tar::Builder::new(gz);
        for path in &list {
            let data = fs::read(path)?;
            let mut header = tar::Header::new_gnu();
            header.set_size(data.len() as u64);
            header.set_mode(mode(path)?);
            header.set_mtime(0);
            tar.append_data(&mut header, name(base, path)?, data.as_slice())?;
        }
        tar.into_inner()?.finish()?.flush()?;
    }
    Ok(())
}

pub fn unpack(archive: &Path, dir: &Path) -> Result<()> {
    let file = BufReader::new(File::open(archive)?);
    let name = archive.to_string_lossy();
    if name.ends_with(".zip") {
        zip::ZipArchive::new(file)?.extract(dir)?;
    } else if name.ends_with(".tar.gz") {
        tar::Archive::new(flate2::read::GzDecoder::new(file)).unpack(dir)?;
    } else {
        bail!("{name}: erwartet .zip oder .tar.gz");
    }
    Ok(())
}

/// Pfad im Archiv, immer mit `/`.
fn name(base: &Path, path: &Path) -> Result<String> {
    let parts: Vec<_> = path
        .strip_prefix(base)?
        .components()
        .map(|c| c.as_os_str().to_string_lossy())
        .collect();
    Ok(parts.join("/"))
}

#[cfg(unix)]
fn mode(path: &Path) -> Result<u32> {
    use std::os::unix::fs::PermissionsExt;
    let x = fs::metadata(path)?.permissions().mode() & 0o111 != 0;
    Ok(if x { 0o755 } else { 0o644 })
}

#[cfg(not(unix))]
fn mode(_: &Path) -> Result<u32> {
    Ok(0o755)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rundreise_behaelt_inhalt_rechte_und_ist_wiederholbar() {
        let tmp = std::env::temp_dir().join(format!("genome-paket-{}", std::process::id()));
        let dir = tmp.join("Genome-4");
        fs::create_dir_all(dir.join("tools")).unwrap();
        fs::write(dir.join("tools").join("x"), b"programm").unwrap();
        fs::write(dir.join("README.txt"), "Grüße").unwrap();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let p = fs::Permissions::from_mode(0o700);
            fs::set_permissions(dir.join("tools").join("x"), p).unwrap();
        }
        for ext in ["zip", "tar.gz"] {
            let (a, b) = (tmp.join(format!("a.{ext}")), tmp.join(format!("b.{ext}")));
            pack(&dir, &a).unwrap();
            pack(&dir, &b).unwrap();
            assert_eq!(fs::read(&a).unwrap(), fs::read(&b).unwrap());
            let out = tmp.join(format!("aus {ext}"));
            unpack(&a, &out).unwrap();
            let x = out.join("Genome-4").join("tools").join("x");
            assert_eq!(fs::read(&x).unwrap(), b"programm");
            assert_eq!(mode(&x).unwrap(), 0o755);
            #[cfg(unix)]
            assert_eq!(
                mode(&out.join("Genome-4").join("README.txt")).unwrap(),
                0o644
            );
        }
        fs::remove_dir_all(&tmp).unwrap();
    }
}
