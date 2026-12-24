//! `tools.json`: welche Werkzeuge ins Paket kommen, jedes auf einen Commit festgelegt.
//! `genome run` liest dieselbe Datei; unbekannte Felder bleiben deshalb unbeachtet.

use anyhow::{Context, Result, ensure};
use serde::Deserialize;
use std::collections::HashSet;
use std::path::Path;

pub const SCHEMA: &str = "genome.tools.v1";

#[derive(Debug, Clone, Deserialize)]
pub struct Pins {
    pub schema: String,
    pub tools: Vec<Tool>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Tool {
    pub id: String,
    /// Adresse auf GitHub, `https://github.com/besitzer/name`.
    pub repo: String,
    pub bin: String,
    pub version: String,
    pub commit: String,
}

impl Pins {
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("{} nicht lesbar", path.display()))?;
        Self::parse(&text).with_context(|| format!("{}", path.display()))
    }

    pub fn parse(text: &str) -> Result<Self> {
        let pins: Self = serde_json::from_str(text)?;
        ensure!(
            pins.schema == SCHEMA,
            "Schema {} erwartet, gefunden {}",
            SCHEMA,
            pins.schema
        );
        let (mut ids, mut bins) = (HashSet::new(), HashSet::new());
        for t in &pins.tools {
            t.check()
                .with_context(|| format!("Eintrag {:?} ist ungültig", t.id))?;
            ensure!(
                ids.insert(&t.id) && bins.insert(&t.bin),
                "Eintrag {:?} kommt doppelt vor",
                t.id
            );
        }
        Ok(pins)
    }
}

impl Tool {
    /// Namen landen in Pfaden und Adressen, deshalb nur harmlose Zeichen. Der Commit muss ganz
    /// ausgeschrieben sein: ein Zweig oder Tag könnte morgen etwas anderes bedeuten.
    fn check(&self) -> Result<()> {
        let plain = |s: &str| {
            !s.is_empty()
                && !s.starts_with(['-', '.'])
                && s.chars()
                    .all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.'))
        };
        ensure!(plain(&self.id), "id");
        ensure!(plain(&self.bin), "bin");
        ensure!(plain(&self.version), "version");
        ensure!(
            self.repo
                .strip_prefix("https://github.com/")
                .and_then(|r| r.split_once('/'))
                .is_some_and(|(owner, name)| plain(owner) && plain(name)),
            "repo muss https://github.com/besitzer/name sein"
        );
        ensure!(
            self.commit.len() == 40 && self.commit.bytes().all(|b| b.is_ascii_hexdigit()),
            "commit muss die vollen 40 Hexziffern haben"
        );
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entry(id: &str, commit: &str) -> String {
        format!(
            r#"{{"id":"{id}","repo":"https://github.com/pjlabsdev/{id}-wgs","bin":"{id}-wgs","version":"1.0.0","commit":"{commit}","neu":1}}"#
        )
    }
    fn file(entries: &[String]) -> String {
        format!(r#"{{"schema":"{SCHEMA}","tools":[{}]}}"#, entries.join(","))
    }

    #[test]
    fn die_datei_im_repo_ist_gueltig() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tools.json");
        assert!(!Pins::read(&path).unwrap().tools.is_empty());
    }

    #[test]
    fn nur_volle_commits_und_keine_doppelten() {
        let c = "a".repeat(40);
        assert!(Pins::parse(&file(&[entry("hla", &c)])).is_ok());
        assert!(Pins::parse(&file(&[entry("hla", "main")])).is_err());
        assert!(Pins::parse(&file(&[entry("../x", &c)])).is_err());
        assert!(Pins::parse(&file(&[entry("hla", &c), entry("hla", &c)])).is_err());
    }
}
