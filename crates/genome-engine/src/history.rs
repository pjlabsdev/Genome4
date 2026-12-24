//! Frühere Ergebnisse einer Probe aus `history/`, wie `genome run` sie vor einem neuen Rechnen
//! aufhebt, und was sich an Programm und Daten seither geändert hat.

use crate::library::Sample;
use crate::report::Part;
use crate::run::{self, Run};
use std::path::{Path, PathBuf};

pub const FOLDER: &str = "history";

/// Frühere Stände, der jüngste zuerst. Jeder enthält nur Schritte, die seither neu gerechnet
/// wurden; alle anderen gelten noch heute.
pub fn load(dir: &Path, name: &str) -> Vec<Sample> {
    let mut folders: Vec<PathBuf> = std::fs::read_dir(dir.join(FOLDER))
        .into_iter()
        .flatten()
        .filter_map(|e| Some(e.ok()?.path()))
        .collect();
    folders.sort();
    let mut all: Vec<Sample> = Vec::new();
    for dir in folders.into_iter().rev() {
        let Ok(Some(mut run)) = Run::load(&dir) else {
            continue;
        };
        for step in &mut run.steps {
            // Mit ganzem Pfad gelten die Dateien auch in einem älteren Stand weiter.
            for f in [&mut step.files.report, &mut step.files.vcf] {
                *f = f
                    .take()
                    .and_then(|f| run::resolve(&dir, &f))
                    .filter(|f| f.is_file());
            }
        }
        // Was der Lauf danach nicht ersetzt hat, galt auch damals schon, wenn es da schon fertig war.
        let end = run.finished.clone().or_else(|| run.started.clone());
        if let Some(next) = all.last().and_then(|s| s.run.as_ref()) {
            let missing = next
                .steps
                .iter()
                .filter(|s| run.step(&s.id).is_none() && s.finished <= end);
            let missing: Vec<_> = missing.cloned().collect();
            run.steps.extend(missing);
        }
        all.push(Sample {
            dir,
            name: name.to_string(),
            file: None,
            run: Some(run),
            alive: false,
            problem: None,
        });
    }
    all
}

/// Was sich zwischen zwei Berichten eines Werkzeugs außer dem Ergebnis geändert hat.
#[derive(Clone, Debug, PartialEq)]
pub enum Cause {
    /// Programm mit alter und neuer Fassung.
    Program(String, String, String),
    /// Gleiche Fassung, anderer Bau: alter und neuer Commit.
    Build(String, String, String),
    /// Datenbank mit alter und neuer Fassung.
    Data(String, String, String),
}

/// Leer heißt: gleiches Programm, gleiche Daten; dann war die Eingabe oder eine Einstellung anders.
pub fn causes(old: &Part, new: &Part) -> Vec<Cause> {
    let mut all = Vec::new();
    let pair = |a: &String, b: &String| (a.clone(), b.clone());
    let known = |c: &String| !c.is_empty() && c != "unknown";
    if old.version != new.version {
        let (a, b) = pair(&old.version, &new.version);
        all.push(Cause::Program(new.tool.clone(), a, b));
    } else if old.commit != new.commit && known(&old.commit) && known(&new.commit) {
        let (a, b) = pair(&old.commit, &new.commit);
        all.push(Cause::Build(new.tool.clone(), a, b));
    }
    for (name, version) in &new.data {
        if let Some((_, before)) = old.data.iter().find(|(n, _)| n == name)
            && before != version
        {
            let (a, b) = pair(before, version);
            all.push(Cause::Data(name.clone(), a, b));
        }
    }
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write(dir: &Path, name: &str, text: &str) {
        let p = dir.join(name);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(p, text).unwrap();
    }

    fn state(dir: &Path, folder: &str, end: &str, steps: &[(&str, &str)]) {
        let steps: Vec<String> = steps
            .iter()
            .map(|(id, end)| {
                write(dir, &format!("{FOLDER}/{folder}/{id}/x.report.json"), "{}");
                format!(
                    r#"{{"id":"{id}","state":"done","finished":"{end}","files":{{"report":"{id}/x.report.json"}}}}"#
                )
            })
            .collect();
        let run = format!(
            r#"{{"schema":"genome.run.v1","sample":"x","finished":"{end}","steps":[{}]}}"#,
            steps.join(",")
        );
        write(dir, &format!("{FOLDER}/{folder}/run.json"), &run);
    }

    #[test]
    fn an_older_state_includes_what_was_replaced_later() {
        let dir = std::env::temp_dir().join(format!("stand-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        assert!(load(&dir, "x").is_empty());
        state(&dir, "2026-02", "2026-01", &[("hla", "2026-01")]);
        // `kir` lief schon beim ersten Mal, `lpa` kam erst später dazu.
        let later = [("hla", "2026-02"), ("kir", "2026-01"), ("lpa", "2026-02")];
        state(&dir, "2026-03", "2026-02", &later);
        let all = load(&dir, "x");
        let ids = |s: &Sample| -> Vec<(String, bool)> {
            let run = s.run.as_ref().unwrap();
            let own = |f: &PathBuf| f.starts_with(&s.dir);
            run.steps
                .iter()
                .map(|x| (x.id.clone(), x.files.report.as_ref().is_some_and(own)))
                .collect()
        };
        let own = |id: &str, here| (id.to_string(), here);
        assert_eq!(
            ids(&all[0]),
            [own("hla", true), own("kir", true), own("lpa", true)]
        );
        assert_eq!(ids(&all[1]), [own("hla", true), own("kir", false)]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn causes_name_program_and_data() {
        let part = |version: &str, commit: &str, clinvar: &str| {
            let text = serde_json::json!({
                "schema": "genome.report.v1",
                "head": {"tool": "anno-wgs", "version": version, "commit": commit, "data": [
                    {"name": "GENCODE", "version": "49"},
                    {"name": "clinvar.awt", "release": clinvar}]}
            });
            Part::parse(Path::new("x"), &text.to_string()).unwrap()
        };
        let a = part("1.0", "abc", "ClinVar 2025-05-04");
        assert_eq!(causes(&a, &a), []);
        let s = str::to_string;
        assert_eq!(
            causes(&a, &part("1.0", "def", "ClinVar 2026-12-01")),
            [
                Cause::Build(s("anno-wgs"), s("abc"), s("def")),
                Cause::Data(
                    s("clinvar.awt"),
                    s("ClinVar 2025-05-04"),
                    s("ClinVar 2026-12-01")
                ),
            ]
        );
        assert_eq!(
            causes(&a, &part("1.1", "unknown", "ClinVar 2025-05-04")),
            [Cause::Program(s("anno-wgs"), s("1.0"), s("1.1"))]
        );
    }
}
