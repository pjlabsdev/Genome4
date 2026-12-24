//! Eingabedateien erkennen: FASTQ-Paare, BAM, CRAM, dazu eine Referenz.

use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase", tag = "kind")]
pub enum Input {
    Fastq { r1: PathBuf, r2: PathBuf },
    Bam { path: PathBuf },
    Cram { path: PathBuf },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Fastq,
    Bam,
    Cram,
    Fasta,
}

/// Warum aus den gewählten Dateien keine Eingabe wird. Die App hat zu jedem Fall einen Text
/// (`input-…`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Problem {
    Nothing,
    UnknownFile,
    /// Nur eine FASTQ-Datei.
    MateMissing,
    /// Mehr als ein Paar oder gemischte Arten.
    TooMany,
    /// Zwei FASTQ-Dateien, die nach ihrem Namen kein Paar sind.
    NotAPair,
    Missing,
}

impl Problem {
    pub fn key(self) -> &'static str {
        match self {
            Problem::Nothing => "input-nothing",
            Problem::UnknownFile => "input-unknown",
            Problem::MateMissing => "input-mate-missing",
            Problem::TooMany => "input-too-many",
            Problem::NotAPair => "input-not-a-pair",
            Problem::Missing => "input-missing",
        }
    }
}

pub fn kind(path: &Path) -> Option<Kind> {
    let name = path.file_name()?.to_string_lossy().to_ascii_lowercase();
    let ends = |list: &[&str]| list.iter().any(|e| name.ends_with(e));
    if ends(&[".fastq", ".fq", ".fastq.gz", ".fq.gz"]) {
        Some(Kind::Fastq)
    } else if ends(&[".bam"]) {
        Some(Kind::Bam)
    } else if ends(&[".cram"]) {
        Some(Kind::Cram)
    } else if ends(&[".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".fna.gz"]) {
        Some(Kind::Fasta)
    } else {
        None
    }
}

fn stem(path: &Path) -> String {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let lower = name.to_ascii_lowercase();
    for ext in [".fastq.gz", ".fq.gz", ".fastq", ".fq", ".bam", ".cram"] {
        if lower.ends_with(ext) {
            return name[..name.len() - ext.len()].to_string();
        }
    }
    name
}

/// Stellen im Namen, an denen die Nummer des Reads stehen kann, von hinten nach vorn: eine 1 oder 2
/// nach `_`, `.` oder `-`, auch mit `R` davor, und danach Ende oder wieder ein Trenner.
fn mate_marks(stem: &str) -> Vec<(usize, u8)> {
    let b = stem.as_bytes();
    let sep = |c: u8| matches!(c, b'_' | b'.' | b'-');
    (0..b.len())
        .rev()
        .filter(|&i| {
            let before = match i.checked_sub(1).map(|j| b[j]) {
                Some(b'R' | b'r') => i >= 2 && sep(b[i - 2]),
                Some(c) => sep(c),
                None => false,
            };
            matches!(b[i], b'1' | b'2') && before && b.get(i + 1).is_none_or(|&c| sep(c))
        })
        .map(|i| (i, b[i]))
        .collect()
}

/// Ordnet zwei FASTQ-Dateien: gleiche Namen bis auf eine Stelle mit 1 und 2.
fn pair(a: &Path, b: &Path) -> Option<(PathBuf, PathBuf)> {
    let (sa, sb) = (stem(a), stem(b));
    if sa.len() != sb.len() {
        return None;
    }
    let differ: Vec<usize> = (0..sa.len())
        .filter(|&i| sa.as_bytes()[i] != sb.as_bytes()[i])
        .collect();
    let [i] = differ[..] else { return None };
    match (
        mate_marks(&sa).into_iter().find(|m| m.0 == i)?.1,
        mate_marks(&sb).into_iter().find(|m| m.0 == i)?.1,
    ) {
        (b'1', b'2') => Some((a.into(), b.into())),
        (b'2', b'1') => Some((b.into(), a.into())),
        _ => None,
    }
}

/// Sucht zu einer FASTQ-Datei die zweite im selben Ordner.
pub fn find_mate(path: &Path) -> Option<PathBuf> {
    let name = path.file_name()?.to_str()?;
    let s = stem(path);
    mate_marks(&s).into_iter().find_map(|(i, digit)| {
        let other = if digit == b'1' { "2" } else { "1" };
        let p = path.with_file_name(format!("{}{other}{}", &name[..i], &name[i + 1..]));
        p.is_file().then_some(p)
    })
}

/// Macht aus gewählten oder abgelegten Dateien eine Eingabe. Fehlt zu einer FASTQ-Datei die
/// zweite, wird sie im selben Ordner gesucht. Indexdateien (`.bai`, `.crai`) werden übergangen.
pub fn detect(paths: &[PathBuf]) -> Result<Input, Problem> {
    let index = |p: &&PathBuf| {
        !p.extension().is_some_and(|e| {
            ["bai", "csi", "crai"]
                .iter()
                .any(|x| e.eq_ignore_ascii_case(x))
        })
    };
    let files: Vec<&PathBuf> = paths.iter().filter(index).collect();
    if files.is_empty() {
        return Err(Problem::Nothing);
    }
    if files.iter().any(|p| !p.is_file()) {
        return Err(Problem::Missing);
    }
    let kinds: Vec<Option<Kind>> = files.iter().map(|p| kind(p)).collect();
    match (&files[..], &kinds[..]) {
        (_, k) if k.iter().any(|k| matches!(k, None | Some(Kind::Fasta))) => {
            Err(Problem::UnknownFile)
        }
        ([p], [Some(Kind::Bam)]) => Ok(Input::Bam {
            path: p.to_path_buf(),
        }),
        ([p], [Some(Kind::Cram)]) => Ok(Input::Cram {
            path: p.to_path_buf(),
        }),
        ([p], [Some(Kind::Fastq)]) => {
            let mate = find_mate(p).ok_or(Problem::MateMissing)?;
            let (r1, r2) = pair(p, &mate).ok_or(Problem::NotAPair)?;
            Ok(Input::Fastq { r1, r2 })
        }
        ([a, b], [Some(Kind::Fastq), Some(Kind::Fastq)]) => {
            let (r1, r2) = pair(a, b).ok_or(Problem::NotAPair)?;
            Ok(Input::Fastq { r1, r2 })
        }
        _ => Err(Problem::TooMany),
    }
}

impl Input {
    pub fn files(&self) -> Vec<&Path> {
        match self {
            Input::Fastq { r1, r2 } => vec![r1, r2],
            Input::Bam { path } | Input::Cram { path } => vec![path],
        }
    }

    pub fn bytes(&self) -> u64 {
        self.files()
            .iter()
            .filter_map(|p| std::fs::metadata(p).ok())
            .map(|m| m.len())
            .sum()
    }

    /// Kennung, wie sie `genome tools --json` unter `inputs` nennt.
    pub fn id(&self) -> &'static str {
        match self {
            Input::Fastq { .. } => "fastq",
            Input::Bam { .. } => "bam",
            Input::Cram { .. } => "cram",
        }
    }

    /// Vorschlag für den Probennamen aus dem Dateinamen.
    pub fn suggested_name(&self) -> String {
        let s = stem(self.files()[0]);
        let s = match self {
            Input::Fastq { .. } => match mate_marks(&s).first() {
                Some(&(i, _)) => s[..i].trim_end_matches(['R', 'r']).to_string(),
                None => s,
            },
            _ => s,
        };
        let clean: String = s
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.') {
                    c
                } else {
                    '_'
                }
            })
            .collect();
        clean.trim_matches(['_', '.', '-']).to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Dir(PathBuf);
    impl Dir {
        fn new(name: &str, files: &[&str]) -> Dir {
            let d = std::env::temp_dir().join(format!("eingabe-{name}-{}", std::process::id()));
            std::fs::create_dir_all(&d).unwrap();
            for f in files {
                std::fs::write(d.join(f), "x").unwrap();
            }
            Dir(d)
        }
        fn p(&self, f: &str) -> PathBuf {
            self.0.join(f)
        }
    }
    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn finds_the_mate_and_the_order() {
        let d = Dir::new(
            "paar",
            &[
                "HG002_S1_L001_R1_001.fastq.gz",
                "HG002_S1_L001_R2_001.fastq.gz",
                "a.1.fq",
                "a.2.fq",
                "solo_1.fq.gz",
                "x_1.fq",
                "y_2.fq",
            ],
        );
        for first in ["R1", "R2"] {
            let one = d.p(&format!("HG002_S1_L001_{first}_001.fastq.gz"));
            let i = detect(&[one]).unwrap();
            let Input::Fastq { r1, r2 } = &i else {
                panic!()
            };
            assert!(r1.ends_with("HG002_S1_L001_R1_001.fastq.gz"));
            assert!(r2.ends_with("HG002_S1_L001_R2_001.fastq.gz"));
            assert_eq!(i.suggested_name(), "HG002_S1_L001");
        }
        let i = detect(&[d.p("a.2.fq"), d.p("a.1.fq")]).unwrap();
        assert!(i.files()[0].ends_with("a.1.fq"));
        assert_eq!(i.suggested_name(), "a");
        assert_eq!(detect(&[d.p("solo_1.fq.gz")]), Err(Problem::MateMissing));
        assert_eq!(
            detect(&[d.p("x_1.fq"), d.p("y_2.fq")]),
            Err(Problem::NotAPair)
        );
    }

    #[test]
    fn bam_with_index_and_wrong_choices() {
        let d = Dir::new(
            "bam",
            &["P J.bam", "P J.bam.bai", "b.cram", "c.txt", "r.fa"],
        );
        let i = detect(&[d.p("P J.bam"), d.p("P J.bam.bai")]).unwrap();
        assert_eq!((i.id(), i.suggested_name().as_str()), ("bam", "P_J"));
        assert_eq!(detect(&[]), Err(Problem::Nothing));
        assert_eq!(detect(&[d.p("c.txt")]), Err(Problem::UnknownFile));
        assert_eq!(detect(&[d.p("r.fa")]), Err(Problem::UnknownFile));
        assert_eq!(
            detect(&[d.p("P J.bam"), d.p("b.cram")]),
            Err(Problem::TooMany)
        );
        assert_eq!(detect(&[d.p("weg.bam")]), Err(Problem::Missing));
    }
}
