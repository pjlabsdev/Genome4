//! Wo Referenz, Index und Datenbanken liegen. `genome data` füllt diesen Ordner, `genome run`
//! liest nur daraus. Alle Pfade stehen hier, damit beide dieselben nehmen.

use std::path::{Path, PathBuf};

/// Umgebungsvariable für den Datenordner.
pub const ENV_DATA: &str = "GENOME_DATA";

#[derive(Clone, Debug)]
pub struct DataDir {
    pub root: PathBuf,
}

impl DataDir {
    /// `--data-dir`, sonst `GENOME_DATA`, sonst der Datenordner des Systems.
    pub fn resolve(given: Option<PathBuf>) -> DataDir {
        let root = given
            .or_else(|| {
                std::env::var_os(ENV_DATA)
                    .filter(|v| !v.is_empty())
                    .map(PathBuf::from)
            })
            .unwrap_or_else(system_default);
        DataDir { root }
    }

    pub fn fasta(&self) -> PathBuf {
        self.root.join("ref").join("GRCh38.fa")
    }

    pub fn fasta_index(&self) -> PathBuf {
        self.root.join("ref").join("GRCh38.fa.fai")
    }

    pub fn align_index(&self) -> PathBuf {
        self.root.join("ref").join("GRCh38.gcfm")
    }

    pub fn hla(&self) -> PathBuf {
        self.root.join("hla")
    }

    pub fn kir(&self) -> PathBuf {
        self.root.join("kir")
    }

    pub fn anno(&self) -> PathBuf {
        self.root.join("anno")
    }

    pub fn loci(&self) -> PathBuf {
        self.root.join("loci")
    }
}

fn system_default() -> PathBuf {
    let var = |name: &str| {
        std::env::var_os(name)
            .filter(|v| !v.is_empty())
            .map(PathBuf::from)
    };
    if cfg!(windows) {
        var("LOCALAPPDATA")
            .unwrap_or_else(|| PathBuf::from("."))
            .join("Genome4")
    } else if cfg!(target_os = "macos") {
        var("HOME")
            .unwrap_or_else(|| PathBuf::from("."))
            .join("Library")
            .join("Application Support")
            .join("Genome4")
    } else {
        var("XDG_DATA_HOME")
            .or_else(|| var("HOME").map(|h| h.join(".local").join("share")))
            .unwrap_or_else(|| PathBuf::from("."))
            .join("genome4")
    }
}

/// Teile des Datenordners, wie `genome data get` sie nennt.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Part {
    Ref,
    Index,
    Hla,
    Kir,
    Anno,
    Loci,
}

impl Part {
    pub const ALL: [Part; 6] = [
        Part::Ref,
        Part::Index,
        Part::Hla,
        Part::Kir,
        Part::Anno,
        Part::Loci,
    ];

    pub fn id(self) -> &'static str {
        match self {
            Part::Ref => "ref",
            Part::Index => "index",
            Part::Hla => "hla",
            Part::Kir => "kir",
            Part::Anno => "anno",
            Part::Loci => "loci",
        }
    }

    /// (englisch, deutsch)
    pub fn name(self) -> (&'static str, &'static str) {
        match self {
            Part::Ref => ("reference genome GRCh38", "Referenzgenom GRCh38"),
            Part::Index => (
                "alignment index of GRCh38",
                "Index von GRCh38 zum Ausrichten",
            ),
            Part::Hla => (
                "HLA database (IPD-IMGT/HLA)",
                "HLA-Datenbank (IPD-IMGT/HLA)",
            ),
            Part::Kir => ("KIR database (IPD-KIR)", "KIR-Datenbank (IPD-KIR)"),
            Part::Anno => (
                "annotation package (GENCODE, gnomAD, ClinVar)",
                "Annotationspaket (GENCODE, gnomAD, ClinVar)",
            ),
            Part::Loci => (
                "definitions for haplogroups, repeats and pharmacogenes",
                "Definitionen für Haplogruppen, Repeats und Pharmakogene",
            ),
        }
    }

    pub fn path(self, d: &DataDir) -> PathBuf {
        match self {
            Part::Ref => d.fasta(),
            Part::Index => d.align_index(),
            Part::Hla => d.hla(),
            Part::Kir => d.kir(),
            Part::Anno => d.anno(),
            Part::Loci => d.loci(),
        }
    }

    /// Grobe Prüfung, ob der Teil da ist. Prüfsummen prüft `genome data verify`.
    pub fn present(self, d: &DataDir) -> bool {
        let file = |p: PathBuf| p.metadata().is_ok_and(|m| m.is_file() && m.len() > 0);
        match self {
            Part::Ref => file(d.fasta()) && file(d.fasta_index()),
            Part::Index => file(d.align_index()),
            Part::Hla => file(d.hla().join("hladb.json.gz")) && file(d.hla().join("panel.fa")),
            Part::Kir => file(d.kir().join("kirdb.json.gz")),
            Part::Anno => file(d.anno().join("gnomad.agp")),
            Part::Loci => has_file(&d.loci()),
        }
    }

    /// Befehl, der den Teil holt.
    pub fn command(self) -> String {
        format!("genome data get {}", self.id())
    }
}

/// Liegt im Ordner mindestens eine fertige Datei (keine `.part` eines abgebrochenen Ladens)?
fn has_file(dir: &Path) -> bool {
    std::fs::read_dir(dir).is_ok_and(|entries| {
        entries.flatten().any(|e| {
            e.path().extension().is_none_or(|x| x != "part")
                && e.metadata().is_ok_and(|m| m.is_file() && m.len() > 0)
        })
    })
}
