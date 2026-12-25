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
    gc_sys::data_dir().unwrap_or_else(|| PathBuf::from("Genome4"))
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

    /// Dateien, ohne die der Teil nicht vollständig ist. Was ein Werkzeug sonst in den Ordner
    /// legt (hla-wgs einen Zwischenspeicher), gehört nicht dazu.
    pub fn files(self, d: &DataDir) -> Vec<PathBuf> {
        match self {
            Part::Ref => vec![d.fasta(), d.fasta_index()],
            Part::Index => vec![d.align_index()],
            Part::Hla => vec![d.hla().join("hladb.json.gz"), d.hla().join("panel.fa")],
            Part::Kir => vec![d.kir().join("kirdb.json.gz")],
            Part::Anno => [
                "gencode.v49.transkripte.gtf.gz",
                "clinvar.awt",
                "gnomad.agp",
                "gnomad.agp.selten",
            ]
            .map(|f| d.anno().join(f))
            .to_vec(),
            // F2 und F5 kamen später dazu: Ein älterer Ordner gilt damit als unvollständig, statt dass
            // loci-wgs erst mitten im Lauf abbricht (LO-E034).
            Part::Loci => {
                let mut files = finished_files(&d.loci());
                let needed = ["loci-data.tsv", "pgx/F2.json", "pgx/F5.json"];
                files.extend(needed.map(|f| d.loci().join(f)));
                files.sort();
                files.dedup();
                files
            }
        }
    }

    /// Grobe Prüfung, ob der Teil da ist. Prüfsummen prüft `genome data verify`.
    pub fn present(self, d: &DataDir) -> bool {
        let files = self.files(d);
        !files.is_empty()
            && files
                .iter()
                .all(|p| p.metadata().is_ok_and(|m| m.is_file() && m.len() > 0))
    }

    /// Befehl, der den Teil holt.
    pub fn command(self) -> String {
        format!("genome data get {}", self.id())
    }
}

/// Fertige Dateien im Ordner (keine `.part` eines abgebrochenen Ladens), nach Namen.
fn finished_files(dir: &Path) -> Vec<PathBuf> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        // `Path::metadata` folgt Verweisen, `DirEntry::metadata` nicht: Verlinkte Daten galten als
        // fehlend, obwohl `genome data verify` sie als bereit meldete.
        .filter(|p| p.metadata().is_ok_and(|m| m.is_file() && m.len() > 0))
        .filter(|p| p.extension().is_none_or(|x| x != "part"))
        .collect();
    files.sort();
    files
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;

    #[test]
    fn linked_data_is_present() {
        let root = std::env::temp_dir().join(format!("genome_links_{}", std::process::id()));
        let (real, data) = (root.join("echt"), root.join("daten/loci"));
        std::fs::create_dir_all(&real).unwrap();
        std::fs::create_dir_all(&data).unwrap();
        std::fs::write(real.join("loci-data.tsv"), "x").unwrap();
        let d = DataDir {
            root: root.join("daten"),
        };
        assert!(!Part::Loci.present(&d));
        std::os::unix::fs::symlink(real.join("loci-data.tsv"), data.join("loci-data.tsv")).unwrap();
        // ein Ordner von vor F2 und F5 ist unvollständig
        assert!(!Part::Loci.present(&d));
        std::fs::create_dir_all(data.join("pgx")).unwrap();
        for f in ["pgx/F2.json", "pgx/F5.json"] {
            std::fs::write(data.join(f), "x").unwrap();
        }
        assert!(Part::Loci.present(&d));
        // ein Verweis ins Leere zählt nicht als vorhanden
        std::fs::remove_file(real.join("loci-data.tsv")).unwrap();
        assert!(!Part::Loci.present(&d));
        std::fs::remove_dir_all(&root).unwrap();
    }
}
