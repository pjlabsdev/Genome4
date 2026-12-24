//! Die Schritte des Ablaufs: was sie brauchen, mit welchem Befehl sie laufen, was sie liefern.
//! Ein neues Werkzeug ist ein neuer Eintrag in [`ALL`].

use std::ffi::OsString;
use std::path::{Path, PathBuf};

use crate::layout::{DataDir, Part};
use crate::model::Text;

/// Beschreibung eines Schritts.
pub struct Spec {
    pub id: &'static str,
    /// (englisch, deutsch)
    pub name: (&'static str, &'static str),
    /// Programm des Schritts; `genome` ist dieses Programm selbst
    pub bin: &'static str,
    /// Schritte, deren Ergebnis dieser liest. Die ausgerichtete BAM zählt nicht dazu, sie
    /// brauchen alle; das regelt [`Spec::reads_alignment`].
    pub needs: &'static [&'static str],
    pub reads_alignment: bool,
    /// Teile des Datenordners
    pub data: &'static [Part],
    /// Läuft nur mit GRCh38
    pub grch38_only: bool,
}

/// Reihenfolge der Ausführung. Die kurzen Zielwerkzeuge kommen vor den langen, damit früh
/// Ergebnisse da sind.
pub const ALL: &[Spec] = &[
    Spec {
        id: "fq2bam",
        name: ("Alignment", "Ausrichten"),
        bin: "genome",
        needs: &[],
        reads_alignment: false,
        data: &[Part::Index],
        grch38_only: true,
    },
    Spec {
        id: "index",
        name: ("Index of the BAM file", "Index der BAM-Datei"),
        bin: "genome",
        needs: &[],
        reads_alignment: false,
        data: &[],
        grch38_only: false,
    },
    Spec {
        id: "apoe",
        name: ("APOE", "APOE"),
        bin: "apoe-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[],
        grch38_only: false,
    },
    Spec {
        id: "lpa",
        name: ("Lipoprotein(a)", "Lipoprotein(a)"),
        bin: "lpa-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[],
        grch38_only: false,
    },
    Spec {
        id: "hla",
        name: ("HLA typing", "HLA-Typisierung"),
        bin: "hla-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[Part::Hla],
        grch38_only: false,
    },
    Spec {
        id: "kir",
        name: ("KIR typing", "KIR-Typisierung"),
        bin: "kir-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[Part::Kir],
        grch38_only: false,
    },
    Spec {
        id: "brca12",
        name: ("BRCA1 and BRCA2", "BRCA1 und BRCA2"),
        bin: "brca12-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[],
        grch38_only: false,
    },
    Spec {
        id: "loci",
        name: (
            "Haplogroups, repeats, pharmacogenes",
            "Haplogruppen, Repeats, Pharmakogene",
        ),
        bin: "loci-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[Part::Ref, Part::Loci],
        grch38_only: true,
    },
    Spec {
        id: "qc",
        name: ("Sample quality", "Probenqualität"),
        bin: "qc-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[],
        grch38_only: false,
    },
    Spec {
        id: "call",
        name: ("Small variants", "Kleine Varianten"),
        bin: "call-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[Part::Ref],
        grch38_only: true,
    },
    Spec {
        id: "anno",
        name: ("Annotation", "Annotation"),
        bin: "anno-wgs",
        needs: &["call"],
        reads_alignment: false,
        data: &[Part::Ref, Part::Anno],
        grch38_only: true,
    },
    Spec {
        id: "cnv",
        name: ("Copy numbers", "Kopienzahlen"),
        bin: "call-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[Part::Ref],
        grch38_only: true,
    },
    Spec {
        id: "sv",
        name: ("Structural variants", "Strukturvarianten"),
        bin: "call-wgs",
        needs: &[],
        reads_alignment: true,
        data: &[Part::Ref],
        grch38_only: true,
    },
];

pub fn spec(id: &str) -> Option<&'static Spec> {
    ALL.iter().find(|s| s.id == id)
}

impl Spec {
    pub fn text(&self) -> Text {
        Text::new(self.name.0, self.name.1)
    }
}

/// Was die Befehle über den Lauf wissen müssen.
pub struct Context<'a> {
    pub dir: &'a Path,
    pub sample: &'a str,
    pub threads: usize,
    pub data: &'a DataDir,
    pub reference: &'a Path,
    pub fastq: Option<(&'a Path, Option<&'a Path>)>,
    /// Ausgerichtete BAM oder CRAM: die mitgebrachte oder die von `fq2bam`
    pub alignment: &'a Path,
    pub cram: bool,
    pub temp: Option<&'a Path>,
}

impl Context<'_> {
    pub fn folder(&self, id: &str) -> PathBuf {
        self.dir.join(id)
    }

    /// `ORDNER/<id>/<Probe>`; die Werkzeuge hängen ihre Endungen an.
    pub fn prefix(&self, id: &str) -> PathBuf {
        self.folder(id).join(self.sample)
    }
}

/// `pfad` + `endung`, ohne eine vorhandene Endung zu ersetzen.
pub fn with(path: &Path, ending: &str) -> PathBuf {
    let mut p = path.as_os_str().to_owned();
    p.push(ending);
    PathBuf::from(p)
}

/// Argumente des Programms für einen Schritt.
pub fn arguments(id: &str, c: &Context<'_>) -> Vec<OsString> {
    let prefix = c.prefix(id);
    let threads = c.threads.to_string();
    let mut a: Vec<OsString> = Vec::new();
    let mut push = |x: &dyn AsRef<std::ffi::OsStr>| a.push(x.as_ref().to_owned());
    match id {
        "fq2bam" => {
            let (r1, r2) = c.fastq.expect("fq2bam läuft nur mit FASTQ");
            push(&"fq2bam");
            push(&c.data.align_index());
            push(&"--fastq");
            push(&r1);
            if let Some(r2) = r2 {
                push(&"--fastq2");
                push(&r2);
            }
            push(&"--aus");
            push(&with(&prefix, ".bam"));
            push(&"--lesegruppe");
            push(&format!(
                "@RG\\tID:{0}\\tSM:{0}\\tLB:{0}\\tPL:ILLUMINA",
                c.sample
            ));
            push(&"--kerne");
            push(&threads);
            push(&"--log");
            push(&with(&prefix, ".log.jsonl"));
            if let Some(t) = c.temp {
                push(&"--temp");
                push(&t);
            }
        }
        "index" => {
            push(&"bam-index");
            push(&c.alignment);
            push(&"--kerne");
            push(&threads);
            push(&"--log");
            push(&with(&prefix, ".log.jsonl"));
        }
        "hla" | "kir" => {
            push(&if id == "hla" {
                c.data.hla()
            } else {
                c.data.kir()
            });
            push(&c.alignment);
            push(&prefix);
            push(&threads);
        }
        "lpa" | "apoe" => {
            push(&c.alignment);
            push(&prefix);
            push(&threads);
        }
        "brca12" => {
            push(&c.alignment);
            push(&prefix);
            push(&"--threads");
            push(&threads);
        }
        "loci" => {
            push(&"all");
            push(&c.alignment);
            push(&prefix);
            push(&"--ref");
            push(&c.reference);
            push(&"--data");
            push(&c.data.loci());
            push(&"--threads");
            push(&threads);
        }
        "qc" => {
            // Nach fq2bam sind alle Zahlen schon gezählt, die BAM wird nicht noch einmal gelesen.
            let counted = with(&c.prefix("fq2bam"), ".bamqc.json");
            if c.fastq.is_some() && counted.is_file() {
                push(&"report");
                push(&"--from");
                push(&counted);
            } else {
                push(&"qc");
                push(&if c.cram { "--cram" } else { "--bam" });
                push(&c.alignment);
                if c.cram {
                    push(&"--ref");
                    push(&c.reference);
                }
                push(&"--threads");
                push(&threads);
            }
            push(&"--out");
            push(&prefix);
        }
        "call" | "cnv" | "sv" => {
            push(&id);
            push(&"--bam");
            push(&c.alignment);
            push(&"--ref");
            push(&c.reference);
            push(&"--out");
            push(&with(&prefix, ".vcf.gz"));
            push(&"--threads");
            push(&threads);
            if id != "call" {
                push(&"--sample");
                push(&c.sample);
            }
        }
        "anno" => {
            push(&"annotate");
            push(&"--paket");
            push(&c.data.anno());
            push(&"--fasta");
            push(&c.reference);
            push(&"-i");
            push(&with(&c.prefix("call"), ".vcf.gz"));
            push(&"-o");
            push(&with(&prefix, ".vcf.gz"));
            push(&"--log");
            push(&prefix);
            push(&"--threads");
            push(&threads);
            push(&"--report");
            push(&"--sample");
            push(&c.sample);
        }
        other => unreachable!("unbekannter Schritt {other}"),
    }
    a
}

/// Dateien, die ein fertiger Schritt hinterlässt: (Schlüssel in `files`, Endung nach dem Präfix).
pub const FILES: &[(&str, &str)] = &[
    ("bam", ".bam"),
    ("vcf", ".vcf.gz"),
    ("result", ".json"),
    ("bamqc", ".bamqc.json"),
    ("report", ".report.json"),
    ("html", ".html"),
    ("log", ".log.jsonl"),
];

/// Ohne diese Datei gilt ein Schritt nicht als fertig, auch wenn das Programm 0 meldet.
pub fn required(id: &str) -> Option<&'static str> {
    match id {
        "fq2bam" => Some(".bam"),
        "index" => None,
        "call" | "anno" | "cnv" | "sv" => Some(".vcf.gz"),
        // Nach fq2bam ist dessen `.bamqc.json` das Ergebnis; qc-wgs schreibt nur den Bericht dazu.
        "qc" => Some(".report.json"),
        _ => Some(".json"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn needs_name_steps_that_come_earlier() {
        for (i, s) in ALL.iter().enumerate() {
            for n in s.needs {
                let at = ALL.iter().position(|x| x.id == *n);
                assert!(at.is_some_and(|at| at < i), "{} braucht {n}", s.id);
            }
        }
    }

    #[test]
    fn every_pinned_tool_is_a_step_with_the_same_program() {
        for p in crate::tools::pins() {
            let s = spec(&p.id).unwrap_or_else(|| panic!("{} ist kein Schritt", p.id));
            assert_eq!(s.bin, p.bin);
        }
    }
}
