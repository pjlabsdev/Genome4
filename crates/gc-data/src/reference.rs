//! Die Referenz: aus einer FASTA beliebiger Quelle wird immer dieselbe Datei.
//!
//! Geschrieben werden genau die Contigs der Liste, in deren Reihenfolge: im Kopf nur der Name,
//! Basen in Großbuchstaben, 60 je Zeile. Damit hängt der Inhalt weder von der Quelle noch von
//! Kommentaren, Zeilenlänge oder Kleinschreibung ab, und eine einzige SHA-256 prüft alles.

use std::io::Write;
use std::path::Path;

use serde_json::json;

use crate::error::{self, DataError, Result};
use crate::hash::HashWriter;
use crate::progress::Progress;

pub const LINE: usize = 60;

pub struct Spec {
    /// `Name<TAB>Länge` je Zeile
    pub contigs: &'static str,
    pub bytes: u64,
    pub sha256: &'static str,
}

impl Spec {
    fn list(&self) -> Vec<(&'static str, usize)> {
        self.contigs
            .lines()
            .filter_map(|l| {
                let (name, len) = l.split_once('\t')?;
                Some((name, len.trim().parse().ok()?))
            })
            .collect()
    }

    /// Der Index `.fai` folgt allein aus der Contig-Liste.
    pub fn fai(&self) -> String {
        let mut at = 0usize;
        let mut out = String::new();
        for (name, len) in self.list() {
            at += name.len() + 2;
            out.push_str(&format!("{name}\t{len}\t{at}\t{LINE}\t{}\n", LINE + 1));
            at += len + len.div_ceil(LINE);
        }
        out
    }
}

fn wrong(source: &Path, what: String) -> DataError {
    DataError::new(
        "DATEN.REFERENZ_FALSCH",
        what,
        json!({ "datei": source.display().to_string() }),
        "Andere Referenz (z. B. GRCh37, ohne Decoys oder mit maskierten Bereichen) oder beschädigte Datei",
        "GRCh38 no_alt plus hs38d1 (2580 Contigs) angeben oder --from weglassen, dann wird sie geladen",
    )
}

/// Liest `source`, schreibt die Referenz nach `out` und prüft sie. Contigs, die nicht zur Liste
/// gehören (ALT, HLA), werden übergangen.
pub fn normalize(source: &Path, out: &Path, spec: &Spec) -> Result<()> {
    let list = spec.list();
    let mut reader = gc_io::fasta::open(source).map_err(|e| error::io(source, &e))?;
    let file = std::fs::File::create(out).map_err(|e| error::io(out, &e))?;
    let mut w = HashWriter::new(std::io::BufWriter::with_capacity(1 << 20, file));
    let mut progress = Progress::new("ref", "Referenz prüfen und schreiben", spec.bytes);
    let mut record = gc_io::fasta::Record::default();
    let mut line = Vec::with_capacity(LINE + 1);
    let mut next = 0;
    while next < list.len() {
        let (name, len) = list[next];
        if !reader
            .read_record(&mut record)
            .map_err(|e| wrong(source, format!("Referenz nicht lesbar: {e}")))?
        {
            return Err(wrong(
                source,
                format!("Contig {name} fehlt oder steht an anderer Stelle"),
            ));
        }
        if record.name != name {
            continue;
        }
        if record.seq.len() != len {
            return Err(wrong(
                source,
                format!("Contig {name} hat {} statt {len} Basen", record.seq.len()),
            ));
        }
        record.seq.make_ascii_uppercase();
        let write =
            |w: &mut HashWriter<_>, b: &[u8]| w.write_all(b).map_err(|e| error::io(out, &e));
        write(&mut w, format!(">{name}\n").as_bytes())?;
        for (i, row) in record.seq.chunks(LINE).enumerate() {
            line.clear();
            line.extend_from_slice(row);
            line.push(b'\n');
            write(&mut w, &line)?;
            if i % (1 << 14) == 0 {
                progress.tick(w.bytes);
            }
        }
        next += 1;
    }
    let (w, bytes, sha) = w.finish();
    let file = w
        .into_inner()
        .map_err(|e| error::io(out, &e.into_error()))?;
    file.sync_all().map_err(|e| error::io(out, &e))?;
    if bytes != spec.bytes || sha != spec.sha256 {
        return Err(wrong(
            source,
            "Namen und Längen stimmen, aber die Basen weichen ab".to_string(),
        ));
    }
    Ok(())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// chrA mit 70 Basen, chrB mit 5; die Prüfsumme ist mit `sha256sum` gebildet.
    pub(crate) const SMALL: Spec = Spec {
        contigs: "chrA\t70\nchrB\t5\n",
        bytes: 90,
        sha256: "e4d2cd48b1457c072702a24fa2a440003ed948623da9a494951ec7153610ed8f",
    };

    pub(crate) fn small_source() -> String {
        format!(
            ">chrA erste\n{}\n{}\n>chrA_alt\nTTTT\n>chrB\nacgtn\n",
            "acgtACGTAC".repeat(4),
            "ACGTACGTAC".repeat(3)
        )
    }

    fn folder(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("gc-data-ref-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn every_source_gives_the_same_file() {
        let d = folder("gleich");
        let (src, out) = (d.join("a.fa"), d.join("b.fa"));
        std::fs::write(&src, small_source()).unwrap();
        normalize(&src, &out, &SMALL).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with(">chrA\nACGTACGTAC") && text.ends_with(">chrB\nACGTN\n"));
        // zweiter Durchgang über die eigene Ausgabe ändert nichts
        let again = d.join("c.fa");
        normalize(&out, &again, &SMALL).unwrap();
        assert_eq!(std::fs::read_to_string(&again).unwrap(), text);
        // .fai zeigt auf die erste Base jedes Contigs
        for l in SMALL.fai().lines() {
            let f: Vec<&str> = l.split('\t').collect();
            let at: usize = f[2].parse().unwrap();
            assert!(
                text[at..].starts_with("ACGT") && text[..at].ends_with(&format!(">{}\n", f[0]))
            );
        }
        std::fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn another_reference_is_refused_with_the_place() {
        let d = folder("falsch");
        let (src, out) = (d.join("a.fa"), d.join("b.fa"));
        for (text, says) in [
            (
                small_source().replace(">chrB\nacgtn", ">chrB\nacgta"),
                "Basen",
            ),
            (
                small_source().replace(">chrB\nacgtn", ">chrB\nacgt"),
                "chrB hat 4",
            ),
            (small_source().replace(">chrB", ">2"), "chrB fehlt"),
        ] {
            std::fs::write(&src, text).unwrap();
            let e = normalize(&src, &out, &SMALL).unwrap_err();
            assert_eq!(e.code, "DATEN.REFERENZ_FALSCH");
            assert!(e.what.contains(says), "{}", e.what);
        }
        std::fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn pinned_reference_has_2580_contigs_and_the_pinned_size() {
        let spec = &crate::pins::REFERENCE;
        let list = spec.list();
        assert_eq!(list.len(), 2580);
        let bytes: usize = list
            .iter()
            .map(|(n, l)| n.len() + 2 + l + l.div_ceil(LINE))
            .sum();
        assert_eq!(bytes as u64, spec.bytes);
    }
}
