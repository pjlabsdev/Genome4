//! Chromosomen, Banden und Gene von GRCh38 für Karte und Suche.
//!
//! Quellen: GENCODE v49 (MANE Select, sonst Ensembl canonical), UCSC cytoBandIdeo. Die Dateien
//! unter `data/` baut `bench/karte/build_genes.py`.

use flate2::read::GzDecoder;
use std::collections::HashMap;
use std::io::Read;
use std::ops::Range;
use std::sync::OnceLock;

static GENES: &[u8] = include_bytes!("../data/gene_grch38.tsv.gz");
static BANDS: &[u8] = include_bytes!("../data/banden_grch38.tsv.gz");

/// Eine Stelle oder ein Bereich, 1-basiert und einschließlich.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Region {
    pub contig: usize,
    pub start: u32,
    pub end: u32,
}

#[derive(Clone, Debug)]
pub struct Band {
    pub start: u32,
    pub end: u32,
    pub name: String,
    /// Färbung 0 bis 100; `None` für Zentromer und Satelliten.
    pub stain: Option<u8>,
    pub centromere: bool,
}

#[derive(Clone, Debug)]
pub struct Contig {
    /// Mit `chr`, wie in GRCh38.
    pub name: String,
    pub length: u32,
    pub bands: Vec<Band>,
    /// Gene dieses Chromosoms in [`Genome::genes`], nach Anfang geordnet.
    pub genes: Range<usize>,
    /// Längstes Gen, damit die Bereichssuche weit genug links beginnt.
    longest: u32,
}

#[derive(Clone, Debug)]
pub struct Gene {
    pub name: String,
    pub contig: usize,
    pub forward: bool,
    pub start: u32,
    pub end: u32,
    /// Kodierender Bereich; `None` bei nicht kodierenden Genen.
    pub cds: Option<(u32, u32)>,
    pub transcript: String,
    pub exons: Vec<(u32, u32)>,
}

impl Gene {
    pub fn region(&self) -> Region {
        Region {
            contig: self.contig,
            start: self.start,
            end: self.end,
        }
    }
}

pub struct Genome {
    pub contigs: Vec<Contig>,
    pub genes: Vec<Gene>,
    by_name: HashMap<String, usize>,
}

/// Treffer der Suche.
#[derive(Clone, Debug, PartialEq)]
pub enum Hit {
    Gene(usize),
    Region(Region),
}

fn unpack(bytes: &[u8]) -> String {
    let mut s = String::new();
    GzDecoder::new(bytes)
        .read_to_string(&mut s)
        .expect("eingebaute Kartendaten sind lesbar");
    s
}

impl Genome {
    /// Die eingebauten Daten, einmal gelesen.
    pub fn grch38() -> &'static Genome {
        static G: OnceLock<Genome> = OnceLock::new();
        G.get_or_init(|| Self::parse(&unpack(BANDS), &unpack(GENES)))
    }

    fn parse(bands: &str, genes: &str) -> Genome {
        let mut contigs: Vec<Contig> = Vec::new();
        for line in bands.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            let end: u32 = f[2].parse().expect("Bandende");
            if contigs.last().is_none_or(|c| c.name != f[0]) {
                contigs.push(Contig {
                    name: f[0].into(),
                    length: 0,
                    bands: Vec::new(),
                    genes: 0..0,
                    longest: 0,
                });
            }
            let c = contigs.last_mut().expect("eben angelegt");
            c.length = c.length.max(end);
            c.bands.push(Band {
                start: f[1].parse::<u32>().expect("Bandanfang") + 1,
                end,
                name: f[3].into(),
                stain: match f[4] {
                    "gneg" => Some(0),
                    s => s.strip_prefix("gpos").and_then(|n| n.parse().ok()),
                },
                centromere: f[4] == "acen",
            });
        }
        let index: HashMap<String, usize> = contigs
            .iter()
            .enumerate()
            .map(|(i, c)| (c.name.clone(), i))
            .collect();
        let mut out: Vec<Gene> = Vec::new();
        for line in genes.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            let n = |i: usize| f[i].parse::<u32>().expect("Zahl");
            out.push(Gene {
                name: f[0].into(),
                contig: index[f[1]],
                forward: f[2] == "+",
                start: n(3),
                end: n(4),
                cds: (n(5) > 0).then(|| (n(5), n(6))),
                transcript: f[7].into(),
                exons: f[8]
                    .split(',')
                    .map(|e| {
                        let (a, b) = e.split_once('-').expect("Exon");
                        (a.parse().expect("Zahl"), b.parse().expect("Zahl"))
                    })
                    .collect(),
            });
        }
        for (i, c) in contigs.iter_mut().enumerate() {
            let from = out.partition_point(|g| g.contig < i);
            let to = out.partition_point(|g| g.contig <= i);
            c.genes = from..to;
            c.longest = out[from..to]
                .iter()
                .map(|g| g.end - g.start)
                .max()
                .unwrap_or(0);
        }
        // Gene in beiden pseudoautosomalen Regionen: der Name führt zum X-Chromosom.
        let mut by_name = HashMap::new();
        for (i, g) in out.iter().enumerate() {
            by_name.entry(g.name.to_uppercase()).or_insert(i);
        }
        Genome {
            contigs,
            genes: out,
            by_name,
        }
    }

    /// Nummer eines Chromosoms, mit oder ohne `chr`, `MT` wie `chrM`.
    pub fn contig(&self, name: &str) -> Option<usize> {
        let n = name.trim();
        let n = match n.get(..3) {
            Some(p) if p.eq_ignore_ascii_case("chr") => &n[3..],
            _ => n,
        };
        let n = if n.eq_ignore_ascii_case("MT") { "M" } else { n };
        self.contigs
            .iter()
            .position(|c| c.name[3..].eq_ignore_ascii_case(n))
    }

    pub fn gene(&self, name: &str) -> Option<&Gene> {
        self.by_name
            .get(&name.trim().to_uppercase())
            .map(|&i| &self.genes[i])
    }

    /// Gene, die den Bereich berühren.
    pub fn genes_in(&self, r: Region) -> impl Iterator<Item = &Gene> {
        let c = &self.contigs[r.contig];
        let genes = &self.genes[c.genes.clone()];
        let from = genes.partition_point(|g| g.start < r.start.saturating_sub(c.longest));
        genes[from..]
            .iter()
            .take_while(move |g| g.start <= r.end)
            .filter(move |g| g.end >= r.start)
    }

    pub fn band_at(&self, contig: usize, pos: u32) -> Option<&Band> {
        self.contigs[contig]
            .bands
            .iter()
            .find(|b| b.start <= pos && pos <= b.end)
    }

    /// `chr6`, `6:29.9M`, `chr6:29,942,532-29,945,870`, `6p21.3`.
    pub fn parse_region(&self, text: &str) -> Option<Region> {
        let t: String = text.chars().filter(|c| !c.is_whitespace()).collect();
        if let Some((c, span)) = t.split_once(':') {
            let contig = self.contig(c)?;
            let length = self.contigs[contig].length;
            let (a, b) = match span.split_once(['-', '–']) {
                Some((a, b)) => (position(a)?, position(b)?),
                None => {
                    let p = position(span)?;
                    (p, p)
                }
            };
            if a == 0 || a > b || a > length {
                return None;
            }
            return Some(Region {
                contig,
                start: a,
                end: b.min(length),
            });
        }
        if let Some(contig) = self.contig(&t) {
            return Some(Region {
                contig,
                start: 1,
                end: self.contigs[contig].length,
            });
        }
        // Bande: Chromosom, dann p oder q
        let arm = t.find(['p', 'q'])?;
        let contig = self.contig(&t[..arm])?;
        let band = &t[arm..];
        let mut hit = self.contigs[contig]
            .bands
            .iter()
            .filter(|b| b.name.starts_with(band));
        let first = hit.next()?;
        let last = hit.next_back().unwrap_or(first);
        Some(Region {
            contig,
            start: first.start,
            end: last.end,
        })
    }

    /// Suche der Befehlszeile: Bereich, genauer Genname, dann Namensanfang, dann Teil des Namens.
    pub fn search(&self, text: &str, limit: usize) -> Vec<Hit> {
        let q = text.trim().to_uppercase();
        if q.is_empty() {
            return Vec::new();
        }
        let mut out = Vec::new();
        if let Some(r) = self.parse_region(text) {
            out.push(Hit::Region(r));
        }
        let exact = self.by_name.get(&q).copied();
        out.extend(exact.map(Hit::Gene));
        for begin in [true, false] {
            if !begin && q.len() < 2 {
                break;
            }
            let mut found: Vec<usize> = (0..self.genes.len())
                .filter(|&i| {
                    let n = self.genes[i].name.to_uppercase();
                    Some(i) != exact
                        && if begin {
                            n.starts_with(&q)
                        } else {
                            !n.starts_with(&q) && n.contains(&q)
                        }
                })
                .collect();
            found.sort_by_key(|&i| (self.genes[i].name.len(), &self.genes[i].name));
            out.extend(found.into_iter().map(Hit::Gene));
            if out.len() >= limit {
                break;
            }
        }
        out.truncate(limit);
        out
    }

    pub fn label(&self, r: Region) -> String {
        let c = &self.contigs[r.contig];
        if r.start == 1 && r.end == c.length {
            c.name.clone()
        } else if r.start == r.end {
            format!("{}:{}", c.name, thousands(r.start as u64))
        } else {
            format!(
                "{}:{}-{}",
                c.name,
                thousands(r.start as u64),
                thousands(r.end as u64)
            )
        }
    }
}

/// `29942532`, `29,942,532`, `29.9M`, `500k`.
fn position(s: &str) -> Option<u32> {
    let s = s.replace([',', '_', '\''], "");
    let (digits, factor) = match s.chars().last()? {
        'm' | 'M' => (&s[..s.len() - 1], 1e6),
        'k' | 'K' => (&s[..s.len() - 1], 1e3),
        _ => return s.parse().ok(),
    };
    let v = digits.parse::<f64>().ok()? * factor;
    (v >= 0.0 && v <= u32::MAX as f64).then_some(v.round() as u32)
}

/// Zahl mit Komma als Tausendertrenner, wie in Koordinaten üblich.
pub fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn built_in_data_is_complete() {
        let g = Genome::grch38();
        assert_eq!(g.contigs.len(), 25);
        assert_eq!(g.contigs[0].length, 248_956_422);
        assert_eq!(g.contigs[24].name, "chrM");
        assert!(g.genes.len() > 19_000);
        for gene in &g.genes {
            assert!(gene.start <= gene.end && gene.end <= g.contigs[gene.contig].length);
            assert!(!gene.exons.is_empty());
        }
        // die Gene der eigenen Werkzeuge müssen auffindbar sein
        for name in [
            "APOE", "LPA", "BRCA1", "BRCA2", "HLA-A", "HLA-DRB1", "KIR2DL1", "CYP2D6",
        ] {
            assert!(g.gene(name).is_some(), "{name}");
        }
    }

    #[test]
    fn genes_in_a_region_include_long_ones_that_start_far_left() {
        let g = Genome::grch38();
        let naive = |r: Region| {
            let mut v: Vec<&str> = g
                .genes
                .iter()
                .filter(|x| x.contig == r.contig && x.start <= r.end && x.end >= r.start)
                .map(|x| x.name.as_str())
                .collect();
            v.sort();
            v
        };
        for text in [
            "chr19:44,900,000-44,920,000",
            "X:32M-32.1M",
            "chr6:29.9M",
            "Y",
        ] {
            let r = g.parse_region(text).unwrap();
            let mut v: Vec<&str> = g.genes_in(r).map(|x| x.name.as_str()).collect();
            v.sort();
            assert_eq!(v, naive(r), "{text}");
        }
    }

    #[test]
    fn regions_in_the_ways_people_write_them() {
        let g = Genome::grch38();
        let label = |t: &str| g.parse_region(t).map(|r| g.label(r));
        assert_eq!(label("6:29.9M").as_deref(), Some("chr6:29,900,000"));
        assert_eq!(
            label("chr6:29,942,532-29,945,870").as_deref(),
            Some("chr6:29,942,532-29,945,870")
        );
        assert_eq!(label("mt").as_deref(), Some("chrM"));
        assert_eq!(label("CHRX").as_deref(), Some("chrX"));
        assert_eq!(
            label("6p21.32").as_deref(),
            Some("chr6:32,100,001-33,500,000")
        );
        for bad in [
            "chr6:0-5",
            "chr6:9-5",
            "chr40",
            "chr6:999999999",
            "",
            "ä:1",
            "APOE",
        ] {
            assert_eq!(label(bad), None, "{bad}");
        }
    }

    #[test]
    fn search_puts_the_exact_gene_first() {
        let g = Genome::grch38();
        let names = |q: &str| -> Vec<String> {
            g.search(q, 5)
                .into_iter()
                .map(|h| match h {
                    Hit::Gene(i) => g.genes[i].name.clone(),
                    Hit::Region(r) => g.label(r),
                })
                .collect()
        };
        assert_eq!(names("apoe")[0], "APOE");
        assert_eq!(names("hla-d")[0], "HLA-DMA");
        assert_eq!(names("19")[0], "chr19");
        assert!(names("").is_empty());
    }

    #[test]
    fn thousands_separators() {
        assert_eq!(thousands(0), "0");
        assert_eq!(thousands(999), "999");
        assert_eq!(thousands(1_234_567), "1,234,567");
    }
}
