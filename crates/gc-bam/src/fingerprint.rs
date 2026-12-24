//! Allele an festen, häufigen SNV-Stellen zählen: Grundlage für den Proben-Fingerabdruck (wie
//! Somalier), das Geschlecht aus der Heterozygotie auf X und die Schätzung fremder DNA in der
//! Probe (wie VerifyBamID).
//!
//! Die Stellen kommen aus einer Tabelle (`contig`, Position ab 1, Ref, Alt, Allelfrequenz
//! gesamt, dann je Population). Gezählt wird beim Durchlauf über die nach Ort sortierte BAM:
//! Für jeden Satz werden die Stellen in seinen ausgerichteten Stücken angesehen. Weil die Sätze
//! nach Ort kommen, liegen alle Stellen vor dem Anfang des aktuellen Satzes hinter uns; ein
//! Zeiger je Contig genügt.

/// Die mitgelieferte Tabelle: häufige SNVs aus gnomAD v4.1 Genomen (CC0), siehe Handbuch
/// `verfahren/fingerabdruck.md`.
pub const PANEL: &str = include_str!("../daten/fingerabdruck_gnomad41.tsv");

/// Mindest-MAPQ eines Satzes, dessen Basen zählen (wie Somalier: 20).
pub const MIN_MAPQ: u8 = 20;
/// Mindest-Basenqualität (wie Somalier: 20).
pub const MIN_BASEQ: u8 = 20;

const UNMAPPED: u16 = 0x4;
const SECONDARY: u16 = 0x100;
const QC_FAIL: u16 = 0x200;
const DUPLICATE: u16 = 0x400;
const SUPPLEMENTARY: u16 = 0x800;

/// Eine Stelle der Tabelle.
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    pub contig: String,
    /// Position ab 0.
    pub pos: u64,
    pub reference: u8,
    pub alt: u8,
    /// Allelfrequenz des Alt-Allels, gesamt und je Population (Reihenfolge wie im Kopf).
    pub af: f64,
    pub pop_af: Vec<f64>,
}

/// Gezählte Basen an einer Stelle.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Counts {
    pub reference: u32,
    pub alt: u32,
    pub other: u32,
}

/// Die Stellen und ihre Zähler.
#[derive(Debug, Clone)]
pub struct Fingerprint {
    pub sites: Vec<Site>,
    /// Namen der Populationen aus dem Kopf der Tabelle.
    pub populations: Vec<String>,
    pub counts: Vec<Counts>,
    /// Je Contig-Nummer der BAM: Bereich der Stellen in `sites` (nach Ort sortiert).
    by_tid: Vec<(usize, usize)>,
    /// Je Contig-Nummer: erste Stelle, die noch vor uns liegen kann.
    cursor: Vec<usize>,
}

/// 4-Bit-Code der BAM zu Base.
const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

fn same_contig(a: &str, b: &str) -> bool {
    a == b || a.strip_prefix("chr").unwrap_or(a) == b.strip_prefix("chr").unwrap_or(b)
}

impl Fingerprint {
    /// Liest die Tabelle. Zeilen mit `#` am Anfang sind Kopf; die Kopfzeile
    /// `#contig pos ref alt af <pop>...` nennt die Populationen.
    pub fn parse(text: &str) -> Result<(Vec<Site>, Vec<String>), String> {
        let mut sites = Vec::new();
        let mut populations = Vec::new();
        for (n, line) in text.lines().enumerate() {
            if line.is_empty() {
                continue;
            }
            if let Some(head) = line.strip_prefix('#') {
                let cols: Vec<&str> = head.split('\t').collect();
                if cols.len() > 5 && cols[0] == "contig" {
                    populations = cols[5..].iter().map(|s| s.to_string()).collect();
                }
                continue;
            }
            let c: Vec<&str> = line.split('\t').collect();
            let bad = || format!("Zeile {}: {line}", n + 1);
            if c.len() < 5 || c[2].len() != 1 || c[3].len() != 1 {
                return Err(bad());
            }
            let pos: u64 = c[1].parse().map_err(|_| bad())?;
            if pos == 0 {
                return Err(bad());
            }
            let af: f64 = c[4].parse().map_err(|_| bad())?;
            let pop_af = c[5..]
                .iter()
                .map(|x| x.parse::<f64>().map_err(|_| bad()))
                .collect::<Result<Vec<_>, _>>()?;
            sites.push(Site {
                contig: c[0].to_string(),
                pos: pos - 1,
                reference: c[2].as_bytes()[0].to_ascii_uppercase(),
                alt: c[3].as_bytes()[0].to_ascii_uppercase(),
                af,
                pop_af,
            });
        }
        Ok((sites, populations))
    }

    /// Die mitgelieferte Tabelle für die Contigs einer BAM.
    pub fn builtin(contigs: &[String]) -> Self {
        let (sites, pops) = Self::parse(PANEL).expect("mitgelieferte Tabelle ist gültig");
        Self::new(sites, pops, contigs)
    }

    /// Ordnet die Stellen den Contigs der BAM zu (Namen mit oder ohne `chr`). Stellen auf
    /// Contigs, die die BAM nicht hat, bleiben ungezählt.
    pub fn new(sites: Vec<Site>, populations: Vec<String>, contigs: &[String]) -> Self {
        let mut sites = sites;
        let tid_of = |name: &str| contigs.iter().position(|c| same_contig(c, name));
        sites.sort_by_key(|s| (tid_of(&s.contig).unwrap_or(usize::MAX), s.pos));
        let mut by_tid = vec![(0usize, 0usize); contigs.len()];
        let mut i = 0;
        while i < sites.len() {
            let Some(t) = tid_of(&sites[i].contig) else {
                break;
            };
            let start = i;
            while i < sites.len() && tid_of(&sites[i].contig) == Some(t) {
                i += 1;
            }
            by_tid[t] = (start, i);
        }
        let cursor = by_tid.iter().map(|r| r.0).collect();
        Fingerprint {
            counts: vec![Counts::default(); sites.len()],
            sites,
            populations,
            by_tid,
            cursor,
        }
    }

    /// Zählt einen rohen Datensatz (ohne Längenfeld). Die Sätze müssen nach Ort sortiert kommen.
    pub fn push(&mut self, rec: &[u8]) {
        if rec.len() < 32 {
            return;
        }
        let tid = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
        let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        if tid < 0
            || pos < 0
            || flag & (UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE | SUPPLEMENTARY) != 0
            || rec[9] < MIN_MAPQ
        {
            return;
        }
        let t = tid as usize;
        let Some(&(_, end)) = self.by_tid.get(t) else {
            return;
        };
        let pos = pos as u64;
        let mut k = self.cursor[t];
        while k < end && self.sites[k].pos < pos {
            k += 1;
        }
        self.cursor[t] = k;
        if k == end {
            return;
        }
        let l_name = rec[8] as usize;
        let n_cigar = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let l_seq = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]) as usize;
        let cigar_at = 32 + l_name;
        let seq_at = cigar_at + 4 * n_cigar;
        let qual_at = seq_at + l_seq.div_ceil(2);
        if qual_at + l_seq > rec.len() {
            return;
        }
        let (mut ref_at, mut query_at) = (pos, 0usize);
        for c in 0..n_cigar {
            let o = cigar_at + 4 * c;
            let op = u32::from_le_bytes([rec[o], rec[o + 1], rec[o + 2], rec[o + 3]]);
            let len = (op >> 4) as u64;
            match op & 0xf {
                0 | 7 | 8 => {
                    let block_end = ref_at + len;
                    while k < end && self.sites[k].pos < block_end {
                        let s = &self.sites[k];
                        if s.pos >= ref_at {
                            let q = query_at + (s.pos - ref_at) as usize;
                            if rec[qual_at + q] >= MIN_BASEQ {
                                let byte = rec[seq_at + q / 2];
                                let code = if q.is_multiple_of(2) {
                                    byte >> 4
                                } else {
                                    byte & 0xf
                                };
                                let base = BASES[code as usize];
                                let n = &mut self.counts[k];
                                if base == s.reference {
                                    n.reference += 1;
                                } else if base == s.alt {
                                    n.alt += 1;
                                } else {
                                    n.other += 1;
                                }
                            }
                        }
                        k += 1;
                    }
                    ref_at = block_end;
                    query_at += len as usize;
                }
                1 | 4 => query_at += len as usize,
                2 | 3 => {
                    // Stellen in einer Lücke des Reads zählen nicht.
                    let gap_end = ref_at + len;
                    while k < end && self.sites[k].pos < gap_end {
                        k += 1;
                    }
                    ref_at = gap_end;
                }
                _ => {}
            }
        }
    }
}

/// Genotyp einer Stelle aus dem Anteil der Alt-Basen, wie Somalier: unter 0,15 Ref, 0,2 bis
/// 0,8 gemischt, über 0,85 Alt; dazwischen oder unter `min_depth` unbekannt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Genotype {
    HomRef,
    Het,
    HomAlt,
    Unknown,
}

impl Counts {
    pub fn depth(&self) -> u32 {
        self.reference + self.alt
    }

    pub fn genotype(&self, min_depth: u32) -> Genotype {
        let d = self.depth();
        if d < min_depth {
            return Genotype::Unknown;
        }
        let ab = self.alt as f64 / d as f64;
        if ab < 0.15 {
            Genotype::HomRef
        } else if (0.2..=0.8).contains(&ab) {
            Genotype::Het
        } else if ab > 0.85 {
            Genotype::HomAlt
        } else {
            Genotype::Unknown
        }
    }
}

/// Ergebnis der Schätzung fremder DNA.
#[derive(Debug, Clone, PartialEq)]
pub struct Contamination {
    /// Geschätzter Anteil fremder DNA (0 bis 0,5).
    pub alpha: f64,
    /// Log-Likelihood beim Schätzwert und bei 0 (für den Abstand).
    pub log_lik: f64,
    pub log_lik_zero: f64,
    /// Benutzte Stellen.
    pub sites: usize,
}

/// Schätzt den Anteil fremder DNA wie VerifyBamID ohne Chip-Genotypen (FREEMIX): Die Probe
/// hat an jeder Stelle einen unbekannten Genotyp nach Hardy-Weinberg mit der Allelfrequenz
/// `af`; ein Anteil `alpha` der Basen stammt von einer fremden Person mit eigenem Genotyp aus
/// derselben Verteilung; jede Base ist mit `err` falsch gelesen. Maximiert wird die
/// Likelihood der Ref- und Alt-Zählungen über `alpha` in [0, 0,5] (Goldener Schnitt).
/// `af(i)` liefert die Frequenz für Stelle i (z. B. gesamt oder an die Herkunft angepasst);
/// Stellen mit `use_site(i) == false` oder ohne Tiefe fehlen.
pub fn contamination(
    counts: &[Counts],
    af: impl Fn(usize) -> f64,
    use_site: impl Fn(usize) -> bool,
    err: f64,
    max_depth: u32,
) -> Contamination {
    let picked: Vec<(u32, u32, f64)> = counts
        .iter()
        .enumerate()
        .filter(|(i, c)| use_site(*i) && c.depth() > 0 && c.depth() <= max_depth)
        .map(|(i, c)| (c.reference, c.alt, af(i).clamp(1e-4, 1.0 - 1e-4)))
        .collect();
    let log_lik = |alpha: f64| -> f64 {
        let mut total = 0.0;
        for &(r, a, p) in &picked {
            let q = 1.0 - p;
            let prior = [q * q, 2.0 * p * q, p * p];
            let mut site = 0.0;
            for (g, pg) in prior.iter().enumerate() {
                for (h, ph) in prior.iter().enumerate() {
                    let frac = (1.0 - alpha) * g as f64 / 2.0 + alpha * h as f64 / 2.0;
                    let pa = frac * (1.0 - err) + (1.0 - frac) * err;
                    site += pg * ph * pa.powi(a as i32) * (1.0 - pa).powi(r as i32);
                }
            }
            total += site.max(1e-300).ln();
        }
        total
    };
    // Goldener Schnitt auf [0, 0,5]; die Likelihood ist dort eingipflig.
    let (mut lo, mut hi) = (0.0f64, 0.5f64);
    let g = (5f64.sqrt() - 1.0) / 2.0;
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (log_lik(x1), log_lik(x2));
    for _ in 0..60 {
        if f1 >= f2 {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - g * (hi - lo);
            f1 = log_lik(x1);
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + g * (hi - lo);
            f2 = log_lik(x2);
        }
    }
    let alpha = (lo + hi) / 2.0;
    let zero = log_lik(0.0);
    let (alpha, best) = if zero >= log_lik(alpha) {
        (0.0, zero)
    } else {
        (alpha, log_lik(alpha))
    };
    Contamination {
        alpha,
        log_lik: best,
        log_lik_zero: zero,
        sites: picked.len(),
    }
}

/// Anteile der Herkunft aus den Populationen der Tabelle, wie eine überwachte
/// ADMIXTURE-Schätzung mit festen Allelfrequenzen: Jede Allelkopie der sicheren Genotypen
/// stammt mit Gewicht w_k aus Population k; EM über die Gewichte. Ergebnis summiert zu 1.
pub fn ancestry(fp: &Fingerprint, min_depth: u32, rounds: usize) -> Vec<f64> {
    let k = fp.populations.len();
    if k == 0 {
        return Vec::new();
    }
    let calls: Vec<(usize, u32)> = fp
        .counts
        .iter()
        .enumerate()
        .filter(|(i, _)| is_autosome(&fp.sites[*i].contig))
        .filter_map(|(i, c)| match c.genotype(min_depth) {
            Genotype::HomRef => Some((i, 0)),
            Genotype::Het => Some((i, 1)),
            Genotype::HomAlt => Some((i, 2)),
            Genotype::Unknown => None,
        })
        .collect();
    let mut w = vec![1.0 / k as f64; k];
    if calls.is_empty() {
        return w;
    }
    let mut r = vec![0.0; k];
    for _ in 0..rounds {
        let mut acc = vec![0.0; k];
        for &(i, g) in &calls {
            let f = &fp.sites[i].pop_af;
            for (copies, alt) in [(g, true), (2 - g, false)] {
                if copies == 0 {
                    continue;
                }
                let mut sum = 0.0;
                for j in 0..k {
                    let p = f[j].clamp(1e-4, 1.0 - 1e-4);
                    r[j] = w[j] * if alt { p } else { 1.0 - p };
                    sum += r[j];
                }
                for j in 0..k {
                    acc[j] += copies as f64 * r[j] / sum;
                }
            }
        }
        let total: f64 = acc.iter().sum();
        for j in 0..k {
            w[j] = acc[j] / total;
        }
    }
    w
}

/// Chromosom 1 bis 22 (mit oder ohne `chr`).
pub fn is_autosome(name: &str) -> bool {
    let n = name.strip_prefix("chr").unwrap_or(name);
    matches!(n.parse::<u32>(), Ok(1..=22)) && !n.starts_with('0')
}

/// X ohne die pseudoautosomalen Bereiche (die Tabelle enthält nur solche Stellen).
pub fn is_x(name: &str) -> bool {
    name.strip_prefix("chr").unwrap_or(name) == "X"
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Baut einen rohen BAM-Satz mit einem einzigen Stück `M`.
    fn record(
        tid: i32,
        pos: i32,
        flag: u16,
        mapq: u8,
        cigar: &[(u32, u32)],
        seq: &[u8],
    ) -> Vec<u8> {
        let name = b"r\0";
        let mut r = Vec::new();
        r.extend(tid.to_le_bytes());
        r.extend(pos.to_le_bytes());
        r.push(name.len() as u8);
        r.push(mapq);
        r.extend(0u16.to_le_bytes());
        r.extend((cigar.len() as u16).to_le_bytes());
        r.extend(flag.to_le_bytes());
        r.extend((seq.len() as u32).to_le_bytes());
        r.extend((-1i32).to_le_bytes());
        r.extend((-1i32).to_le_bytes());
        r.extend(0i32.to_le_bytes());
        r.extend(name);
        for (len, op) in cigar {
            r.extend((len << 4 | op).to_le_bytes());
        }
        let code = |b: u8| BASES.iter().position(|&x| x == b).unwrap() as u8;
        for pair in seq.chunks(2) {
            let hi = code(pair[0]) << 4;
            let lo = pair.get(1).map_or(0, |&b| code(b));
            r.push(hi | lo);
        }
        r.extend(std::iter::repeat_n(30u8, seq.len()));
        r
    }

    fn fp() -> Fingerprint {
        let text = "#contig\tpos\tref\talt\taf\tafr\tnfe\nchr1\t3\tA\tG\t0.5\t0.4\t0.6\nchr1\t6\tC\tT\t0.5\t0.5\t0.5\n";
        let (sites, pops) = Fingerprint::parse(text).unwrap();
        assert_eq!(pops, vec!["afr", "nfe"]);
        Fingerprint::new(sites, pops, &["1".to_string()])
    }

    #[test]
    fn counts_ref_alt_and_skips_deletions() {
        let mut f = fp();
        // Read ab 0: Stelle 2 (ab 0) ist G = alt, Stelle 5 ist C = ref.
        f.push(&record(0, 0, 0, 60, &[(8, 0)], b"AAGAACAA"));
        // Read mit Deletion über Stelle 5: 3M 3D 2M ab 0, Stelle 2 = A = ref.
        f.push(&record(0, 0, 0, 60, &[(3, 0), (3, 2), (2, 0)], b"AAAAA"));
        // MAPQ zu klein und Duplikat zählen nicht.
        f.push(&record(0, 1, 0, 5, &[(6, 0)], b"AGAACA"));
        f.push(&record(0, 1, 0x400, 60, &[(6, 0)], b"AGAACA"));
        assert_eq!(
            f.counts[0],
            Counts {
                reference: 1,
                alt: 1,
                other: 0
            }
        );
        assert_eq!(
            f.counts[1],
            Counts {
                reference: 1,
                alt: 0,
                other: 0
            }
        );
    }

    /// Mischung bekannter Anteile: zwei Personen mit Genotypen nach Hardy-Weinberg, Basen
    /// gezogen mit Anteil alpha von der zweiten. Die Schätzung trifft alpha auf 0,5 %-Punkte.
    #[test]
    fn contamination_recovers_known_mixture() {
        let mut x = 99u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        for alpha in [0.0, 0.01, 0.03, 0.1] {
            let mut counts = Vec::new();
            let mut afs = Vec::new();
            for _ in 0..8000 {
                let p = 0.25 + 0.5 * rnd();
                let geno = |r: f64| {
                    (r < p * p) as u32 * 2 + (r >= p * p && r < p * p + 2.0 * p * (1.0 - p)) as u32
                };
                let (a, b) = (geno(rnd()), geno(rnd()));
                let mut c = Counts::default();
                for _ in 0..30 {
                    let from_b = rnd() < alpha;
                    let g = if from_b { b } else { a };
                    let alt = rnd() < g as f64 / 2.0;
                    let alt = if rnd() < 0.002 { !alt } else { alt };
                    if alt { c.alt += 1 } else { c.reference += 1 }
                }
                counts.push(c);
                afs.push(p);
            }
            let est = contamination(&counts, |i| afs[i], |_| true, 0.002, 1000);
            assert!(
                (est.alpha - alpha).abs() < 0.005,
                "alpha {alpha}: {}",
                est.alpha
            );
        }
    }

    #[test]
    fn ancestry_finds_the_population() {
        let mut x = 7u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut sites = Vec::new();
        let mut counts = Vec::new();
        for i in 0..5000 {
            let (pa, pb) = (0.1 + 0.8 * rnd(), 0.1 + 0.8 * rnd());
            // Person aus Population b.
            let g = (rnd() < pb) as u32 + (rnd() < pb) as u32;
            sites.push(Site {
                contig: "chr1".into(),
                pos: i,
                reference: b'A',
                alt: b'G',
                af: 0.5,
                pop_af: vec![pa, pb],
            });
            counts.push(Counts {
                reference: 20 - 10 * g,
                alt: 10 * g,
                other: 0,
            });
        }
        let mut f = Fingerprint::new(sites, vec!["a".into(), "b".into()], &["chr1".to_string()]);
        f.counts = counts;
        let w = ancestry(&f, 10, 100);
        assert!(w[1] > 0.95, "{w:?}");
    }

    #[test]
    fn insertion_shifts_query() {
        let mut f = fp();
        // 2M 2I 6M ab 0: Referenzstelle 2 ist Read-Base 4.
        f.push(&record(
            0,
            0,
            0,
            60,
            &[(2, 0), (2, 1), (6, 0)],
            b"AATTGAATAA",
        ));
        assert_eq!(f.counts[0].alt, 1);
        assert_eq!(f.counts[1].alt, 1);
    }
}
