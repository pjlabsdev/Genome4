//! Lesequalität aus den Reads selbst, wie sie aus dem Sequenzierer kommen: die Teile von FastQC,
//! die für WGS zählen, und die Telomer-Zählung von TelSeq. Ein Durchgang je Read, ohne
//! Referenz, getrennt nach erstem und zweitem Read eines Paars.
//!
//! Gezählt wird:
//! - Basenqualität je Zyklus als Verteilung (daraus Median und Quartile wie FastQC
//!   „Per base sequence quality“),
//! - Basen A, C, G, T, N je Zyklus („Per base sequence content“, „Per base N content“),
//! - mittlere Qualität je Read („Per sequence quality scores“),
//! - GC-Anteil je Read in ganzen Prozent („Per sequence GC content“),
//! - erste Fundstelle der Adapter-Anfänge aus der FastQC-Liste je Read („Adapter Content“),
//! - Telomer-Wiederholungen TTAGGG und CCCTAA je Read (TelSeq).
//!
//! Teilstände aus mehreren Threads werden mit [`ReadQc::merge`] zusammengelegt; das Ergebnis
//! hängt nicht von der Aufteilung ab.

/// Größter Zyklus mit eigenem Fach; längere Reads zählen ab hier im letzten Fach.
pub const MAX_CYCLE: usize = 500;
/// Größte Phred-Qualität mit eigenem Fach.
pub const MAX_QUAL: usize = 93;
/// Länge der Adapter-Anfänge, wie FastQC (12 Basen).
pub const ADAPTER_LEN: usize = 12;
/// Adapter-Anfänge aus der Vorgabeliste von FastQC 0.12 (`adapter_list.txt`), dazu der
/// Anfang des MGI/DNBSEQ-Adapters, weil pjs eigene Daten von MGI kommen.
pub const ADAPTERS: [(&str, &[u8; ADAPTER_LEN]); 7] = [
    ("Illumina Universal", b"AGATCGGAAGAG"),
    ("Illumina Small RNA 3'", b"TGGAATTCTCGG"),
    ("Illumina Small RNA 5'", b"GATCGTCGGACT"),
    ("Nextera", b"CTGTCTCTTATA"),
    ("MGI/DNBSEQ", b"AAGTCGGAGGCC"),
    ("PolyA", b"AAAAAAAAAAAA"),
    ("PolyG", b"GGGGGGGGGGGG"),
];
/// Größte Zahl an Telomer-Wiederholungen je Read mit eigenem Fach.
pub const MAX_TEL: usize = 64;
/// TelSeq-Vorgabe: Ein Read gilt ab so vielen Wiederholungen als telomerisch.
pub const TEL_K: usize = 7;
/// TelSeq: Basen des Genoms mit GC-Anteil 48 bis 52 % (Ding et al. 2014, Konstante im Code).
pub const TEL_GENOME_GC_BASES: f64 = 332_720_800.0;
/// TelSeq: Zahl der Chromosomenenden.
pub const TEL_ENDS: f64 = 46.0;

/// Zähler für einen der beiden Reads eines Paars (oder für Einzelreads).
#[derive(Debug, Clone)]
pub struct MateQc {
    pub reads: u64,
    pub bases: u64,
    /// Längste gesehene Read-Länge (begrenzt auf `MAX_CYCLE`).
    pub cycles: usize,
    /// `qual[c * (MAX_QUAL + 1) + q]`: Basen mit Qualität q im Zyklus c.
    pub qual: Vec<u64>,
    /// `base[c * 5 + b]`, b = A, C, G, T, N.
    pub base: Vec<u64>,
    /// Reads nach mittlerer Qualität, abgerundet wie FastQC.
    pub mean_qual: Vec<u64>,
    /// Je Read-Länge: Reads nach Zahl der G und C. Daraus [`MateQc::gc_percent`].
    pub gc_by_len: std::collections::BTreeMap<usize, Vec<u64>>,
    /// `adapter[a * MAX_CYCLE + p]`: Reads, in denen Adapter a zuerst an Stelle p beginnt.
    pub adapter: Vec<u64>,
    /// Reads nach Zahl der Telomer-Wiederholungen (Maximum aus TTAGGG und CCCTAA).
    pub telomere: Vec<u64>,
    /// Reads mit GC-Anteil von 48 bis 52 % einschließlich (Bezug der TelSeq-Schätzung).
    pub gc_48_52: u64,
}

impl Default for MateQc {
    fn default() -> Self {
        MateQc {
            reads: 0,
            bases: 0,
            cycles: 0,
            qual: vec![0; MAX_CYCLE * (MAX_QUAL + 1)],
            base: vec![0; MAX_CYCLE * 5],
            mean_qual: vec![0; MAX_QUAL + 1],
            gc_by_len: std::collections::BTreeMap::new(),
            adapter: vec![0; ADAPTERS.len() * MAX_CYCLE],
            telomere: vec![0; MAX_TEL + 1],
            gc_48_52: 0,
        }
    }
}

/// Lesequalität für erste und zweite Reads.
#[derive(Debug, Clone, Default)]
pub struct ReadQc {
    pub mates: [MateQc; 2],
}

const CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = code(i as u8);
        i += 1;
    }
    t
};

const fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

const fn kmer(s: &[u8; ADAPTER_LEN]) -> u32 {
    let mut v = 0u32;
    let mut i = 0;
    while i < ADAPTER_LEN {
        v = (v << 2) | code(s[i]) as u32;
        i += 1;
    }
    v
}

const ADAPTER_CODES: [u32; ADAPTERS.len()] = {
    let mut out = [0u32; ADAPTERS.len()];
    let mut i = 0;
    while i < ADAPTERS.len() {
        out[i] = kmer(ADAPTERS[i].1);
        i += 1;
    }
    out
};

impl MateQc {
    /// Zählt einen Read. `qual` als Phred+33, wie in der FASTQ.
    pub fn add(&mut self, seq: &[u8], qual: &[u8]) {
        const MASK: u32 = (1 << (2 * ADAPTER_LEN)) - 1;
        const TTAGGG: u32 = 0b11_11_00_10_10_10;
        const CCCTAA: u32 = 0b01_01_01_11_00_00;
        let n = seq.len();
        self.reads += 1;
        self.bases += n as u64;
        self.cycles = self.cycles.max(n.min(MAX_CYCLE));
        let mut acgt = [0u32; 5];
        let (mut kmer, mut valid) = (0u32, 0usize);
        let mut found = 0u32;
        // Nicht überlappend wie TelSeq: ein Treffer zählt nur, wenn er hinter dem letzten beginnt.
        let (mut tel_t, mut tel_c, mut next_t, mut next_c) = (0usize, 0usize, 0usize, 0usize);
        let base = &mut self.base[..];
        for (i, &b) in seq.iter().enumerate() {
            let k = CODE[b as usize];
            acgt[k as usize] += 1;
            base[i.min(MAX_CYCLE - 1) * 5 + k as usize] += 1;
            if k < 4 {
                kmer = ((kmer << 2) | k as u32) & MASK;
                valid += 1;
                if valid >= 6 {
                    let six = kmer & 0xfff;
                    let at = i + 1 - 6;
                    if six == TTAGGG && at >= next_t {
                        tel_t += 1;
                        next_t = i + 1;
                    } else if six == CCCTAA && at >= next_c {
                        tel_c += 1;
                        next_c = i + 1;
                    }
                    if valid >= ADAPTER_LEN && found != (1 << ADAPTERS.len()) - 1 {
                        for (a, &want) in ADAPTER_CODES.iter().enumerate() {
                            if kmer == want && found & (1 << a) == 0 {
                                found |= 1 << a;
                                let start = (i + 1 - ADAPTER_LEN).min(MAX_CYCLE - 1);
                                self.adapter[a * MAX_CYCLE + start] += 1;
                            }
                        }
                    }
                }
            } else {
                valid = 0;
            }
        }
        let mut sum = 0u64;
        let qh = &mut self.qual[..];
        for (i, &q) in qual.iter().take(n).enumerate() {
            let q = (q.saturating_sub(33) as usize).min(MAX_QUAL);
            sum += q as u64;
            qh[i.min(MAX_CYCLE - 1) * (MAX_QUAL + 1) + q] += 1;
        }
        if n > 0 && qual.len() >= n {
            // Abgerundet wie FastQC (ganzzahlige Division).
            let mean = (sum / n as u64) as usize;
            self.mean_qual[mean.min(MAX_QUAL)] += 1;
        }
        if n > 0 {
            self.gc_by_len.entry(n).or_insert_with(|| vec![0; n + 1])
                [(acgt[1] + acgt[2]) as usize] += 1;
        }
        let called = acgt[0] + acgt[1] + acgt[2] + acgt[3];
        if called > 0 {
            let gc = acgt[1] + acgt[2];
            // Ganzzahlig, damit es nicht an der Rundung hängt: 0,48 ≤ gc/called ≤ 0,52.
            if 100 * gc >= 48 * called && 100 * gc <= 52 * called {
                self.gc_48_52 += 1;
            }
        }
        self.telomere[tel_t.max(tel_c).min(MAX_TEL)] += 1;
    }

    fn merge(&mut self, o: &MateQc) {
        self.reads += o.reads;
        self.bases += o.bases;
        self.cycles = self.cycles.max(o.cycles);
        self.gc_48_52 += o.gc_48_52;
        for (len, counts) in &o.gc_by_len {
            let mine = self
                .gc_by_len
                .entry(*len)
                .or_insert_with(|| vec![0; counts.len()]);
            for (x, y) in mine.iter_mut().zip(counts) {
                *x += y;
            }
        }
        for (a, b) in [
            (&mut self.qual, &o.qual),
            (&mut self.base, &o.base),
            (&mut self.mean_qual, &o.mean_qual),
            (&mut self.adapter, &o.adapter),
            (&mut self.telomere, &o.telomere),
        ] {
            for (x, y) in a.iter_mut().zip(b.iter()) {
                *x += y;
            }
        }
    }

    /// Reads je ganzem Prozent GC (0 bis 100). Ein Read mit g von n Basen G oder C steht für
    /// den Bereich (g ± 0,5) / n und wird anteilig auf die Prozente verteilt, die dieser Bereich
    /// überdeckt (Fach p reicht von p − 0,5 bis p + 0,5 %). Ohne diese Verteilung entsteht bei
    /// festen Read-Längen ein Kamm, weil manche Prozente zwei mögliche Werte bekommen und andere
    /// einen. FastQC glättet aus demselben Grund, mit anderen Gewichten.
    pub fn gc_percent(&self) -> Vec<f64> {
        let mut out = vec![0.0f64; 101];
        for (&len, counts) in &self.gc_by_len {
            let l = len as f64;
            for (g, &k) in counts.iter().enumerate() {
                if k == 0 {
                    continue;
                }
                let lo = ((g as f64 - 0.5) * 100.0 / l).max(0.0);
                let hi = ((g as f64 + 0.5) * 100.0 / l).min(100.0);
                let first = (lo + 0.5).floor().max(0.0) as usize;
                let last = ((hi + 0.5).ceil() as usize).min(100);
                for (p, slot) in out.iter_mut().enumerate().take(last + 1).skip(first) {
                    let a = lo.max(p as f64 - 0.5);
                    let b = hi.min(p as f64 + 0.5);
                    if b > a {
                        *slot += k as f64 * (b - a) / (hi - lo);
                    }
                }
            }
        }
        out
    }

    /// Reads mit mindestens `k` Telomer-Wiederholungen.
    pub fn telomeric(&self, k: usize) -> u64 {
        self.telomere[k.min(MAX_TEL)..].iter().sum()
    }
}

impl ReadQc {
    /// Zählt einen Read; `mate` 0 für erste oder einzelne Reads, 1 für zweite.
    pub fn add(&mut self, mate: usize, seq: &[u8], qual: &[u8]) {
        self.mates[mate.min(1)].add(seq, qual);
    }

    pub fn merge(&mut self, other: &ReadQc) {
        for (a, b) in self.mates.iter_mut().zip(other.mates.iter()) {
            a.merge(b);
        }
    }

    /// Telomerlänge in kb nach TelSeq: telomerische Reads je Read mit 48 bis 52 % GC, mal Basen
    /// des Genoms mit diesem GC-Anteil, durch 46 Enden und 1000. Beide Reads zählen zusammen.
    /// `None`, wenn es keine Bezugsreads gibt.
    pub fn telomere_kb(&self, k: usize) -> Option<f64> {
        let tel: u64 = self.mates.iter().map(|m| m.telomeric(k)).sum();
        let gc: u64 = self.mates.iter().map(|m| m.gc_48_52).sum();
        (gc > 0).then(|| tel as f64 / gc as f64 * TEL_GENOME_GC_BASES / TEL_ENDS / 1000.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_bases_quality_gc() {
        let mut q = ReadQc::default();
        q.add(0, b"ACGTN", b"IIII#");
        let m = &q.mates[0];
        assert_eq!(m.reads, 1);
        assert_eq!(m.cycles, 5);
        assert_eq!(m.base[0], 1); // A im Zyklus 0
        assert_eq!(m.base[4 * 5 + 4], 1); // N im Zyklus 4
        assert_eq!(m.qual[40], 1); // I = 40
        assert_eq!(m.qual[4 * (MAX_QUAL + 1) + 2], 1); // # = 2
        let gc = m.gc_percent();
        assert!((gc.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        // 2 von 5 Basen G oder C: Bereich 30 bis 50 %.
        assert!(gc[40] > 0.0 && gc[29] == 0.0 && gc[51] == 0.0);
        assert_eq!(m.gc_48_52, 1);
        assert_eq!(m.mean_qual[32], 1); // (4*40+2)/5 = 32,4 abgerundet
    }

    #[test]
    fn finds_adapter_once_at_first_position() {
        let mut q = ReadQc::default();
        let read = b"CCCCAGATCGGAAGAGCACAGATCGGAAGAGC";
        q.add(1, read, &vec![b'I'; read.len()]);
        let m = &q.mates[1];
        assert_eq!(m.adapter[4], 1);
        assert_eq!(m.adapter.iter().sum::<u64>(), 1);
    }

    #[test]
    fn telomere_repeats_and_estimate() {
        let mut q = ReadQc::default();
        let tel = b"TTAGGG".repeat(8);
        q.add(0, &tel, &vec![b'I'; tel.len()]);
        let rc = b"CCCTAA".repeat(7);
        q.add(1, &rc, &vec![b'I'; rc.len()]);
        q.add(0, b"ACGTACGTGC", b"IIIIIIIIII");
        assert_eq!(q.mates[0].telomere[8], 1);
        assert_eq!(q.mates[1].telomere[7], 1);
        assert_eq!(q.mates[0].telomeric(TEL_K) + q.mates[1].telomeric(TEL_K), 2);
        let kb = q.telomere_kb(TEL_K).unwrap();
        assert!((kb - TEL_GENOME_GC_BASES / TEL_ENDS / 1000.0).abs() < 1e-6);
    }

    #[test]
    fn telomere_not_overlapping_and_after_n() {
        let mut q = ReadQc::default();
        // TTAGGGTTAGGG mit N dazwischen: zwei Treffer; überlappend gäbe es nicht mehr.
        q.add(0, b"TTAGGGNTTAGGGTTAGG", b"IIIIIIIIIIIIIIIIII");
        assert_eq!(q.mates[0].telomere[2], 1);
    }

    /// Rechenzeit je Base, `cargo test --release -p gc-bam zeit_je_base -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn zeit_je_base() {
        let mut x = 12345u64;
        let reads: Vec<Vec<u8>> = (0..200_000)
            .map(|_| {
                (0..150)
                    .map(|_| {
                        x ^= x << 13;
                        x ^= x >> 7;
                        x ^= x << 17;
                        b"ACGT"[(x & 3) as usize]
                    })
                    .collect()
            })
            .collect();
        let qual = vec![b'F'; 150];
        let mut q = ReadQc::default();
        let t = std::time::Instant::now();
        for r in &reads {
            q.add(0, r, &qual);
        }
        let ns = t.elapsed().as_nanos() as f64 / (reads.len() * 150) as f64;
        println!("{ns:.2} ns je Base");
    }

    #[test]
    fn merge_is_order_independent() {
        let reads: [&[u8]; 3] = [b"ACGTTTAGGG", b"GGGGGGGGGGGGGG", b"NNNACGT"];
        let mut all = ReadQc::default();
        for r in reads {
            all.add(0, r, &vec![b'5'; r.len()]);
        }
        let mut a = ReadQc::default();
        let mut b = ReadQc::default();
        a.add(0, reads[2], &vec![b'5'; reads[2].len()]);
        b.add(0, reads[0], &vec![b'5'; reads[0].len()]);
        b.add(0, reads[1], &vec![b'5'; reads[1].len()]);
        b.merge(&a);
        assert_eq!(format!("{:?}", b.mates[0]), format!("{:?}", all.mates[0]));
    }
}
