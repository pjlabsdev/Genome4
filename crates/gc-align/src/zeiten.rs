//! Zeitmessung je Paarart für die Forschung am Tempo (`GC_ZEITEN=1`). Ohne Schalter kostet sie
//! nichts und ändert nie ein Ergebnis. Arten: 0 = beide Reads über Schnell- oder Strobeweg,
//! 1 = einer über den vollen Weg, 2 = beide über den vollen Weg.

use std::sync::atomic::{AtomicU64, Ordering};

pub fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("GC_ZEITEN").is_ok_and(|v| v == "1"))
}

#[allow(clippy::declare_interior_mutable_const)] // nur als Anfangswert der Felder unten
const Z: AtomicU64 = AtomicU64::new(0);
/// Nanosekunden und Anzahl: schneller Versuch je Read, voller Weg je Read.
pub static QUICK: [AtomicU64; 2] = [Z, Z];
pub static FULL: [AtomicU64; 2] = [Z, Z];
/// Voller Weg für Reads, die wegen Fehlern (nicht Wiederholungen) aus dem Strobeweg fielen.
pub static FULL_ERR: [AtomicU64; 2] = [Z, Z];
/// Je Paarart: Nanosekunden und Zahl der Fenster der Partnersuche.
pub static RESCUE: [[AtomicU64; 2]; 3] = [[Z, Z], [Z, Z], [Z, Z]];
/// Je Paarart: Nanosekunden und Zahl der Paare für Paarbewertung und Zeilen.
pub static LINES: [[AtomicU64; 2]; 3] = [[Z, Z], [Z, Z], [Z, Z]];
/// Fehler-Reads im vollen Weg: Zeit der Seed-Suche, Zahl der zu ortenden Fundstellen, Zahl der Seeds.
pub static ERR_SEED: [AtomicU64; 2] = [Z, Z];
pub static ERR_SEED_N: AtomicU64 = AtomicU64::new(0);
/// Versuch Partner zuerst: versucht, genommen (immer gezählt).
pub static PARTNER_FIRST: [AtomicU64; 2] = [Z, Z];
/// Lokale Ausrichtung im Strobeweg: Nanosekunden, Anzahl.
pub static STROBE_LOCAL: [AtomicU64; 2] = [Z, Z];
/// Voller Weg in Stufen: Orten (ns, Fundstellen), Ketten (ns, Ketten), Verlängern (ns, Bereiche).
pub static STAGE: [[AtomicU64; 2]; 3] = [[Z, Z], [Z, Z], [Z, Z]];
/// Strobe-Saat: Seeds aus Strobes, erste Bereiche, Nachsuche mit Orten, zweite Bereiche;
/// in Gruppen (`GC_STROBE_SAAT=3`) dazu 4 = SMEM-Suche (ns, Treffer), 5 = Orten (ns, Fundstellen).
pub static SAAT: [[AtomicU64; 2]; 6] = [[Z, Z], [Z, Z], [Z, Z], [Z, Z], [Z, Z], [Z, Z]];
/// Strobeweg in Stufen (ns): Randstrobes, Abfragen, Gruppen, Kandidaten (mit lokal), Abschluss.
pub static STROBE_STAGE: [AtomicU64; 5] = [Z, Z, Z, Z, Z];

/// Stoppuhr für die Stufen des Strobewegs: `lap(k)` rechnet die Zeit seit dem letzten Aufruf
/// der Stufe `k` zu; beim Verlassen geht der Rest an die zuletzt genannte Stufe.
pub struct Laps {
    t: Option<std::time::Instant>,
    last: usize,
}

impl Laps {
    pub fn new() -> Self {
        Laps {
            t: on().then(std::time::Instant::now),
            last: 0,
        }
    }

    pub fn lap(&mut self, k: usize) {
        if let Some(t) = self.t {
            STROBE_STAGE[k].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
            self.t = Some(std::time::Instant::now());
        }
        self.last = k;
    }
}

impl Default for Laps {
    fn default() -> Self {
        Self::new()
    }
}

impl Drop for Laps {
    fn drop(&mut self) {
        let k = (self.last + 1).min(4);
        self.lap(k);
    }
}

/// Schranke der Partnersuche: nicht bewiesen, bewiesen (Fenster ohne Ausrichtung).
pub static RESCUE_BOUND: [AtomicU64; 3] = [Z, Z, Z];
pub static HITS: [AtomicU64; 10] = [Z, Z, Z, Z, Z, Z, Z, Z, Z, Z];
/// Paare je Art.
pub static PAIRS: [AtomicU64; 3] = [Z, Z, Z];

pub fn add(c: &[AtomicU64; 2], ns: u64, n: u64) {
    c[0].fetch_add(ns, Ordering::Relaxed);
    c[1].fetch_add(n, Ordering::Relaxed);
}

/// Für das Protokoll: Name, Wert.
pub fn counts() -> Vec<(String, u64)> {
    let g = |a: &AtomicU64| a.load(Ordering::Relaxed);
    let mut v = vec![
        ("schnell_ns".into(), g(&QUICK[0])),
        ("schnell_reads".into(), g(&QUICK[1])),
        ("voll_ns".into(), g(&FULL[0])),
        ("voll_reads".into(), g(&FULL[1])),
        ("voll_fehler_ns".into(), g(&FULL_ERR[0])),
        ("voll_fehler_reads".into(), g(&FULL_ERR[1])),
        ("voll_fehler_seedsuche_ns".into(), g(&ERR_SEED[0])),
        ("voll_fehler_fundstellen".into(), g(&ERR_SEED[1])),
        ("voll_fehler_seeds".into(), g(&ERR_SEED_N)),
        ("strobe_lokal_ns".into(), g(&STROBE_LOCAL[0])),
        ("strobe_lokal".into(), g(&STROBE_LOCAL[1])),
        ("voll_orten_ns".into(), g(&STAGE[0][0])),
        ("voll_orten_fundstellen".into(), g(&STAGE[0][1])),
        ("voll_ketten_ns".into(), g(&STAGE[1][0])),
        ("voll_ketten".into(), g(&STAGE[1][1])),
        ("voll_verlaengern_ns".into(), g(&STAGE[2][0])),
        ("voll_bereiche".into(), g(&STAGE[2][1])),
        ("partner_zuerst_versucht".into(), g(&PARTNER_FIRST[0])),
        ("partner_zuerst_genommen".into(), g(&PARTNER_FIRST[1])),
    ];
    v.push(("partner_schranke_offen".into(), g(&RESCUE_BOUND[0])));
    v.push(("partner_schranke_bewiesen".into(), g(&RESCUE_BOUND[1])));
    v.push((
        "partner_ausgerichtet_ohne_bereich".into(),
        g(&RESCUE_BOUND[2]),
    ));
    for (k, c) in STROBE_STAGE.iter().enumerate() {
        v.push((format!("strobe_stufe_{k}_ns"), g(c)));
    }
    for (k, c) in HITS.iter().enumerate() {
        v.push((format!("treffer_{k}"), g(c)));
    }
    for (k, c) in SAAT.iter().enumerate() {
        v.push((format!("saat_{k}_ns"), g(&c[0])));
        v.push((format!("saat_{k}"), g(&c[1])));
    }
    for k in 0..3 {
        v.push((format!("paare_{k}"), g(&PAIRS[k])));
        v.push((format!("partnersuche_{k}_ns"), g(&RESCUE[k][0])));
        v.push((format!("partnersuche_{k}_fenster"), g(&RESCUE[k][1])));
        v.push((format!("zeilen_{k}_ns"), g(&LINES[k][0])));
    }
    v
}
