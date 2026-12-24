//! Versuch Paralog-Karte (`GC_PARALOG_KARTE=Datei`): vorab berechnete Bereiche der Referenz mit
//! mehr als fünf fast gleichen Kopien. Im Versuch `GC_STROBE_NAH_NEHMEN=2` geht ein Read mit nahem
//! Zweitem dort den vollen Weg, weil der Strobeweg nicht alle Kopien sieht.
//!
//! Dateiformat: je Zeile `contig<TAB>anfang<TAB>ende` (0-basiert, halboffen).

use gc_index::FmIndex;
use std::sync::OnceLock;

const SHIFT: u32 = 6;

struct Karte {
    bits: Vec<u64>,
}

static KARTE: OnceLock<Option<Karte>> = OnceLock::new();
static NAH: OnceLock<Option<Karte>> = OnceLock::new();

fn load(index: &FmIndex, var: &str) -> Option<Karte> {
    let path = std::env::var(var).ok()?;
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{var} {path}: {e}"));
    let reference = index.reference();
    let by_name: std::collections::HashMap<&str, u64> = reference
        .contigs
        .iter()
        .map(|c| (c.name.as_str(), c.offset))
        .collect();
    let bins = (reference.len() >> SHIFT) as usize + 1;
    let mut bits = vec![0u64; bins.div_ceil(64)];
    for line in text.lines() {
        let mut f = line.split('\t');
        let (Some(c), Some(b), Some(e)) = (f.next(), f.next(), f.next()) else {
            continue;
        };
        let (Some(&off), Ok(b), Ok(e)) = (by_name.get(c), b.parse::<u64>(), e.parse::<u64>())
        else {
            continue;
        };
        for bin in ((off + b) >> SHIFT)..=((off + e.max(b + 1) - 1) >> SHIFT) {
            let bin = bin as usize;
            if bin < bins {
                bits[bin / 64] |= 1 << (bin % 64);
            }
        }
    }
    Some(Karte { bits })
}

/// Ist der Versuch an?
pub fn on() -> bool {
    std::env::var_os("GC_PARALOG_KARTE").is_some()
}

/// Liegt der Textbereich `rb..re` (beide Stränge) in einem Bereich mit vielen Kopien?
pub fn many_copies(index: &FmIndex, rb: u64, re: u64) -> bool {
    lookup(&KARTE, "GC_PARALOG_KARTE", index, rb, re)
}

/// Versuch `GC_NACHSUCHE_KARTE=Datei`: Bereiche mit naher Kopie (gleiches Dateiformat). Dort
/// gilt bei `GC_NACHSUCHE_AB` über 1,5 weiter die Nachsuche wie in bwa.
pub fn near_on() -> bool {
    std::env::var_os("GC_NACHSUCHE_KARTE").is_some()
}

/// Liegt der Textbereich `rb..re` in einem Bereich mit naher Kopie?
pub fn near_copy(index: &FmIndex, rb: u64, re: u64) -> bool {
    lookup(&NAH, "GC_NACHSUCHE_KARTE", index, rb, re)
}

fn lookup(cell: &OnceLock<Option<Karte>>, var: &str, index: &FmIndex, rb: u64, re: u64) -> bool {
    let Some(k) = cell.get_or_init(|| load(index, var)) else {
        return false;
    };
    let l = index.reference().len();
    let (b, e) = if rb >= l {
        (2 * l - re, 2 * l - rb)
    } else {
        (rb, re)
    };
    (b >> SHIFT..=(e.max(b + 1) - 1) >> SHIFT).any(|bin| {
        let bin = bin as usize;
        k.bits
            .get(bin / 64)
            .is_some_and(|w| w >> (bin % 64) & 1 == 1)
    })
}
