//! Zahlen, Größen und Zeiten in der Sprache der Oberfläche.

use genome_engine::text::{Lang, text, text_args};
use std::path::Path;

/// Texte der gewählten Sprache.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Tr(pub Lang);

impl Tr {
    pub fn t(self, key: &str) -> String {
        text(self.0, key)
    }

    /// Text mit Zeichenketten.
    pub fn f(self, key: &str, args: &[(&str, &str)]) -> String {
        let a: Vec<_> = args.iter().map(|(k, v)| (*k, (*v).into())).collect();
        text_args(self.0, key, &a)
    }

    /// Text mit einer Anzahl, die über Einzahl und Mehrzahl entscheidet.
    pub fn n(self, key: &str, n: usize) -> String {
        text_args(self.0, key, &[("n", n.into())])
    }

    pub fn number(self, v: f64, digits: usize) -> String {
        let s = format!("{v:.digits$}");
        match self.0 {
            Lang::En => s,
            Lang::De => s.replace('.', ","),
        }
    }

    pub fn bytes(self, n: u64) -> String {
        let (v, unit) = match n {
            0..1_000 => return format!("{n} B"),
            1_000..1_000_000 => (n as f64 / 1e3, "kB"),
            1_000_000..1_000_000_000 => (n as f64 / 1e6, "MB"),
            1_000_000_000..1_000_000_000_000 => (n as f64 / 1e9, "GB"),
            _ => (n as f64 / 1e12, "TB"),
        };
        format!("{} {unit}", self.number(v, if v < 100.0 { 1 } else { 0 }))
    }

    /// `3 h 05 min`, `12 min`, `40 s`.
    pub fn duration(self, seconds: f64) -> String {
        if (0.0..9.95).contains(&seconds) && seconds.fract() != 0.0 {
            return format!("{} s", self.number(seconds, 1));
        }
        let s = seconds.max(0.0).round() as u64;
        match s {
            0..60 => format!("{s} s"),
            60..3600 => format!("{} min", s / 60),
            _ => format!("{} h {:02} min", s / 3600, s % 3600 / 60),
        }
    }
}

/// Pfad für die Anzeige, lange in der Mitte gekürzt: Anfang und Dateiname bleiben lesbar.
pub fn short_path(path: &Path, max: usize) -> String {
    let s = path.display().to_string();
    let n = s.chars().count();
    if n <= max {
        return s;
    }
    let head = max / 3;
    let tail = max - head - 3;
    let a: String = s.chars().take(head).collect();
    let b: String = s.chars().skip(n - tail).collect();
    format!("{a}...{b}")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_and_times() {
        let (en, de) = (Tr(Lang::En), Tr(Lang::De));
        assert_eq!(en.bytes(306_798_180), "307 MB");
        assert_eq!(de.bytes(1_234_567_890), "1,2 GB");
        assert_eq!(en.duration(11_100.0), "3 h 05 min");
        assert_eq!(en.duration(59.4), "59 s");
        assert_eq!(de.duration(0.3), "0,3 s");
        assert_eq!(short_path(Path::new("abcdefghijklmnop"), 10), "abc...mnop");
        assert_eq!(short_path(Path::new("äöüß"), 10), "äöüß");
    }
}
