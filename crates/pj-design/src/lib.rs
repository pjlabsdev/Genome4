//! pj-design: Farben, Maße und Schriften von PJ Labs, ohne Bindung an eine Oberfläche.
//!
//! Die Werte sind die der Ergebnisseiten (hla-wgs, kir-wgs, lpa-wgs, apoe-wgs): warmes Papier,
//! Gold als einziger Akzent, IBM Plex Mono in 400 und 500. Fließtext steht in IBM Plex Sans.

/// Farbe als Rot, Grün, Blau.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rgb(pub u8, pub u8, pub u8);

const fn hex(v: u32) -> Rgb {
    Rgb((v >> 16) as u8, (v >> 8) as u8, v as u8)
}

impl Rgb {
    /// Relative Leuchtdichte nach WCAG 2.1.
    pub fn luminance(self) -> f64 {
        let c = |v: u8| {
            let s = v as f64 / 255.0;
            if s <= 0.040_45 {
                s / 12.92
            } else {
                ((s + 0.055) / 1.055).powf(2.4)
            }
        };
        0.2126 * c(self.0) + 0.7152 * c(self.1) + 0.0722 * c(self.2)
    }

    /// Kontrast zweier Farben nach WCAG 2.1 (1 bis 21).
    pub fn contrast(self, other: Rgb) -> f64 {
        let (a, b) = (self.luminance(), other.luminance());
        (a.max(b) + 0.05) / (a.min(b) + 0.05)
    }
}

/// Eine Farbwelt. Namen nach Aufgabe, nicht nach Aussehen.
#[derive(Clone, Copy, Debug)]
pub struct Palette {
    /// Hintergrund des Fensters.
    pub paper: Rgb,
    /// Karten und Felder.
    pub surface: Rgb,
    /// Ruhige Fläche: Seitenleiste, Tabellenkopf, ausgewählte Zeile.
    pub soft: Rgb,
    pub line: Rgb,
    pub text: Rgb,
    /// Zweitrangiger Text; auf `paper`, `surface` und `soft` lesbar.
    pub muted: Rgb,
    /// Akzent als Fläche: genau eine wichtigste Handlung je Ansicht.
    pub accent: Rgb,
    /// Text auf `accent`.
    pub on_accent: Rgb,
    /// Akzent als Schrift und Linie.
    pub accent_text: Rgb,
    pub ok: Rgb,
    pub warn: Rgb,
    pub error: Rgb,
    /// Basen A, C, G, T und andere.
    pub bases: [Rgb; 5],
    /// Balkenteile in Diagrammen: eigener Wert, Vergleich, Rest.
    pub series: [Rgb; 3],
}

pub const LIGHT: Palette = Palette {
    paper: hex(0xFAF9F5),
    surface: hex(0xFFFFFF),
    soft: hex(0xF2F0E8),
    line: hex(0xD8D5C7),
    text: hex(0x141413),
    muted: hex(0x66645C),
    accent: hex(0x7A5A16),
    on_accent: hex(0xFFFFFF),
    accent_text: hex(0x7A5A16),
    ok: hex(0x1F7A35),
    warn: hex(0x7D6400),
    error: hex(0xB3261E),
    bases: [
        hex(0x2E7D32),
        hex(0x1F5FBF),
        hex(0x9A6700),
        hex(0xC0362C),
        hex(0x6E6C63),
    ],
    series: [hex(0xA88600), hex(0x8D8A7E), hex(0xCFCBBB)],
};

pub const DARK: Palette = Palette {
    paper: hex(0x1B1A19),
    surface: hex(0x201F1E),
    soft: hex(0x262524),
    line: hex(0x383736),
    text: hex(0xECEBE6),
    muted: hex(0xA8A59C),
    accent: hex(0xD4AE5C),
    on_accent: hex(0x1B1A19),
    accent_text: hex(0xD4AE5C),
    ok: hex(0x30D158),
    warn: hex(0xE3B341),
    error: hex(0xFF8A7A),
    bases: [
        hex(0x7BCB7F),
        hex(0x7FB2FF),
        hex(0xE3B341),
        hex(0xFF8A7A),
        hex(0xA8A59C),
    ],
    series: [hex(0xD4AE5C), hex(0x8D8A7E), hex(0x56534C)],
};

/// Eckenradius von Karten.
pub const RADIUS_CARD: u8 = 14;
/// Eckenradius von Knöpfen und Feldern.
pub const RADIUS_CONTROL: u8 = 8;
/// Höhe einer Aktionsfläche.
pub const CONTROL_HEIGHT: f32 = 36.0;

pub static PLEX_MONO: &[u8] = include_bytes!("../fonts/IBMPlexMono-Regular.ttf");
pub static PLEX_MONO_MEDIUM: &[u8] = include_bytes!("../fonts/IBMPlexMono-Medium.ttf");
pub static PLEX_SANS: &[u8] = include_bytes!("../fonts/IBMPlexSans-Regular.ttf");

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn text_is_readable_everywhere_wcag_aa() {
        for (name, p) in [("hell", LIGHT), ("dunkel", DARK)] {
            for back in [p.paper, p.surface, p.soft] {
                for (what, c) in [
                    ("text", p.text),
                    ("muted", p.muted),
                    ("accent_text", p.accent_text),
                    ("ok", p.ok),
                    ("warn", p.warn),
                    ("error", p.error),
                ] {
                    let k = c.contrast(back);
                    assert!(k >= 4.5, "{name} {what}: {k:.2}");
                }
            }
            assert!(p.on_accent.contrast(p.accent) >= 4.5);
            for b in p.bases {
                assert!(b.contrast(p.surface) >= 4.5);
            }
        }
    }

    #[test]
    fn contrast_of_black_and_white() {
        assert!((hex(0).contrast(hex(0xFFFFFF)) - 21.0).abs() < 1e-9);
    }
}
