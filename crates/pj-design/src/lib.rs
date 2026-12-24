//! pj-design: Farben, Maße und Schriften der PJ-Labs-Programme, ohne Bindung an eine Oberfläche.
//!
//! Die Werte sind die von Mindfrei (`Tok` in `ribbon.rs`), damit beide Programme gleich aussehen:
//! graues Fenster, weiße Karten, Türkis als einziger Akzent, Fira Sans. Genotypen, Stellen und
//! Basen stehen in Fira Code, weil sie untereinander passen müssen.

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
    /// Fenster: Titelleiste, Register, Statusleiste, Grund der Arbeitsfläche.
    pub paper: Rgb,
    /// Karten: Menüband, Seitenleiste, Inhalt.
    pub surface: Rgb,
    /// Fläche unter dem Zeiger, Hinweise.
    pub soft: Rgb,
    /// Gedrückt oder eingerastet.
    pub pressed: Rgb,
    /// Rand von Karten.
    pub line: Rgb,
    /// Rand von Feldern und Knöpfen.
    pub field_line: Rgb,
    /// Grund von Feldern.
    pub field: Rgb,
    pub text: Rgb,
    /// Zweitrangiger Text; auf `paper`, `surface` und `soft` lesbar.
    pub muted: Rgb,
    /// Was gerade nicht geht.
    pub disabled: Rgb,
    /// Akzent als Fläche: genau eine wichtigste Handlung je Ansicht.
    pub accent: Rgb,
    /// Ausgewählte Zeile, eingeschalteter Umschalter.
    pub accent_soft: Rgb,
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
    /// Farbstreifen der Spalten, wie die Hauptäste in Mindfrei. Nur Schmuck, ohne Bedeutung.
    pub branches: [Rgb; 6],
}

pub const LIGHT: Palette = Palette {
    paper: hex(0xF3F3F3),
    surface: hex(0xFFFFFF),
    soft: hex(0xEBEBEB),
    pressed: hex(0xDDDDDD),
    line: hex(0xE3E3E3),
    field_line: hex(0xD1D1D1),
    field: hex(0xFFFFFF),
    text: hex(0x242424),
    muted: hex(0x616161),
    disabled: hex(0xB0B0B0),
    accent: hex(0x00838A),
    accent_soft: hex(0xDDF4F3),
    on_accent: hex(0xFFFFFF),
    accent_text: hex(0x006F75),
    ok: hex(0x1F7038),
    warn: hex(0x8A5200),
    error: hex(0xB3261B),
    bases: [
        hex(0x2E7D32),
        hex(0x1F5FBF),
        hex(0x9A6700),
        hex(0xC0362C),
        hex(0x6E6C63),
    ],
    series: [hex(0x00838A), hex(0x8C8C8C), hex(0xCFCFCF)],
    branches: [
        hex(0xC8453C),
        hex(0x2F6DB5),
        hex(0x2E8F6A),
        hex(0x8B5CC4),
        hex(0xD08A1E),
        hex(0x00838A),
    ],
};

pub const DARK: Palette = Palette {
    paper: hex(0x292929),
    surface: hex(0x333333),
    soft: hex(0x424242),
    pressed: hex(0x4D4D4D),
    line: hex(0x404040),
    field_line: hex(0x505050),
    field: hex(0x1F1F1F),
    text: hex(0xEEEEEE),
    muted: hex(0xB4B4B4),
    disabled: hex(0x707070),
    accent: hex(0x4FD1C5),
    accent_soft: hex(0x1D3D3B),
    on_accent: hex(0x062523),
    accent_text: hex(0x4FD1C5),
    ok: hex(0x5FD08A),
    warn: hex(0xFCE100),
    error: hex(0xFF99A4),
    bases: [
        hex(0x7BCB7F),
        hex(0x7FB2FF),
        hex(0xE3B341),
        hex(0xFF8A7A),
        hex(0xA8A8A8),
    ],
    series: [hex(0x4FD1C5), hex(0x9A9A9A), hex(0x5C5C5C)],
    branches: [
        hex(0xFF7066),
        hex(0x5B9BF0),
        hex(0x4FC08D),
        hex(0xB48AEA),
        hex(0xF2B765),
        hex(0x4FD1C5),
    ],
};

/// Eckenradius von Karten.
pub const RADIUS_CARD: u8 = 10;
/// Eckenradius von Knöpfen und Feldern.
pub const RADIUS_CONTROL: u8 = 5;
/// Höhe eines Knopfs oder Felds.
pub const CONTROL_HEIGHT: f32 = 28.0;

pub static SANS: &[u8] = include_bytes!("../fonts/FiraSans-Regular.ttf");
pub static SANS_BOLD: &[u8] = include_bytes!("../fonts/FiraSans-SemiBold.ttf");
pub static CODE: &[u8] = include_bytes!("../fonts/FiraCode-Regular.ttf");

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn text_is_readable_everywhere_wcag_aa() {
        for (name, p) in [("hell", LIGHT), ("dunkel", DARK)] {
            for back in [p.paper, p.surface, p.soft, p.accent_soft] {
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
