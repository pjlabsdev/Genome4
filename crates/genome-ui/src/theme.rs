//! Gestaltung wie Mindfrei für egui: Schriften, Farben, Maße aus `pj-design`.

use eframe::egui::{
    self, Color32, CornerRadius, FontData, FontDefinitions, FontFamily, FontId, Margin, Shadow,
    Stroke, TextStyle, vec2,
};
use genome_engine::library::Theme;
use pj_design::{DARK, LIGHT, Palette, Rgb};
use std::sync::Arc;

const BOLD: &str = "bold";

pub fn color(c: Rgb) -> Color32 {
    Color32::from_rgb(c.0, c.1, c.2)
}

/// Die Farbwelt, in der gerade gezeichnet wird.
pub fn palette(ui: &egui::Ui) -> &'static Palette {
    if ui.visuals().dark_mode {
        &DARK
    } else {
        &LIGHT
    }
}

/// Genotypen, Stellen, Basen, Pfade.
pub fn mono(size: f32) -> FontId {
    FontId::new(size, FontFamily::Monospace)
}

/// Überschriften und Namen.
pub fn bold(size: f32) -> FontId {
    FontId::new(size, FontFamily::Name(BOLD.into()))
}

/// Fließtext.
pub fn sans(size: f32) -> FontId {
    FontId::new(size, FontFamily::Proportional)
}

pub fn choose(ctx: &egui::Context, theme: Theme) {
    ctx.set_theme(match theme {
        Theme::System => egui::ThemePreference::System,
        Theme::Light => egui::ThemePreference::Light,
        Theme::Dark => egui::ThemePreference::Dark,
    });
}

/// Normaler und halbfetter Schnitt der Systemschrift.
fn system(f: gc_sys::UiFont) -> (FontData, FontData) {
    use egui::epaint::text::{Tag, VariationCoords};
    let regular = FontData::from_owned(f.regular);
    if let Some(b) = f.bold {
        return (regular, FontData::from_owned(b));
    }
    // Eine variable Schrift (San Francisco): Gewicht einstellen und die Form für kleinen Text
    // nehmen, sonst gilt die eng gesetzte für Überschriften.
    let small = regular
        .variation_axes()
        .iter()
        .find(|a| a.tag == Tag::new(b"opsz"))
        .map(|a| a.range.min);
    let weight = |w: f32| egui::FontTweak {
        coords: VariationCoords::new(
            std::iter::once((*b"wght", w)).chain(small.map(|s| (*b"opsz", s))),
        ),
        ..Default::default()
    };
    (
        regular.clone().tweak(weight(400.0)),
        regular.tweak(weight(600.0)),
    )
}

pub fn install(ctx: &egui::Context, system_font: bool) {
    let mut fonts = FontDefinitions::empty();
    let mut add = |name: &str, data: FontData| {
        fonts.font_data.insert(name.into(), Arc::new(data));
    };
    add("sans", FontData::from_static(pj_design::SANS));
    add("bold", FontData::from_static(pj_design::SANS_BOLD));
    add("code", FontData::from_static(pj_design::CODE));
    let mut sans = vec!["sans"];
    let mut bold = vec!["bold"];
    // Wie in Mindfrei: die Schrift des Systems, wo es eine eigene hat (macOS, Windows). Fira
    // Sans bleibt dahinter für Zeichen, die ihr fehlen.
    if system_font && let Some(f) = gc_sys::ui_font() {
        let (a, b) = system(f);
        add("system", a);
        add("system-bold", b);
        sans.insert(0, "system");
        bold.insert(0, "system-bold");
    }
    for (family, names) in [
        (FontFamily::Proportional, sans),
        // Fira Code fehlen einzelne Zeichen wie ε; dann springt Fira Sans ein.
        (FontFamily::Monospace, vec!["code", "sans"]),
        (FontFamily::Name(BOLD.into()), bold),
    ] {
        fonts
            .families
            .insert(family, names.into_iter().map(String::from).collect());
    }
    ctx.set_fonts(fonts);
    for (theme, p) in [(egui::Theme::Light, &LIGHT), (egui::Theme::Dark, &DARK)] {
        ctx.style_mut_of(theme, |s| style(s, p));
    }
}

fn style(s: &mut egui::Style, p: &Palette) {
    s.text_styles = [
        (TextStyle::Small, sans(12.0)),
        (TextStyle::Body, sans(13.5)),
        (TextStyle::Button, sans(13.5)),
        (TextStyle::Heading, bold(20.0)),
        (TextStyle::Monospace, mono(12.5)),
    ]
    .into();
    let sp = &mut s.spacing;
    sp.item_spacing = vec2(8.0, 6.0);
    sp.button_padding = vec2(11.0, 4.0);
    sp.interact_size = vec2(28.0, pj_design::CONTROL_HEIGHT);
    sp.icon_width = 16.0;
    sp.icon_width_inner = 10.0;
    sp.combo_width = 180.0;
    sp.text_edit_width = 360.0;
    sp.menu_margin = Margin::same(6);
    sp.window_margin = Margin::same(20);
    s.interaction.tooltip_delay = 0.4;

    let radius = CornerRadius::same(pj_design::RADIUS_CONTROL);
    let line = Stroke::new(1.0, color(p.line));
    let v = &mut s.visuals;
    v.panel_fill = color(p.paper);
    v.window_fill = color(p.surface);
    v.window_stroke = line;
    v.window_corner_radius = CornerRadius::same(pj_design::RADIUS_CARD);
    v.menu_corner_radius = radius;
    v.window_shadow = Shadow {
        offset: [0, 8],
        blur: 32,
        spread: 0,
        color: Color32::from_black_alpha(50),
    };
    v.popup_shadow = Shadow {
        offset: [0, 4],
        blur: 16,
        spread: 0,
        color: Color32::from_black_alpha(36),
    };
    v.extreme_bg_color = color(p.field);
    v.faint_bg_color = color(p.soft);
    v.hyperlink_color = color(p.accent_text);
    v.warn_fg_color = color(p.warn);
    v.error_fg_color = color(p.error);
    v.weak_text_color = Some(color(p.muted));
    v.selection.bg_fill = color(p.accent_soft);
    v.selection.stroke = Stroke::new(1.0, color(p.accent_text));
    // Wie in Word: Schreibmarke in Textfarbe, eingerückter Text ohne Linie davor.
    v.text_cursor.stroke.color = color(p.text);
    v.indent_has_left_vline = false;
    let w = &mut v.widgets;
    for (state, fill, edge) in [
        (&mut w.noninteractive, p.surface, p.line),
        (&mut w.inactive, p.surface, p.field_line),
        (&mut w.hovered, p.soft, p.field_line),
        (&mut w.active, p.pressed, p.accent_text),
        (&mut w.open, p.pressed, p.field_line),
    ] {
        state.bg_fill = color(fill);
        state.weak_bg_fill = color(fill);
        state.bg_stroke = Stroke::new(1.0, color(edge));
        state.fg_stroke = Stroke::new(1.0, color(p.text));
        state.corner_radius = radius;
        state.expansion = 0.0;
    }
}
