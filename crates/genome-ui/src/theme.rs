//! PJ-Labs-Gestaltung für egui: Schriften, Farben, Maße aus `pj-design`.

use eframe::egui::{
    self, Color32, CornerRadius, FontData, FontDefinitions, FontFamily, FontId, Margin, Shadow,
    Stroke, TextStyle, vec2,
};
use genome_engine::library::Theme;
use pj_design::{DARK, LIGHT, Palette, Rgb};
use std::sync::Arc;

const MEDIUM: &str = "medium";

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

/// Überschriften, Kennungen, Genotypen, Zahlen.
pub fn mono(size: f32) -> FontId {
    FontId::new(size, FontFamily::Monospace)
}

pub fn medium(size: f32) -> FontId {
    FontId::new(size, FontFamily::Name(MEDIUM.into()))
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

pub fn install(ctx: &egui::Context) {
    let mut fonts = FontDefinitions::empty();
    for (name, bytes) in [
        ("mono", pj_design::PLEX_MONO),
        ("medium", pj_design::PLEX_MONO_MEDIUM),
        ("sans", pj_design::PLEX_SANS),
    ] {
        fonts
            .font_data
            .insert(name.into(), Arc::new(FontData::from_static(bytes)));
    }
    // Plex Mono fehlen einzelne Zeichen wie ε; dann springt Plex Sans ein.
    for (family, names) in [
        (FontFamily::Proportional, ["sans", "mono"]),
        (FontFamily::Monospace, ["mono", "sans"]),
        (FontFamily::Name(MEDIUM.into()), ["medium", "sans"]),
    ] {
        fonts
            .families
            .insert(family, names.map(String::from).to_vec());
    }
    ctx.set_fonts(fonts);
    for (theme, p) in [(egui::Theme::Light, &LIGHT), (egui::Theme::Dark, &DARK)] {
        ctx.style_mut_of(theme, |s| style(s, p));
    }
}

fn style(s: &mut egui::Style, p: &Palette) {
    s.text_styles = [
        (TextStyle::Small, sans(12.5)),
        (TextStyle::Body, sans(14.5)),
        (TextStyle::Button, sans(14.5)),
        (TextStyle::Heading, medium(22.0)),
        (TextStyle::Monospace, mono(13.5)),
    ]
    .into();
    let sp = &mut s.spacing;
    sp.item_spacing = vec2(8.0, 8.0);
    sp.button_padding = vec2(14.0, 6.0);
    sp.interact_size = vec2(36.0, pj_design::CONTROL_HEIGHT);
    sp.icon_width = 18.0;
    sp.icon_width_inner = 10.0;
    sp.combo_width = 180.0;
    sp.text_edit_width = 360.0;
    sp.menu_margin = Margin::same(8);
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
    v.extreme_bg_color = color(p.surface);
    v.faint_bg_color = color(p.soft);
    v.hyperlink_color = color(p.accent_text);
    v.warn_fg_color = color(p.warn);
    v.error_fg_color = color(p.error);
    v.weak_text_color = Some(color(p.muted));
    v.selection.bg_fill = color(p.accent).gamma_multiply(0.25);
    v.selection.stroke = Stroke::new(1.5, color(p.accent_text));
    let w = &mut v.widgets;
    for (state, fill, edge) in [
        (&mut w.noninteractive, p.surface, p.line),
        (&mut w.inactive, p.surface, p.line),
        (&mut w.hovered, p.soft, p.muted),
        (&mut w.active, p.soft, p.accent_text),
        (&mut w.open, p.soft, p.muted),
    ] {
        state.bg_fill = color(fill);
        state.weak_bg_fill = color(fill);
        state.bg_stroke = Stroke::new(1.0, color(edge));
        state.fg_stroke = Stroke::new(1.0, color(p.text));
        state.corner_radius = radius;
        state.expansion = 0.0;
    }
}
