//! Bausteine, die in mehreren Ansichten vorkommen.

use crate::theme::{bold, color, mono, palette, sans};
use eframe::egui::{
    self, Align, Color32, CornerRadius, Frame, Layout, Margin, Painter, Pos2, Rect, Response,
    RichText, Sense, Stroke, Ui, accesskit::Role, pos2, vec2,
};
use genome_engine::report::Certainty;
use genome_engine::run::State;

/// Die eine wichtigste Handlung der Ansicht.
pub fn primary(ui: &mut Ui, enabled: bool, text: &str) -> Response {
    let p = palette(ui);
    ui.scope(|ui| {
        let w = &mut ui.visuals_mut().widgets;
        for (s, k) in [
            (&mut w.inactive, 1.0),
            (&mut w.hovered, 0.88),
            (&mut w.active, 0.78),
            (&mut w.noninteractive, 1.0),
        ] {
            s.weak_bg_fill = color(p.accent).gamma_multiply(k);
            s.bg_stroke = Stroke::NONE;
            s.fg_stroke = Stroke::new(1.0, color(p.on_accent));
        }
        ui.add_enabled(enabled, egui::Button::new(text))
    })
    .inner
}

pub fn secondary(ui: &mut Ui, text: &str) -> Response {
    ui.button(text)
}

/// Grund einer Schaltfläche wie in Mindfrei: grau unter dem Zeiger, dunkler beim Drücken und wenn
/// sie eingerastet ist.
pub fn button_ground(ui: &Ui, r: Rect, resp: &Response, on: bool) {
    let p = palette(ui);
    let hot = resp.enabled() && (resp.hovered() || resp.has_focus());
    let fill = match (on || resp.is_pointer_button_down_on(), hot) {
        (true, _) => p.pressed,
        (_, true) => p.soft,
        _ => return,
    };
    ui.painter().rect_filled(
        r,
        CornerRadius::same(pj_design::RADIUS_CONTROL),
        color(fill),
    );
}

/// Unauffällige Handlung als Text in Akzentfarbe.
pub fn text_button(ui: &mut Ui, text: &str) -> Response {
    let c = color(palette(ui).accent_text);
    ui.add(egui::Button::new(RichText::new(text).color(c)).frame(false))
        .on_hover_cursor(egui::CursorIcon::PointingHand)
}

pub fn card<R>(ui: &mut Ui, add: impl FnOnce(&mut Ui) -> R) -> R {
    let p = palette(ui);
    Frame::new()
        .fill(color(p.surface))
        .stroke(Stroke::new(1.0, color(p.line)))
        .corner_radius(CornerRadius::same(pj_design::RADIUS_CARD))
        .inner_margin(Margin::same(14))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            add(ui)
        })
        .inner
}

/// Blatt einer Gruppe von Zeilen, die beim Überfahren bis nah an den Rand reichen.
pub fn group<R>(ui: &mut Ui, add: impl FnOnce(&mut Ui) -> R) -> R {
    let p = palette(ui);
    Frame::new()
        .fill(color(p.surface))
        .stroke(Stroke::new(1.0, color(p.line)))
        .corner_radius(CornerRadius::same(pj_design::RADIUS_CARD))
        .inner_margin(Margin::same(6))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.spacing_mut().item_spacing.y = 2.0;
            add(ui)
        })
        .inner
}

/// Karte über den ganzen übrigen Platz: das Blatt einer Ansicht.
pub fn sheet<R>(ui: &mut Ui, add: impl FnOnce(&mut Ui) -> R) -> R {
    let p = palette(ui);
    let size = ui.available_size();
    Frame::new()
        .fill(color(p.surface))
        .stroke(Stroke::new(1.0, color(p.line)))
        .corner_radius(CornerRadius::same(pj_design::RADIUS_CARD))
        .inner_margin(Margin::symmetric(16, 12))
        .show(ui, |ui| {
            ui.set_min_size(size - vec2(34.0, 26.0));
            add(ui)
        })
        .inner
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tone {
    Info,
    Warn,
    Error,
}

/// Meldungsleiste wie in Word: getönte Fläche, vorn ein Zeichen. Die Bedeutung steht im Text, die Farbe unterstützt nur.
pub fn banner<R>(ui: &mut Ui, tone: Tone, add: impl FnOnce(&mut Ui) -> R) -> R {
    let p = palette(ui);
    let edge = color(match tone {
        Tone::Info => p.accent_text,
        Tone::Warn => p.warn,
        Tone::Error => p.error,
    });
    let r = Frame::new()
        .fill(color(p.surface).lerp_to_gamma(edge, 0.1))
        .stroke(Stroke::new(1.0, color(p.surface).lerp_to_gamma(edge, 0.3)))
        .corner_radius(CornerRadius::same(pj_design::RADIUS_CONTROL))
        .inner_margin(Margin {
            left: 38,
            right: 12,
            top: 9,
            bottom: 9,
        })
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            add(ui)
        });
    let at = r.response.rect.min + vec2(20.0, 19.0);
    let q = ui.painter();
    match tone {
        Tone::Warn => paint_attention(ui, at),
        Tone::Info => {
            q.circle_stroke(at, 7.0, Stroke::new(1.5, edge));
            q.text(at, egui::Align2::CENTER_CENTER, "i", bold(11.0), edge);
        }
        Tone::Error => {
            q.circle_filled(at, 7.5, edge);
            let ink = Stroke::new(1.5, color(p.surface));
            q.line_segment([at - vec2(2.8, 2.8), at + vec2(2.8, 2.8)], ink);
            q.line_segment([at + vec2(2.8, -2.8), at + vec2(-2.8, 2.8)], ink);
        }
    }
    r.inner
}

/// Kopfzeile einer Ansicht: Name, daneben grau eine Erklärung.
pub fn title(ui: &mut Ui, text: &str, note: &str) {
    ui.horizontal(|ui| {
        ui.set_min_height(28.0);
        ui.label(RichText::new(text).font(sans(20.0)));
        ui.add_space(8.0);
        let c = color(palette(ui).muted);
        ui.add(egui::Label::new(RichText::new(note).font(sans(13.0)).color(c)).truncate());
    });
}

pub fn heading(ui: &mut Ui, text: &str) {
    ui.add_space(6.0);
    ui.label(RichText::new(text).font(bold(15.0)));
}

pub fn muted(ui: &mut Ui, text: &str) {
    let c = color(palette(ui).muted);
    ui.add(egui::Label::new(RichText::new(text).color(c)).wrap());
}

pub fn small(ui: &mut Ui, text: &str) {
    let c = color(palette(ui).muted);
    ui.add(egui::Label::new(RichText::new(text).font(sans(12.5)).color(c)).wrap());
}

/// Kennung, Pfad oder Zahl.
pub fn code(ui: &mut Ui, text: &str) {
    ui.add(egui::Label::new(RichText::new(text).font(mono(12.5))).wrap());
}

/// Balken über die ganze Breite.
pub fn progress(ui: &mut Ui, fraction: f32, name: &str) {
    let p = palette(ui);
    let (rect, r) = ui.allocate_exact_size(
        vec2(ui.available_width(), 8.0),
        Sense::focusable_noninteractive(),
    );
    let round = CornerRadius::same(4);
    ui.painter().rect_filled(rect, round, color(p.line));
    let mut done = rect;
    done.set_width(rect.width() * fraction.clamp(0.0, 1.0));
    ui.painter().rect_filled(done, round, color(p.accent));
    let label = format!("{name}: {:.0} %", fraction * 100.0);
    r.widget_info(|| egui::WidgetInfo::labeled(Role::ProgressIndicator, true, &label));
}

fn polar(c: Pos2, r: f32, turn: f32) -> Pos2 {
    let a = (turn - 0.25) * std::f32::consts::TAU;
    pos2(c.x + r * a.cos(), c.y + r * a.sin())
}

pub fn arc(painter: &Painter, c: Pos2, r: f32, from: f32, to: f32, stroke: Stroke) {
    let n = ((to - from).abs() * 32.0).ceil().max(2.0) as usize;
    let points = (0..=n)
        .map(|i| polar(c, r, from + (to - from) * i as f32 / n as f32))
        .collect();
    painter.line(points, stroke);
}

/// Zeichen für den Zustand eines Schritts. Form und Farbe unterscheiden sich, der Text steht
/// daneben.
pub fn state_icon(ui: &mut Ui, state: State) {
    let (rect, _) = ui.allocate_exact_size(vec2(18.0, 18.0), Sense::hover());
    paint_state(ui, rect.center(), state);
}

pub fn paint_state(ui: &Ui, c: Pos2, state: State) {
    let p = palette(ui);
    let q = ui.painter();
    let at = |x: f32, y: f32| pos2(c.x + x, c.y + y);
    let line = |points: &[Pos2], col: Color32| {
        q.line(points.to_vec(), Stroke::new(2.0, col));
    };
    match state {
        State::Waiting | State::Unknown => {
            q.circle_stroke(c, 5.5, Stroke::new(1.5, color(p.line)));
        }
        State::Running => {
            let t = (ui.input(|i| i.time) * 0.8).fract() as f32;
            q.circle_stroke(c, 6.0, Stroke::new(1.5, color(p.line)));
            arc(
                q,
                c,
                6.0,
                t,
                t + 0.3,
                Stroke::new(2.0, color(p.accent_text)),
            );
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(50));
        }
        State::Done => line(&[at(-5.0, 0.5), at(-1.5, 4.0), at(5.5, -4.5)], color(p.ok)),
        State::Failed => {
            line(&[at(-4.0, -4.0), at(4.0, 4.0)], color(p.error));
            line(&[at(-4.0, 4.0), at(4.0, -4.0)], color(p.error));
        }
        State::Skipped => line(&[at(-5.0, 0.0), at(5.0, 0.0)], color(p.muted)),
        State::Cancelled => {
            let r = Rect::from_center_size(c, vec2(9.0, 9.0));
            q.rect_filled(r, CornerRadius::same(1), color(p.muted));
        }
    }
}

/// Warndreieck: fertig, aber nicht alles hat geklappt.
pub fn paint_attention(ui: &Ui, c: Pos2) {
    let p = palette(ui);
    let at = |x: f32, y: f32| pos2(c.x + x, c.y + y);
    let corners = vec![at(0.0, -6.5), at(7.5, 6.0), at(-7.5, 6.0)];
    let ink = color(p.warn);
    let q = ui.painter();
    q.add(egui::Shape::convex_polygon(
        corners,
        ink,
        Stroke::new(1.0, ink),
    ));
    let sign = color(p.surface);
    q.line_segment([at(0.0, -2.8), at(0.0, 1.8)], Stroke::new(1.5, sign));
    q.circle_filled(at(0.0, 4.0), 0.9, sign);
}

/// Sicherheitsring: voll heißt sicher, halb heißt Alternativen vorhanden, gestrichelt heißt offen.
pub fn paint_certainty(ui: &Ui, painter: &Painter, c: Pos2, r: f32, certainty: Certainty) {
    let p = palette(ui);
    let ink = Stroke::new(2.0, color(p.accent_text));
    let base = Stroke::new(2.0, color(p.line));
    match certainty {
        Certainty::Certain => {
            painter.circle_stroke(c, r, ink);
            painter.circle_filled(c, r * 0.4, color(p.accent_text));
        }
        Certainty::Partial => {
            painter.circle_stroke(c, r, base);
            arc(painter, c, r, 0.0, 0.5, ink);
        }
        Certainty::None => {
            for i in 0..6 {
                let a = i as f32 / 6.0;
                arc(painter, c, r, a, a + 0.09, Stroke::new(2.0, color(p.muted)));
            }
        }
        Certainty::Unstated => {
            painter.circle_stroke(c, r, base);
        }
    }
}

pub fn certainty(ui: &mut Ui, level: Certainty, name: &str) {
    let (rect, r) = ui.allocate_exact_size(vec2(20.0, 20.0), Sense::hover());
    paint_certainty(ui, ui.painter(), rect.center(), 6.5, level);
    r.on_hover_text(name);
}

/// Zeile mit Beschriftung links und Inhalt rechts daneben.
pub fn row<R>(ui: &mut Ui, label: &str, add: impl FnOnce(&mut Ui) -> R) -> R {
    ui.horizontal_top(|ui| {
        let c = color(palette(ui).muted);
        ui.allocate_ui_with_layout(vec2(190.0, 20.0), Layout::left_to_right(Align::TOP), |ui| {
            ui.set_width(190.0);
            ui.add(egui::Label::new(RichText::new(label).color(c)).wrap());
        });
        ui.vertical(add).inner
    })
    .inner
}

/// Wie [`row`], auf die Mitte eines Bedienelements ausgerichtet.
pub fn control_row<R>(ui: &mut Ui, label: &str, add: impl FnOnce(&mut Ui) -> R) -> R {
    ui.horizontal(|ui| {
        let c = color(palette(ui).muted);
        let size = vec2(190.0, pj_design::CONTROL_HEIGHT);
        ui.allocate_ui_with_layout(size, Layout::left_to_right(Align::Center), |ui| {
            ui.set_width(size.x);
            ui.colored_label(c, label);
        });
        add(ui)
    })
    .inner
}

/// Textfeld mit Beschriftung darüber, für den Bildschirmleser verbunden.
pub fn field(ui: &mut Ui, label: &str, text: &mut String, hint: &str) -> Response {
    ui.vertical(|ui| {
        ui.spacing_mut().item_spacing.y = 4.0;
        let l = ui.label(label);
        ui.add(
            egui::TextEdit::singleline(text)
                .hint_text(hint)
                .margin(Margin::symmetric(8, 5)),
        )
        .labelled_by(l.id)
    })
    .inner
}

/// Bild auf und ab, Pos1 und Ende rollen den umgebenden Bereich, auch ohne Maus darüber.
pub fn page_keys(ui: &Ui) {
    use eframe::egui::Key;
    if ui.ctx().text_edit_focused() {
        return;
    }
    let page = ui.clip_rect().height() * 0.9;
    let by = ui.input(|i| {
        if !i.modifiers.is_none() {
            return 0.0;
        }
        let keys = [
            (Key::PageUp, page),
            (Key::PageDown, -page),
            (Key::Home, 1e8),
            (Key::End, -1e8),
        ];
        let pressed = keys.into_iter().filter(|(k, _)| i.key_pressed(*k));
        pressed.map(|(_, by)| by).sum()
    });
    if by != 0.0 {
        ui.scroll_with_delta(eframe::egui::vec2(0.0, by));
    }
}
