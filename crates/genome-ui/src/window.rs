//! Fensterrahmen wie in Mindfrei: Titelleiste mit Schnellzugriff, eigene Fensterknöpfe unter
//! Windows und Linux, Statusleiste mit den Proben als Reiter.

use crate::actions::Cmd;
use crate::app::{App, FilePage, paint_sample, status_text};
use crate::icons::{self, Icon};
use crate::sample::{Tab, overall};
use crate::theme::{bold, color, palette, sans};
use crate::widgets as w;
use eframe::egui::{
    self, Align, Color32, Context, CursorIcon, Frame, Label, Layout, Margin, Pos2, Rect, Response,
    RichText, ScrollArea, Sense, Slider, Stroke, StrokeKind, Ui, ViewportBuilder, ViewportCommand,
    accesskit::Role, pos2, vec2, viewport::ResizeDirection,
};

const MAC: bool = cfg!(target_os = "macos");
const TITLE: f32 = if MAC { 38.0 } else { 40.0 };
/// Platz der Fensterknöpfe von macOS samt Abstand.
const MAC_BUTTONS: f32 = 92.0;
const EDGE: f32 = 10.0;
const CONTROL: f32 = 46.0;
const STATUS: f32 = 28.0;
const BUTTON: egui::Vec2 = vec2(32.0, 30.0);

/// Eigene Titelleiste: macOS zeichnet seine Knöpfe hinein, sonst zeichnet sie die App.
pub fn viewport(b: ViewportBuilder) -> ViewportBuilder {
    if MAC {
        b.with_fullsize_content_view(true)
            .with_titlebar_shown(false)
            .with_title_shown(false)
    } else {
        b.with_decorations(false)
    }
}

fn state(ctx: &Context) -> (bool, bool) {
    ctx.input(|i| {
        let v = i.viewport();
        (v.maximized.unwrap_or(false), v.fullscreen.unwrap_or(false))
    })
}

pub(crate) fn title_bar(app: &mut App, root: &mut Ui) {
    let p = palette(root);
    let tr = app.tr();
    let mut run = None;
    if MAC {
        gc_sys::center_window_buttons(f64::from(TITLE * root.ctx().zoom_factor()));
    }
    egui::Panel::top("titelleiste")
        .exact_size(TITLE)
        .resizable(false)
        .show_separator_line(false)
        .frame(Frame::new().fill(color(p.paper)))
        .show(root, |ui| {
            let ctx = ui.ctx().clone();
            let rect = ui.max_rect();
            let id = ui.scope_id().with("ziehen");
            let ground = ui.interact(rect, id, Sense::click_and_drag() - Sense::FOCUSABLE);
            let (maximized, full) = state(&ctx);
            if ground.drag_started() {
                ctx.send_viewport_cmd(ViewportCommand::StartDrag);
            }
            if ground.double_clicked() {
                ctx.send_viewport_cmd(ViewportCommand::Maximized(!maximized));
            }
            let (left, right) = match (full, MAC) {
                (true, _) => (EDGE, EDGE),
                (_, true) => (MAC_BUTTONS, EDGE),
                _ => (EDGE, 3.0 * CONTROL + EDGE),
            };
            ui.horizontal_centered(|ui| {
                ui.spacing_mut().item_spacing.x = 3.0;
                ui.add_space(left);
                for c in [
                    Cmd::File(FilePage::Start),
                    Cmd::File(FilePage::New),
                    Cmd::OpenFolder,
                    Cmd::Previous,
                    Cmd::Next,
                ] {
                    if icon_button(app, ui, c, &tr.t(c.label())).clicked() {
                        run = Some(c);
                    }
                }
                let left_end = ui.min_rect().right();
                let right_start = ui
                    .with_layout(Layout::right_to_left(Align::Center), |ui| {
                        ui.add_space(right);
                        if icon_button(app, ui, Cmd::Find, &tr.t("cmd-everything")).clicked() {
                            run = Some(Cmd::Find);
                        }
                        // Die eine Handlung, die gerade am meisten weiterhilft.
                        let next = [Cmd::Stop, Cmd::Report, Cmd::Start]
                            .into_iter()
                            .find(|c| app.gate(*c).is_ok());
                        if let Some(c) = next {
                            let r = pill(ui, c.icon(), &tr.t(app.label_of(c)));
                            if r.on_hover_text(app.tip(&ctx, c)).clicked() {
                                run = Some(c);
                            }
                        }
                        if icon_button(app, ui, Cmd::Theme, &tr.t(Cmd::Theme.label())).clicked() {
                            run = Some(Cmd::Theme);
                        }
                        ui.min_rect().left()
                    })
                    .inner;
                let name = app.current().map_or_else(
                    || "Genome 4".to_string(),
                    |s| format!("{} · Genome 4", s.name),
                );
                title(ui, rect.center(), left_end, right_start, &name);
            });
        });
    if let Some(c) = run {
        app.run(root.ctx(), c);
    }
    if !MAC {
        window_buttons(app, root.ctx());
        resize(root.ctx());
    }
}

/// Mittig im Fenster, solange Platz ist, sonst mittig in der Lücke.
fn title(ui: &Ui, center: Pos2, left: f32, right: f32, text: &str) {
    let ink = ui.visuals().text_color();
    let gap = right - left - 24.0;
    let mut job = egui::text::LayoutJob::simple_singleline(text.into(), bold(14.0), ink);
    job.wrap = egui::text::TextWrapping::truncate_at_width(gap.max(0.0));
    let g = ui.painter().layout_job(job);
    let half = g.size().x / 2.0;
    let free = center.x - half > left + 12.0 && center.x + half < right - 12.0;
    let x = if free { center.x } else { (left + right) / 2.0 };
    if gap > 40.0 {
        let at = pos2(x - half, center.y - g.size().y / 2.0);
        ui.painter().galley(at, g, ink);
    }
}

fn icon_button(app: &App, ui: &mut Ui, c: Cmd, name: &str) -> Response {
    let p = palette(ui);
    let enabled = app.gate(c).is_ok();
    let (r, resp) = ui
        .add_enabled_ui(enabled, |ui| ui.allocate_exact_size(BUTTON, Sense::click()))
        .inner;
    resp.widget_info(|| egui::WidgetInfo::labeled(Role::Button, enabled, name));
    w::button_ground(ui, r, &resp, false);
    let ink = color(if enabled { p.muted } else { p.disabled });
    let icon = match c {
        Cmd::Theme if ui.visuals().dark_mode => Icon::Light,
        c => c.icon(),
    };
    icons::paint(ui.painter(), r.center(), 20.0, icon, ink, true);
    let tip = app.tip(ui.ctx(), c);
    resp.on_hover_text(&tip).on_disabled_hover_text(tip)
}

/// Gefüllter Knopf mit runden Enden in der Akzentfarbe.
fn pill(ui: &mut Ui, icon: Icon, text: &str) -> Response {
    let p = palette(ui);
    let ink = color(p.on_accent);
    let g = ui.painter().layout_no_wrap(text.into(), sans(13.5), ink);
    let (r, resp) = ui.allocate_exact_size(vec2(g.size().x + 44.0, 30.0), Sense::click());
    resp.widget_info(|| egui::WidgetInfo::labeled(Role::Button, true, text));
    let body = r.shrink2(vec2(0.0, 2.0));
    let q = ui.painter();
    q.rect_filled(body, body.height() / 2.0, color(p.accent));
    if resp.hovered() || resp.has_focus() {
        q.rect_filled(body, body.height() / 2.0, ink.gamma_multiply(0.12));
    }
    icons::paint(q, r.left_center() + vec2(18.0, 0.0), 20.0, icon, ink, true);
    let at = r.left_center() + vec2(32.0, -g.size().y / 2.0);
    q.galley(at, g, ink);
    ui.add_space(4.0);
    resp
}

fn window_buttons(app: &App, ctx: &Context) {
    let (maximized, full) = state(ctx);
    if full {
        return;
    }
    let tr = app.tr();
    let screen = ctx.content_rect();
    let area = egui::Area::new(egui::Id::unique("fensterknöpfe"))
        .order(egui::Order::Foreground)
        .fixed_pos(pos2(screen.right() - 3.0 * CONTROL, screen.top()));
    area.show(ctx, |ui| {
        ui.spacing_mut().item_spacing = vec2(0.0, 0.0);
        ui.horizontal(|ui| {
            for i in 0..3 {
                let p = palette(ui);
                let (r, resp) = ui.allocate_exact_size(vec2(CONTROL, TITLE), Sense::click());
                let name = tr.t(match i {
                    0 => "window-minimize",
                    1 if maximized => "window-restore",
                    1 => "window-maximize",
                    _ => "window-close",
                });
                resp.widget_info(|| egui::WidgetInfo::labeled(Role::Button, true, &name));
                let hot = resp.hovered();
                let mut ink = color(p.text);
                if hot {
                    let mut ground = color(p.soft);
                    if i == 2 {
                        ground = Color32::from_rgb(0xC4, 0x2B, 0x1C);
                        ink = Color32::WHITE;
                    }
                    ui.painter().rect_filled(r, 0, ground);
                }
                let (m, s) = (r.center(), Stroke::new(1.0, ink));
                let q = ui.painter();
                match i {
                    0 => {
                        q.hline(m.x - 5.0..=m.x + 5.0, m.y, s);
                    }
                    1 if maximized => {
                        let front = Rect::from_min_size(m - vec2(5.0, 3.0), vec2(8.0, 8.0));
                        q.rect_stroke(front, 0, s, StrokeKind::Inside);
                        q.hline(m.x - 3.0..=m.x + 5.0, m.y - 5.0, s);
                        q.vline(m.x + 5.0, m.y - 5.0..=m.y + 3.0, s);
                    }
                    1 => {
                        let b = Rect::from_center_size(m, vec2(10.0, 10.0));
                        q.rect_stroke(b, 0, s, StrokeKind::Inside);
                    }
                    _ => {
                        q.line_segment([m - vec2(5.0, 5.0), m + vec2(5.0, 5.0)], s);
                        q.line_segment([m + vec2(5.0, -5.0), m - vec2(5.0, -5.0)], s);
                    }
                }
                if resp.on_hover_text(name).clicked() {
                    ctx.send_viewport_cmd(match i {
                        0 => ViewportCommand::Minimized(true),
                        1 => ViewportCommand::Maximized(!maximized),
                        _ => ViewportCommand::Close,
                    });
                }
            }
        });
    });
}

/// Größe ändern am Rand, weil ein Fenster ohne Systemrahmen das nicht selbst kann.
fn resize(ctx: &Context) {
    use ResizeDirection as D;
    let (maximized, full) = state(ctx);
    let Some(at) = ctx.input(|i| i.pointer.hover_pos()) else {
        return;
    };
    let screen = ctx.content_rect();
    let buttons = at.x > screen.right() - 3.0 * CONTROL && at.y < screen.top() + TITLE;
    if maximized || full || buttons {
        return;
    }
    const BAND: f32 = 5.0;
    let l = at.x <= screen.min.x + BAND;
    let r = at.x >= screen.max.x - BAND;
    let t = at.y <= screen.min.y + BAND;
    let b = at.y >= screen.max.y - BAND;
    let (to, cursor) = match (l, r, t, b) {
        (true, _, true, _) => (D::NorthWest, CursorIcon::ResizeNwSe),
        (_, true, true, _) => (D::NorthEast, CursorIcon::ResizeNeSw),
        (true, _, _, true) => (D::SouthWest, CursorIcon::ResizeNeSw),
        (_, true, _, true) => (D::SouthEast, CursorIcon::ResizeNwSe),
        (true, ..) => (D::West, CursorIcon::ResizeHorizontal),
        (_, true, ..) => (D::East, CursorIcon::ResizeHorizontal),
        (_, _, true, _) => (D::North, CursorIcon::ResizeVertical),
        (_, _, _, true) => (D::South, CursorIcon::ResizeVertical),
        _ => return,
    };
    ctx.set_cursor_icon(cursor);
    if ctx.input(|i| i.pointer.primary_pressed()) {
        ctx.send_viewport_cmd(ViewportCommand::BeginResize(to));
    }
}

pub(crate) fn status_bar(app: &mut App, root: &mut Ui) {
    let p = palette(root);
    let tr = app.tr();
    let mut run = None;
    let mut open = None;
    let frame = Frame::new()
        .fill(color(p.paper))
        .inner_margin(Margin::symmetric(12, 0));
    egui::Panel::bottom("statusleiste")
        .exact_size(STATUS)
        .resizable(false)
        .show_separator_line(false)
        .frame(frame)
        .show(root, |ui| {
            let text = |ui: &mut Ui, t: String| {
                let t = RichText::new(t).font(sans(12.5)).color(color(p.muted));
                ui.add(Label::new(t).selectable(false));
            };
            ui.horizontal_centered(|ui| {
                let now = match app.current() {
                    Some(s) if s.alive => {
                        let f = s.run.as_ref().map_or(0.0, overall);
                        tr.f(
                            "now-running",
                            &[("n", &format!("{:.0}", (f * 100.0).floor()))],
                        )
                    }
                    _ => tr.t("ready"),
                };
                text(ui, now);
                ui.add_space(8.0);
                // Platz rechts, im letzten Bild gemessen.
                let id = egui::Id::unique("statusleiste rechts");
                let right = ui.data(|d| d.get_temp::<f32>(id)).unwrap_or(420.0);
                let room = (ui.available_width() - right - 24.0).max(80.0);
                ScrollArea::horizontal()
                    .id_salt("proben")
                    .max_width(room)
                    .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysHidden)
                    .show(ui, |ui| {
                        ui.spacing_mut().item_spacing.x = 4.0;
                        for s in &app.samples {
                            let on = app.opened.as_ref().is_some_and(|o| o.dir == s.dir);
                            let name = format!("{}, {}", s.name, status_text(tr, s));
                            let r = page(ui, &s.name, Some(s), on, &name);
                            if on && app.shown_page.as_ref() != Some(&s.dir) {
                                r.scroll_to_me(None);
                                app.shown_page = Some(s.dir.clone());
                            }
                            if r.on_hover_text(name).clicked() {
                                open = Some(s.dir.clone());
                            }
                        }
                        let add = tr.t("add-sample");
                        if page(ui, "+", None, false, &add)
                            .on_hover_text(add)
                            .clicked()
                        {
                            run = Some(Cmd::File(FilePage::New));
                        }
                    });
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    ui.spacing_mut().item_spacing.x = 3.0;
                    zoom(app, ui, &mut run);
                    for t in Tab::ALL.into_iter().rev() {
                        let c = Cmd::View(t);
                        let (r, resp) = ui.allocate_exact_size(vec2(26.0, 20.0), Sense::click());
                        let on = app.is_on(c);
                        let name = tr.f("view-button", &[("name", &tr.t(t.label()))]);
                        resp.widget_info(|| {
                            egui::WidgetInfo::selected(Role::Button, true, on, &name)
                        });
                        w::button_ground(ui, r, &resp, on);
                        let ink = color(if on { p.text } else { p.muted });
                        icons::paint(ui.painter(), r.center(), 18.0, t.icon(), ink, true);
                        if resp.on_hover_text(app.tip(ui.ctx(), c)).clicked() {
                            run = Some(c);
                        }
                    }
                    ui.add_space(12.0);
                    if let (Some(o), Some(_)) = (&app.opened, app.current()) {
                        let n: usize = o
                            .parts
                            .iter()
                            .filter_map(|l| Some(l.part.as_ref().ok()?.findings.len()))
                            .sum();
                        text(ui, tr.n("count-findings", n));
                    }
                    // Ob gerade etwas aus dem Netz kommt, steht immer da, wo Platz ist.
                    if ui.ctx().content_rect().width() > 900.0 {
                        ui.add_space(12.0);
                        let loading = app.data.is_loading();
                        let key = if loading {
                            "net-loading"
                        } else {
                            "net-offline"
                        };
                        let t = RichText::new(tr.t(key)).font(sans(12.5));
                        let t = t.color(color(if loading { p.accent_text } else { p.muted }));
                        ui.add(Label::new(t).selectable(false))
                            .on_hover_text(tr.t("net-hint"));
                    }
                    let used = ui.max_rect().right() - ui.min_rect().left();
                    ui.data_mut(|d| d.insert_temp(id, used));
                });
            });
        });
    if let Some(d) = open {
        app.select(&d);
    }
    if let Some(c) = run {
        app.run(root.ctx(), c);
    }
}

/// Reiter einer Probe, wie die Seiten in Mindfrei.
fn page(
    ui: &mut Ui,
    text: &str,
    sample: Option<&genome_engine::library::Sample>,
    on: bool,
    name: &str,
) -> Response {
    let p = palette(ui);
    let ink = color(if on { p.text } else { p.muted });
    let font = if on { bold(12.5) } else { sans(12.5) };
    let g = ui.painter().layout_no_wrap(text.into(), font, ink);
    let lead = if sample.is_some() { 24.0 } else { 8.0 };
    let (r, resp) = ui.allocate_exact_size(vec2(lead + g.size().x + 9.0, 22.0), Sense::click());
    resp.widget_info(|| egui::WidgetInfo::selected(Role::Button, true, on, name));
    let q = ui.painter();
    if on {
        let line = Stroke::new(1.0, color(p.line));
        q.rect(r, 4, color(p.surface), line, StrokeKind::Inside);
        let under = Rect::from_min_max(
            pos2(r.left() + 8.0, r.bottom() - 2.0),
            r.max - vec2(8.0, 0.0),
        );
        q.rect_filled(under, 1, color(p.accent));
    } else if resp.hovered() || resp.has_focus() {
        q.rect_filled(r, 4, color(p.soft));
    }
    if let Some(s) = sample {
        let c = r.left_center() + vec2(13.0, 0.0);
        paint_sample(ui, c, s);
    }
    let at = r.left_center() + vec2(lead, -g.size().y / 2.0);
    ui.painter().galley(at, g, ink);
    resp
}

/// Regler für die Breite des Kartenausschnitts, nur in der Karte.
fn zoom(app: &mut App, ui: &mut Ui, run: &mut Option<Cmd>) {
    if app.view() != Some(Tab::Map) {
        return;
    }
    let tr = app.tr();
    let Some(o) = &mut app.opened else { return };
    let Some((span, max)) = o.map.span() else {
        return;
    };
    let p = palette(ui);
    let label = tr.width(span);
    let t = RichText::new(label).font(sans(12.5)).color(color(p.muted));
    ui.add_sized([64.0, 18.0], Label::new(t).selectable(false));
    let mut new = None;
    for (icon, c) in [(Icon::Plus, Cmd::ZoomIn), (Icon::Minus, Cmd::ZoomOut)] {
        if icon == Icon::Minus {
            // Rechts heißt näher heran, wie beim Zoom in Mindfrei.
            let (low, high) = (crate::map::MIN_SPAN.ln(), max.ln());
            let mut at = 1.0 - (span.ln() - low) / (high - low);
            ui.spacing_mut().slider_width = 110.0;
            ui.visuals_mut().widgets.inactive.bg_fill = color(p.pressed);
            let r = ui.add(Slider::new(&mut at, 0.0..=1.0).show_value(false));
            r.widget_info(|| egui::WidgetInfo::slider(true, at, tr.t("group-width")));
            if r.changed() {
                new = Some((low + (1.0 - at) * (high - low)).exp());
            }
        }
        let (r, resp) = ui.allocate_exact_size(vec2(18.0, 18.0), Sense::click());
        let name = tr.t(c.label());
        resp.widget_info(|| egui::WidgetInfo::labeled(Role::Button, true, &name));
        w::button_ground(ui, r, &resp, false);
        icons::paint(ui.painter(), r.center(), 14.0, icon, color(p.muted), true);
        if resp.on_hover_text(name).clicked() {
            *run = Some(c);
        }
    }
    if let Some(s) = new {
        o.map.set_span(s);
    }
    ui.add_space(10.0);
}
