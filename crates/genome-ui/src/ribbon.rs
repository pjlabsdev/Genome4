//! Menüband wie in Word: Registerzeile mit Unterstrich, darunter eine Karte mit Gruppen aus
//! großen und kleinen Schaltflächen, der Gruppenname steht am unteren Rand.

use crate::actions::Cmd;
use crate::app::{App, FilePage};
use crate::compare;
use crate::format::Tr;
use crate::icons::{self, Icon};
use crate::report::certainty_name;
use crate::sample::{Tab, step_name};
use crate::theme::{bold, color, palette, sans};
use crate::variants::{self, Filter, Has};
use crate::widgets as w;
use eframe::egui::{
    self, Align, Align2, CornerRadius, FontId, Frame, Layout, Margin, Rect, Response, Sense,
    Stroke, StrokeKind, Ui, UiBuilder, accesskit::Role, pos2, vec2,
};
use genome_engine::report::Certainty;

/// Die Register stehen in der Reihenfolge der Arbeit. Bis auf das letzte zeigt jedes seine Ansicht
/// und hält die Werkzeuge dieses Schritts; das Protokoll gehört zur Analyse.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
enum Register {
    Step(Tab),
    View,
}

const ALL: [(Register, &str); 7] = [
    (Register::Step(Tab::Analysis), "tab-analysis"),
    (Register::Step(Tab::Findings), "tab-findings"),
    (Register::Step(Tab::Variants), "tab-variants"),
    (Register::Step(Tab::Map), "tab-map"),
    (Register::Step(Tab::Compare), "tab-compare"),
    (Register::Step(Tab::Report), "tab-report"),
    (Register::View, "ribbon-view"),
];

/// Das offene Register folgt der Ansicht.
fn open_register(app: &App) -> Register {
    let view = app.view();
    match view {
        _ if app.view_register.is_some() && app.view_register == view => Register::View,
        None | Some(Tab::Log) => Register::Step(Tab::Analysis),
        Some(t) => Register::Step(t),
    }
}

const TAB_ROW: f32 = 34.0;
const CARD: f32 = 104.0;
const CARD_GAP: f32 = 6.0;
/// Rand rund um die Karte.
const RIM: f32 = 8.0;
const BIG_H: f32 = 70.0;
const SMALL_H: f32 = 23.0;

/// Was angeklickt wurde. Ausgeführt wird es nach dem Zeichnen, damit alle Knöpfe eines Bildes
/// denselben Zustand zeigen.
enum Click {
    Run(Cmd),
    Tool(String),
    Certainty(Certainty),
    Variants(Filter),
    Compare(compare::Change),
}

pub(crate) fn show(app: &mut App, root: &mut Ui) {
    let p = palette(root);
    let closed = app.library.settings.ribbon_closed;
    let height = if closed {
        TAB_ROW + 6.0
    } else {
        2.0 + TAB_ROW + CARD_GAP + CARD + RIM
    };
    let frame = Frame::new().fill(color(p.paper)).inner_margin(Margin {
        left: RIM as i8,
        right: RIM as i8,
        top: 2,
        bottom: 0,
    });
    let mut click = None;
    egui::Panel::top("menüband")
        .exact_size(height)
        .resizable(false)
        .show_separator_line(false)
        .frame(frame)
        .show(root, |ui| {
            let top = ui.cursor().min.y;
            registers(app, ui, &mut click);
            if closed {
                return;
            }
            let card = Rect::from_min_size(
                pos2(ui.max_rect().left(), top + TAB_ROW + CARD_GAP),
                vec2(ui.max_rect().width(), CARD),
            );
            let round = CornerRadius::same(pj_design::RADIUS_CARD);
            let line = Stroke::new(1.0, color(p.line));
            ui.painter()
                .rect(card, round, color(p.surface), line, StrokeKind::Inside);
            let inner = card.shrink2(vec2(10.0, 6.0));
            ui.scope_builder(UiBuilder::new().max_rect(inner), |ui| {
                fitted(ui, open_register(app), inner.width(), |ui, bare| {
                    groups(app, ui, bare, &mut click);
                });
            });
        });
    match click {
        Some(Click::Run(c)) => app.run(root.ctx(), c),
        Some(Click::Tool(t)) => {
            app.file = None;
            if let Some(o) = &mut app.opened {
                o.show_tool(Some(t));
            }
        }
        Some(Click::Certainty(c)) => {
            let h = &mut app.hidden;
            match h.iter().position(|x| *x == c) {
                Some(i) => drop(h.remove(i)),
                None => h.push(c),
            }
        }
        Some(Click::Variants(f)) => {
            if let Some(o) = &mut app.opened {
                o.variants.filter = f;
            }
        }
        Some(Click::Compare(c)) => compare::change(app, c),
        None => {}
    }
}

/// Zeigt die Gruppen; reicht die Breite nicht, verlieren kleine Schaltflächen ihre Aufschrift, und
/// was dann noch übersteht, lässt sich zur Seite rollen.
fn fitted(ui: &mut Ui, register: Register, width: f32, add: impl FnOnce(&mut Ui, bool)) {
    let id = egui::Id::unique(("menüband", register));
    // Breite mit allen Aufschriften, im letzten Bild gemessen.
    let full = ui.data(|d| d.get_temp::<f32>(id)).unwrap_or(0.0);
    let bare = full > width;
    egui::ScrollArea::horizontal()
        .id_salt(id)
        .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysHidden)
        .show(ui, |ui| {
            let r = ui.horizontal_top(|ui| {
                ui.spacing_mut().item_spacing = vec2(2.0, 1.0);
                add(ui, bare);
            });
            if !bare {
                let used = r.response.rect.width();
                if (used - full).abs() > 0.5 {
                    ui.data_mut(|d| d.insert_temp(id, used));
                    ui.ctx().request_repaint();
                }
            }
        });
}

fn registers(app: &mut App, ui: &mut Ui, click: &mut Option<Click>) {
    let tr = app.tr();
    let row = Rect::from_min_size(ui.cursor().min, vec2(ui.available_width(), TAB_ROW));
    ui.scope_builder(UiBuilder::new().max_rect(row), |ui| {
        ui.horizontal_centered(|ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            ui.add_space(4.0);
            if register(ui, &tr.t("ribbon-file"), false, true).clicked() {
                *click = Some(Click::Run(Cmd::File(FilePage::Start)));
            }
            ui.add_space(6.0);
            let open = !app.library.settings.ribbon_closed;
            for (r, key) in ALL {
                let on = open_register(app) == r;
                let b = register(ui, &tr.t(key), on, true);
                let b = match r {
                    Register::Step(t) => b.on_hover_text(app.tip(ui.ctx(), Cmd::View(t))),
                    Register::View => b,
                };
                if b.double_clicked() {
                    *click = Some(Click::Run(Cmd::Ribbon));
                } else if b.clicked() {
                    match r {
                        // Das offene Register lässt auch das Protokoll stehen.
                        Register::Step(_) if on => {}
                        Register::Step(t) => {
                            app.view_register = None;
                            *click = Some(Click::Run(Cmd::View(t)));
                        }
                        Register::View => app.view_register = app.view(),
                    }
                }
            }
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                let label = tr.t(app.label_of(Cmd::Ribbon));
                let icon = if open { Icon::Up } else { Icon::Down };
                if small(ui, Some(icon), &label, true, true, false)
                    .on_hover_text(app.tip(ui.ctx(), Cmd::Ribbon))
                    .clicked()
                {
                    *click = Some(Click::Run(Cmd::Ribbon));
                }
                ui.add_space(4.0);
                // Wie „Freigeben“ in Word: der eine Knopf, der den nächsten Schritt tut.
                if let Some(c) = app.next_step() {
                    let name = tr.t(app.label_of(c));
                    let text = match c {
                        Cmd::View(_) => tr.f("next-step", &[("name", &name)]),
                        _ => name,
                    };
                    let r = filled(ui, c.icon(), &text);
                    if r.on_hover_text(app.tip(ui.ctx(), c)).clicked() {
                        app.view_register = None;
                        *click = Some(Click::Run(c));
                    }
                }
            });
        });
    });
    ui.advance_cursor_after_rect(row);
}

/// Gefüllter Knopf in der Akzentfarbe.
fn filled(ui: &mut Ui, icon: Icon, text: &str) -> Response {
    let p = palette(ui);
    let ink = color(p.on_accent);
    let g = ui.painter().layout_no_wrap(text.into(), sans(13.5), ink);
    let (r, resp) = ui.allocate_exact_size(vec2(g.size().x + 42.0, 27.0), Sense::click());
    resp.widget_info(|| egui::WidgetInfo::labeled(Role::Button, true, text));
    let q = ui.painter();
    q.rect_filled(r, pj_design::RADIUS_CONTROL, color(p.accent));
    if resp.hovered() || resp.has_focus() {
        q.rect_filled(r, pj_design::RADIUS_CONTROL, ink.gamma_multiply(0.12));
    }
    icons::paint(q, r.left_center() + vec2(18.0, 0.0), 18.0, icon, ink, true);
    let at = r.left_center() + vec2(32.0, -g.size().y / 2.0);
    q.galley(at, g, ink);
    resp
}

fn register(ui: &mut Ui, name: &str, on: bool, open: bool) -> Response {
    let p = palette(ui);
    let font = if on { bold(13.5) } else { sans(13.5) };
    let ink = color(if on { p.text } else { p.muted });
    let g = ui.painter().layout_no_wrap(name.into(), font, ink);
    let (r, resp) = ui.allocate_exact_size(vec2(g.size().x + 22.0, 30.0), Sense::click());
    resp.widget_info(|| egui::WidgetInfo::selected(Role::Tab, true, on, name));
    if resp.hovered() || resp.has_focus() {
        ui.painter()
            .rect_filled(r.shrink2(vec2(2.0, 3.0)), 5, color(p.soft));
    }
    let width = g.size().x;
    ui.painter().galley(r.center() - g.size() / 2.0, g, ink);
    if on && open {
        let line = Rect::from_center_size(pos2(r.center().x, r.bottom() - 3.0), vec2(width, 2.0));
        ui.painter().rect_filled(line, 1, color(p.accent));
    }
    resp
}

fn groups(app: &App, ui: &mut Ui, bare: bool, click: &mut Option<Click>) {
    let tr = app.tr();
    let mut b = Buttons { app, bare, click };
    use Cmd::*;
    let step = match open_register(app) {
        Register::Step(t) => t,
        Register::View => {
            group(ui, &tr.t("group-show"), |ui| {
                b.big(ui, Panel, "properties");
                b.big(ui, Theme, "ribbon-dark");
            });
            group(ui, &tr.t("samples"), |ui| b.column(ui, &[Previous, Next]));
            group(ui, &tr.t("ribbon-help"), |ui| {
                b.big(ui, Keys, "ribbon-keys");
                b.big(ui, File(FilePage::Settings), "settings");
            });
            return;
        }
    };
    match step {
        Tab::Analysis | Tab::Log => {
            group(ui, &tr.t("group-sample"), |ui| {
                b.big(ui, File(FilePage::New), "ribbon-new");
                b.big(ui, OpenFolder, "ribbon-open");
                b.column(ui, &[File(FilePage::Info), Folder]);
            });
            group(ui, &tr.t("group-analysis"), |ui| {
                let again = app.label_of(Start) == "continue";
                let label = if again {
                    "ribbon-continue"
                } else {
                    "ribbon-start"
                };
                b.big(ui, Start, label);
                b.big(ui, Stop, "ribbon-stop");
            });
            group(ui, &tr.t("group-show"), |ui| {
                b.big(ui, View(Tab::Analysis), "ribbon-steps");
                b.big(ui, View(Tab::Log), "tab-log");
            });
            group(ui, &tr.t("group-needs"), |ui| {
                b.big(ui, File(FilePage::Data), "ribbon-data");
            });
        }
        Tab::Findings => {
            group(ui, &tr.t("group-tools"), |ui| {
                b.big(ui, AllFindings, "ribbon-all");
                b.tools(ui, tr);
            });
            group(ui, &tr.t("group-certainty"), |ui| b.certainties(ui, tr));
            group(ui, &tr.t("group-deeper"), |ui| {
                b.big(ui, OnMap, "ribbon-on-map");
                b.big(ui, ToolPage, "ribbon-page");
            });
        }
        Tab::Variants => {
            group(ui, &tr.t("group-filter"), |ui| {
                let Some(o) = &app.opened else { return };
                let has = o.variants.list().map(|(v, _)| Has::of(v));
                if let Some(f) = variants::filters(ui, tr, has, &o.variants.filter) {
                    *b.click = Some(Click::Variants(f));
                }
            });
            group(ui, &tr.t("group-deeper"), |ui| {
                b.big(ui, OnMap, "ribbon-on-map");
            });
        }
        Tab::Map => {
            group(ui, &tr.t("group-go"), |ui| {
                b.big(ui, MapWhole, "ribbon-whole");
                b.big(ui, MapBack, "ribbon-section");
            });
            group(ui, &tr.t("group-width"), |ui| {
                b.column(ui, &[Span(0), Span(1_000_000)]);
                b.column(ui, &[Span(50_000), Span(100)]);
            });
            group(ui, &tr.t("group-zoom"), |ui| {
                b.big(ui, ZoomIn, "ribbon-zoom-in");
                b.big(ui, ZoomOut, "ribbon-zoom-out");
            });
        }
        Tab::Compare => {
            group(ui, &tr.t("group-sample"), |ui| {
                if let Some(c) = compare::pickers(app, ui, tr) {
                    *b.click = Some(Click::Compare(c));
                }
            });
            group(ui, &tr.t("group-content"), |ui| {
                let icons = [Icon::Findings, Icon::Variants, Icon::Family];
                for ((mode, key, enabled, on), icon) in compare::modes(app).into_iter().zip(icons) {
                    if big(ui, icon, &tr.t(key), enabled, on).clicked() {
                        *b.click = Some(Click::Compare(compare::Change::Mode(mode)));
                    }
                }
            });
            group(ui, &tr.t("group-filter"), |ui| {
                if let Some(c) = compare::filters(app, ui, tr) {
                    *b.click = Some(Click::Compare(c));
                }
            });
            group(ui, &tr.t("group-deeper"), |ui| {
                b.big(ui, OnMap, "ribbon-on-map");
            });
        }
        Tab::Report => {
            group(ui, &tr.t("tab-report"), |ui| {
                b.big(ui, Report, "ribbon-report");
                b.big(ui, Folder, "ribbon-folder");
            });
        }
    }
}

fn group(ui: &mut Ui, name: &str, add: impl FnOnce(&mut Ui)) {
    let p = palette(ui);
    let top = ui.cursor().min.y;
    let layout = Layout::left_to_right(Align::Min);
    let inner = ui.allocate_ui_with_layout(vec2(0.0, BIG_H + 2.0), layout, |ui| {
        ui.set_min_height(BIG_H + 2.0);
        ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
        add(ui);
    });
    let mut r = inner.response.rect;
    let g = ui
        .painter()
        .layout_no_wrap(name.into(), sans(11.5), color(p.muted));
    let need = g.size().x + 8.0;
    if r.width() < need {
        ui.add_space(need - r.width());
        r.max.x = r.min.x + need;
    }
    let at = pos2(r.center().x, top + BIG_H + 13.0) - g.size() / 2.0;
    ui.painter().galley(at, g, color(p.muted));
    ui.add_space(6.0);
    let x = ui.cursor().min.x;
    let line = Stroke::new(1.0, color(p.line));
    ui.painter().vline(x, top + 4.0..=top + BIG_H + 19.0, line);
    ui.add_space(7.0);
}

struct Buttons<'a> {
    app: &'a App,
    /// Kleine Schaltflächen nur als Symbol.
    bare: bool,
    click: &'a mut Option<Click>,
}

impl Buttons<'_> {
    fn big(&mut self, ui: &mut Ui, c: Cmd, label: &str) {
        let (enabled, on) = (self.app.gate(c).is_ok(), self.app.is_on(c));
        let resp = big(ui, c.icon(), &self.app.tr().t(label), enabled, on);
        self.done(ui, resp, c);
    }

    /// Bis zu drei kleine Schaltflächen untereinander.
    fn column(&mut self, ui: &mut Ui, all: &[Cmd]) {
        column(ui, |ui| {
            for c in all {
                let label = self.app.tr().t(self.app.label_of(*c));
                let (enabled, on) = (self.app.gate(*c).is_ok(), self.app.is_on(*c));
                let resp = small(ui, Some(c.icon()), &label, self.bare, enabled, on);
                self.done(ui, resp, *c);
            }
        });
    }

    fn done(&mut self, ui: &Ui, resp: Response, c: Cmd) {
        if resp.clicked() {
            *self.click = Some(Click::Run(c));
        }
        let tip = self.app.tip(ui.ctx(), c);
        resp.on_hover_text(&tip).on_disabled_hover_text(tip);
    }

    fn tools(&mut self, ui: &mut Ui, tr: Tr) {
        let Some(o) = &self.app.opened else { return };
        let sample = self.app.current();
        let run = sample.as_ref().and_then(|s| s.run.as_ref());
        for three in o.parts.chunks(3) {
            column(ui, |ui| {
                for l in three {
                    let step = run.and_then(|r| r.step(&l.step));
                    let name = step.map_or_else(|| l.step.clone(), |x| step_name(tr, x));
                    let on = o.tool.as_ref() == Some(&l.step);
                    if small(ui, None, &name, false, true, on).clicked() {
                        *self.click = Some(Click::Tool(l.step.clone()));
                    }
                }
            });
        }
    }

    fn certainties(&mut self, ui: &mut Ui, tr: Tr) {
        let all = [
            Certainty::Certain,
            Certainty::Partial,
            Certainty::None,
            Certainty::Unstated,
        ];
        for two in all.chunks(2) {
            choices(ui, |ui| {
                for c in two {
                    let mut on = !self.app.hidden.contains(c);
                    if ui.checkbox(&mut on, certainty_name(tr, *c)).clicked() {
                        *self.click = Some(Click::Certainty(*c));
                    }
                }
            });
        }
    }
}

/// Spalte aus Kästchen oder Knöpfen mit Text, so hoch wie die kleinen Schaltflächen.
pub(crate) fn choices(ui: &mut Ui, add: impl FnOnce(&mut Ui)) {
    ui.add_space(4.0);
    column(ui, |ui| {
        ui.spacing_mut().interact_size.y = SMALL_H;
        add(ui);
    });
    ui.add_space(8.0);
}

fn text_width(ui: &Ui, text: &str, font: FontId) -> f32 {
    let ink = ui.visuals().text_color();
    ui.painter().layout_no_wrap(text.into(), font, ink).size().x
}

/// Fläche einer Schaltfläche mit Grund und Rahmen, wie sie Mindfrei zeichnet.
fn place(ui: &mut Ui, size: egui::Vec2, enabled: bool, on: bool, name: &str) -> (Rect, Response) {
    let (r, resp) = ui
        .add_enabled_ui(enabled, |ui| ui.allocate_exact_size(size, Sense::click()))
        .inner;
    resp.widget_info(|| egui::WidgetInfo::selected(Role::Button, enabled, on, name));
    w::button_ground(ui, r, &resp, on);
    (r, resp)
}

/// Symbol oben, darunter die Aufschrift, auf Wunsch in zwei Zeilen.
fn big(ui: &mut Ui, icon: Icon, label: &str, enabled: bool, on: bool) -> Response {
    let lines: Vec<&str> = label.split('|').collect();
    let widest = lines
        .iter()
        .map(|l| text_width(ui, l, sans(12.5)))
        .fold(0.0, f32::max);
    let size = vec2((widest + 14.0).max(54.0), BIG_H);
    let (r, resp) = place(ui, size, enabled, on, &label.replace('|', " "));
    let p = palette(ui);
    let ink = color(if enabled { p.text } else { p.disabled });
    let q = ui.painter();
    let at = pos2(r.center().x, r.top() + 20.0);
    icons::paint(q, at, 30.0, icon, ink, !enabled);
    for (i, l) in lines.iter().enumerate() {
        let at = pos2(r.center().x, r.top() + 39.0 + i as f32 * 14.0);
        q.text(at, Align2::CENTER_TOP, l, sans(12.5), ink);
    }
    resp
}

fn small(
    ui: &mut Ui,
    icon: Option<Icon>,
    label: &str,
    bare: bool,
    enabled: bool,
    on: bool,
) -> Response {
    let bare = bare && icon.is_some();
    let lead = if icon.is_some() { 27.0 } else { 8.0 };
    let width = if bare {
        26.0
    } else {
        lead + text_width(ui, label, sans(12.5)) + 7.0
    };
    let (r, resp) = place(ui, vec2(width, SMALL_H), enabled, on, label);
    let p = palette(ui);
    let ink = color(if enabled { p.text } else { p.disabled });
    let q = ui.painter();
    if let Some(i) = icon {
        icons::paint(q, r.left_center() + vec2(13.0, 0.0), 20.0, i, ink, !enabled);
    }
    if !bare {
        let at = r.left_center() + vec2(lead, 0.0);
        q.text(at, Align2::LEFT_CENTER, label, sans(12.5), ink);
    }
    resp
}

fn column(ui: &mut Ui, add: impl FnOnce(&mut Ui)) {
    ui.allocate_ui_with_layout(vec2(0.0, BIG_H), Layout::top_down(Align::Min), |ui| {
        ui.spacing_mut().item_spacing.y = 1.0;
        add(ui);
    });
}
