//! Bereich „Datei“ wie in Mindfrei: links die Seiten, rechts der Inhalt. Er ersetzt Menüband und
//! Arbeitsfläche, bis „Zurück“ oder Esc zur Probe führt.

use crate::actions::{Cmd, overall_report};
use crate::app::{App, FilePage, paint_sample, status_text};
use crate::format::{Tr, short_path};
use crate::icons::{self, Icon};
use crate::sample::{input_rows, step_name};
use crate::theme::{bold, color, palette, sans};
use crate::widgets::{self as w, Tone};
use crate::{data, new_sample, settings};
use eframe::egui::{
    self, Align, Align2, CornerRadius, Frame, Key, Layout, Margin, Modifiers, Response, RichText,
    ScrollArea, Sense, Stroke, StrokeKind, Ui, accesskit::Role, vec2,
};
use genome_engine::run::{self, State};

const NAV: f32 = 196.0;
const CONTENT: f32 = 780.0;

impl FilePage {
    pub fn icon(self) -> Icon {
        match self {
            FilePage::Start => Icon::Home,
            FilePage::New => Icon::New,
            FilePage::Open => Icon::Open,
            FilePage::Info => Icon::Info,
            FilePage::Reports => Icon::Report,
            FilePage::Data => Icon::Data,
            FilePage::Settings => Icon::Settings,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            FilePage::Start => "ribbon-home",
            FilePage::New => "new-sample",
            FilePage::Open => "file-open",
            FilePage::Info => "file-info",
            FilePage::Reports => "file-reports",
            FilePage::Data => "data-folder",
            FilePage::Settings => "settings",
        }
    }
}

pub(crate) fn show(app: &mut App, root: &mut Ui, page: FilePage) {
    let p = palette(root);
    let tr = app.tr();
    let mut run = None;
    let mut to = None;
    let mut back = false;
    let sample = app.current().is_some();
    let nav = Frame::new()
        .fill(color(p.paper))
        .inner_margin(Margin::symmetric(0, 10));
    egui::Panel::left("datei")
        .exact_size(NAV)
        .resizable(false)
        .show_separator_line(false)
        .frame(nav)
        .show(root, |ui| {
            ui.spacing_mut().item_spacing.y = 0.0;
            if sample {
                back = item(ui, Icon::Back, &tr.t("back"), None, true).clicked();
                ui.add_space(10.0);
            }
            let mut entry = |ui: &mut Ui, f: FilePage, enabled: bool| {
                if item(ui, f.icon(), &tr.t(f.label()), Some(page == f), enabled).clicked() {
                    to = Some(f);
                }
            };
            entry(ui, FilePage::Start, true);
            entry(ui, FilePage::New, true);
            entry(ui, FilePage::Open, true);
            ui.add_space(8.0);
            let y = ui.cursor().top();
            let x = ui.max_rect().x_range().shrink(20.0);
            ui.painter().hline(x, y, Stroke::new(1.0, color(p.line)));
            ui.add_space(8.0);
            entry(ui, FilePage::Info, sample);
            entry(ui, FilePage::Reports, sample);
            ui.with_layout(Layout::bottom_up(Align::Min), |ui| {
                if item(ui, Icon::Close, &tr.t("quit"), None, true).clicked() {
                    run = Some(Cmd::Quit);
                }
                for f in [FilePage::Settings, FilePage::Data] {
                    if item(ui, f.icon(), &tr.t(f.label()), Some(page == f), true).clicked() {
                        to = Some(f);
                    }
                }
            });
        });
    egui::CentralPanel::default()
        .frame(Frame::new().fill(color(p.surface)))
        .show(root, |ui| {
            ScrollArea::vertical()
                .id_salt(("datei", page))
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    w::page_keys(ui);
                    let edge = Margin {
                        left: 44,
                        right: 32,
                        top: 26,
                        bottom: 32,
                    };
                    Frame::new().inner_margin(edge).show(ui, |ui| {
                        ui.set_max_width(CONTENT.min(ui.available_width()));
                        app.notices(ui);
                        let title = match page {
                            FilePage::Start if app.samples.is_empty() => tr.t("welcome-title"),
                            _ => tr.t(page.label()),
                        };
                        ui.label(RichText::new(title).font(sans(28.0)));
                        ui.add_space(12.0);
                        match page {
                            FilePage::Start => start(app, ui, tr, &mut run),
                            FilePage::New => new_sample::show(app, ui),
                            FilePage::Open => open(app, ui, tr, &mut run),
                            FilePage::Info => info(app, ui, tr, &mut run),
                            FilePage::Reports => reports(app, ui, tr, &mut run),
                            FilePage::Data => data::show(app, ui),
                            FilePage::Settings => settings::show(app, ui),
                        }
                    });
                });
        });
    let ctx = root.ctx().clone();
    // Esc in einem Feld oder einer offenen Liste gilt zuerst dort.
    let free = ctx.memory(|m| m.focused().is_none()) && !egui::Popup::is_any_open(&ctx);
    if sample && free && ctx.input_mut(|i| i.consume_key(Modifiers::NONE, Key::Escape)) {
        back = true;
    }
    if back {
        app.file = None;
    }
    if let Some(f) = to {
        app.run(&ctx, Cmd::File(f));
    }
    if let Some(c) = run {
        app.run(&ctx, c);
    }
}

/// `on`: `None` für Einträge, die etwas tun statt eine Seite zu zeigen.
fn item(ui: &mut Ui, icon: Icon, name: &str, on: Option<bool>, enabled: bool) -> Response {
    let p = palette(ui);
    let (r, resp) = ui
        .add_enabled_ui(enabled, |ui| {
            ui.allocate_exact_size(vec2(NAV, 38.0), Sense::click())
        })
        .inner;
    resp.widget_info(|| match on {
        Some(on) => egui::WidgetInfo::selected(Role::Tab, enabled, on, name),
        None => egui::WidgetInfo::labeled(Role::Button, enabled, name),
    });
    w::button_ground(ui, r.shrink2(vec2(8.0, 2.0)), &resp, on == Some(true));
    let ink = color(if enabled { p.text } else { p.disabled });
    let q = ui.painter();
    icons::paint(
        q,
        r.left_center() + vec2(30.0, 0.0),
        20.0,
        icon,
        ink,
        !enabled,
    );
    let at = r.left_center() + vec2(52.0, 0.0);
    q.text(at, Align2::LEFT_CENTER, name, sans(14.0), ink);
    resp
}

fn section(ui: &mut Ui, text: &str) {
    ui.add_space(14.0);
    ui.label(RichText::new(text).font(bold(15.0)));
    ui.add_space(4.0);
}

/// Breite Zeile mit Symbol, Name und Erklärung.
fn tile(ui: &mut Ui, icon: Icon, name: &str, text: &str) -> Response {
    let (r, resp) = tile_ground(ui, name, text);
    let ink = color(palette(ui).text);
    icons::paint(
        ui.painter(),
        r.left_center() + vec2(30.0, 0.0),
        30.0,
        icon,
        ink,
        false,
    );
    resp
}

fn tile_ground(ui: &mut Ui, name: &str, text: &str) -> (egui::Rect, Response) {
    let p = palette(ui);
    let (r, resp) = ui.allocate_exact_size(vec2(ui.available_width(), 56.0), Sense::click());
    let spoken = format!("{name}, {text}");
    resp.widget_info(|| egui::WidgetInfo::labeled(Role::Button, true, &spoken));
    let hot = resp.hovered() || resp.has_focus();
    let q = ui.painter();
    q.rect(
        r,
        CornerRadius::same(8),
        color(if hot { p.soft } else { p.surface }),
        Stroke::new(1.0, color(p.line)),
        StrokeKind::Inside,
    );
    let q = q.with_clip_rect(r.shrink(6.0));
    let at = r.left_top() + vec2(58.0, 18.0);
    q.text(at, Align2::LEFT_CENTER, name, bold(14.0), color(p.text));
    let at = r.left_top() + vec2(58.0, 38.0);
    q.text(at, Align2::LEFT_CENTER, text, sans(12.5), color(p.muted));
    (r, resp)
}

fn start(app: &mut App, ui: &mut Ui, tr: Tr, run: &mut Option<Cmd>) {
    if app.samples.is_empty() {
        w::muted(ui, &tr.t("welcome-text"));
        ui.add_space(6.0);
    }
    if new_sample::drop_zone(ui, tr) {
        app.pick_input();
    }
    section(ui, &tr.t("samples"));
    samples(app, ui, tr);
    ui.add_space(12.0);
    if w::text_button(ui, &tr.t("open-folder")).clicked() {
        *run = Some(Cmd::OpenFolder);
    }
    w::small(ui, &tr.t("local-only"));
}

fn open(app: &mut App, ui: &mut Ui, tr: Tr, run: &mut Option<Cmd>) {
    let text = tr.t("open-folder-hint");
    if tile(ui, Icon::Folder, &tr.t("open-folder"), &text).clicked() {
        *run = Some(Cmd::OpenFolder);
    }
    section(ui, &tr.t("samples"));
    samples(app, ui, tr);
}

/// Ordner, die gerade nicht da sind. Ohne den Hinweis sähe es aus, als wären die Proben weg.
fn missing(app: &mut App, ui: &mut Ui, tr: Tr) {
    let mut forget = None;
    for d in &app.missing {
        w::banner(ui, Tone::Warn, |ui| {
            let path = d.display().to_string();
            ui.label(tr.f("folder-missing", &[("path", &path)]));
            if app.library.settings.extra.contains(d)
                && w::text_button(ui, &tr.t("folder-forget")).clicked()
            {
                forget = Some(d.clone());
            }
        });
        ui.add_space(4.0);
    }
    if let Some(d) = forget {
        app.library.forget(&d);
        app.missing.retain(|x| *x != d);
        app.settings_changed(ui.ctx());
    }
}

fn samples(app: &mut App, ui: &mut Ui, tr: Tr) {
    missing(app, ui, tr);
    if app.loaded && app.samples.is_empty() && app.missing.is_empty() {
        w::muted(ui, &tr.t("no-samples"));
    }
    let mut chosen = None;
    for s in &app.samples {
        let mut text = vec![status_text(tr, s)];
        if let Some(f) = &s.file {
            text.push(tr.t(&format!("input-kind-{}", f.input.id())));
        }
        text.push(short_path(&s.dir, 60));
        let (r, resp) = tile_ground(ui, &s.name, &text.join(" · "));
        paint_sample(ui, r.left_center() + vec2(30.0, 0.0), s);
        if resp.clicked() {
            chosen = Some(s.dir.clone());
        }
    }
    if let Some(d) = chosen {
        app.select(&d);
    }
}

fn info(app: &mut App, ui: &mut Ui, tr: Tr, run: &mut Option<Cmd>) {
    let Some(s) = app.current() else { return };
    ui.label(RichText::new(&s.name).font(bold(18.0)));
    w::muted(ui, &status_text(tr, &s));
    if w::secondary(ui, &tr.t("show-folder")).clicked() {
        *run = Some(Cmd::Folder);
    }
    section(ui, &tr.t("input"));
    input_rows(ui, tr, &s, 80);
    if let Some(r) = &s.run {
        section(ui, &tr.t("tab-analysis"));
        if let Some(a) = &r.assembly {
            w::row(ui, &tr.t("assembly"), |ui| w::code(ui, a));
        }
        for x in &r.steps {
            w::row(ui, &step_name(tr, x), |ui| {
                let v = x.version.as_deref().unwrap_or("");
                w::code(ui, format!("{} {v}", x.tool).trim());
            });
        }
    }
}

fn reports(app: &mut App, ui: &mut Ui, tr: Tr, run: &mut Option<Cmd>) {
    let Some(s) = app.current() else { return };
    let mut target = None;
    if overall_report(&s).is_some() {
        let text = tr.t("open-report-hint");
        if tile(ui, Icon::Report, &tr.t("open-report"), &text).clicked() {
            *run = Some(Cmd::Report);
        }
    } else {
        w::muted(ui, &tr.t("gate-no-report"));
    }
    let pages: Vec<_> = s
        .run
        .iter()
        .flat_map(|r| &r.steps)
        .filter(|x| x.state == State::Done && x.id != "report")
        .filter_map(|x| {
            let p = run::resolve(&s.dir, x.files.html.as_ref()?)?;
            p.is_file().then_some((x, p))
        })
        .collect();
    if !pages.is_empty() {
        section(ui, &tr.t("file-single"));
    }
    for (x, path) in pages {
        let v = x.version.as_deref().unwrap_or("");
        let text = format!("{} {v}", x.tool);
        if tile(ui, Icon::WebPage, &step_name(tr, x), text.trim()).clicked() {
            target = Some(path);
        }
    }
    section(ui, &tr.t("folder"));
    let text = short_path(&s.dir, 90);
    if tile(ui, Icon::Folder, &tr.t("show-folder"), &text).clicked() {
        *run = Some(Cmd::Folder);
    }
    if let Some(t) = target {
        app.open_external(t);
    }
}
