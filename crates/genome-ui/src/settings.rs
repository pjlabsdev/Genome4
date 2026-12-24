//! Einstellungen. Jede Änderung gilt sofort und wird gleich gesichert.

use crate::app::App;
use crate::format::{Tr, short_path};
use crate::widgets as w;
use crate::work::Pick;
use eframe::egui::{self, Ui};
use genome_engine::library::Theme;
use genome_engine::text::Lang;
use std::path::PathBuf;

pub(crate) fn show(app: &mut App, ui: &mut Ui) {
    let tr = app.tr();
    let before = app.library.settings.clone();
    section(ui, &tr.t("appearance"));
    look(app, ui, tr);
    section(ui, &tr.t("folders"));
    folders(app, ui, tr);
    section(ui, &tr.t("about"));
    about(app, ui, tr);
    if app.library.settings != before {
        let ctx = ui.ctx().clone();
        app.settings_changed(&ctx);
        if app.library.settings.program != before.program
            || app.library.settings.data_dir != before.data_dir
        {
            app.find_tools();
        }
    }
}

fn section(ui: &mut Ui, text: &str) {
    ui.add_space(6.0);
    w::heading(ui, text);
    ui.add_space(4.0);
}

fn choice<T: Clone + PartialEq>(ui: &mut Ui, value: &mut T, all: &[(T, String)]) {
    ui.horizontal(|ui| {
        for (v, name) in all {
            ui.radio_value(value, v.clone(), name);
        }
    });
}

fn look(app: &mut App, ui: &mut Ui, tr: Tr) {
    let s = &mut app.library.settings;
    w::control_row(ui, &tr.t("language"), |ui| {
        let all = [
            (None, tr.t("as-system")),
            (Some(Lang::En), "English".into()),
            (Some(Lang::De), "Deutsch".into()),
        ];
        choice(ui, &mut s.lang, &all);
    });
    w::control_row(ui, &tr.t("brightness"), |ui| {
        let all = [
            (Theme::System, tr.t("as-system")),
            (Theme::Light, tr.t("light")),
            (Theme::Dark, tr.t("dark")),
        ];
        choice(ui, &mut s.theme, &all);
    });
    w::control_row(ui, &tr.t("text-size"), |ui| {
        let all = [90, 100, 110, 120, 150, 200];
        let all = all.map(|n| (Some(n).filter(|n| *n != 100), format!("{n} %")));
        choice(ui, &mut s.size, &all);
    });
}

fn folders(app: &mut App, ui: &mut Ui, tr: Tr) {
    let mut ask = None;
    let samples = app.library.samples_dir();
    let found = app.program.clone();
    let s = &mut app.library.settings;
    let mut line =
        |ui: &mut Ui, key: &str, shown: Option<PathBuf>, own: &mut Option<PathBuf>, pick| {
            w::row(ui, &tr.t(key), |ui| {
                match shown {
                    Some(p) => w::code(ui, &short_path(&p, 70)),
                    None => w::muted(ui, &tr.t(&format!("{key}-none"))),
                }
                ui.horizontal(|ui| {
                    let r = w::secondary(ui, &tr.t("choose"));
                    // Mehrere gleiche Knöpfe: für den Bildschirmleser mit dem Namen der Zeile.
                    let name = format!("{}: {}", tr.t(key), tr.t("choose"));
                    if r.accessible_name(name).clicked() {
                        ask = Some((pick, key.to_string()));
                    }
                    if own.is_some() && w::text_button(ui, &tr.t("use-default")).clicked() {
                        *own = None;
                    }
                });
            });
            ui.add_space(4.0);
        };
    line(
        ui,
        "samples-folder",
        Some(samples),
        &mut s.samples_dir,
        Pick::SamplesDir,
    );
    let data = s.data_dir.clone();
    line(ui, "data-folder", data, &mut s.data_dir, Pick::DataDir);
    let reference = s.reference.clone();
    line(
        ui,
        "reference",
        reference,
        &mut s.reference,
        Pick::Reference,
    );
    line(ui, "program", found, &mut s.program, Pick::Program);
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    w::control_row(ui, &tr.t("threads"), |ui| {
        let mut all = s.threads.is_none();
        let name = tr.f("threads-all", &[("n", &cores.to_string())]);
        if ui.checkbox(&mut all, name).changed() {
            s.threads = (!all).then_some(cores.div_ceil(2));
        }
        if let Some(n) = &mut s.threads {
            ui.add(egui::Slider::new(n, 1..=cores).text(tr.t("threads-used")));
        }
    });
    if let Some((pick, key)) = ask {
        app.work.pick(pick, &tr.t(&key), None);
    }
}

fn about(app: &mut App, ui: &mut Ui, tr: Tr) {
    let mut open = None;
    w::row(ui, &tr.t("version"), |ui| {
        w::code(ui, &format!("genome-app {}", env!("CARGO_PKG_VERSION")));
    });
    w::row(ui, &tr.t("license"), |ui| {
        w::muted(ui, &tr.t("license-text"));
        if w::text_button(ui, "openfontlicense.org").clicked() {
            open = Some("https://openfontlicense.org");
        }
    });
    w::small(ui, &tr.t("ruo"));
    if let Some(u) = open {
        app.open_external(u);
    }
}
