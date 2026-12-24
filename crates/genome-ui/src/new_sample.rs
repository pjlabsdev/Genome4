//! Neue Probe: Dateien, Name, Werkzeuge, starten.

use crate::app::{App, FilePage, Tools, problem_text};
use crate::format::{Tr, short_path};
use crate::theme::{bold, color, mono, palette};
use crate::widgets::{self as w, Tone};
use crate::work::Pick;
use eframe::egui::{self, CornerRadius, RichText, Sense, Shape, Stroke, Ui, vec2};
use genome_engine::input::{self, Input, Problem};
use genome_engine::library::check_name;
use std::path::{Path, PathBuf};

#[derive(Default)]
pub(crate) struct Draft {
    input: Option<Result<Input, Problem>>,
    name: String,
    /// Der Name wurde von Hand geändert und wird nicht mehr vorgeschlagen.
    typed: bool,
    pub reference: Option<PathBuf>,
    /// Abgewählte Werkzeuge.
    off: Vec<String>,
    done: bool,
}

impl Draft {
    /// Dateien sind gewählt, die Probe ist noch nicht angelegt.
    pub fn is_open(&self) -> bool {
        !self.done && matches!(self.input, Some(Ok(_)))
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn set_files(&mut self, paths: Vec<PathBuf>, samples: &Path) {
        if self.done {
            *self = Draft::default();
        }
        let found = input::detect(&paths);
        if let Ok(i) = &found
            && !self.typed
        {
            let base = i.suggested_name();
            // Freier Name: HG002, HG002-2, HG002-3 ...
            self.name = (1..)
                .map(|n| {
                    if n == 1 {
                        base.clone()
                    } else {
                        format!("{base}-{n}")
                    }
                })
                .find(|n| {
                    check_name(n, samples) != Err(genome_engine::library::NameProblem::Exists)
                })
                .unwrap_or_default();
        }
        self.input = Some(found);
    }
}

/// Fläche zum Ablegen; `true`, wenn stattdessen ausgewählt werden soll.
pub(crate) fn drop_zone(ui: &mut Ui, tr: Tr) -> bool {
    let p = palette(ui);
    let (rect, _) = ui.allocate_exact_size(vec2(ui.available_width(), 132.0), Sense::hover());
    let q = ui.painter();
    q.rect_filled(
        rect,
        CornerRadius::same(pj_design::RADIUS_CARD),
        color(p.paper),
    );
    let r = rect.shrink(1.0);
    let corners = [
        r.left_top(),
        r.right_top(),
        r.right_bottom(),
        r.left_bottom(),
        r.left_top(),
    ];
    q.extend(Shape::dashed_line(
        &corners,
        Stroke::new(1.5, color(p.muted)),
        6.0,
        5.0,
    ));
    let mut inner = ui.new_child(
        egui::UiBuilder::new()
            .max_rect(rect.shrink2(vec2(20.0, 22.0)))
            .layout(egui::Layout::top_down(egui::Align::Center)),
    );
    inner.label(RichText::new(tr.t("drop-title")).font(bold(16.0)));
    w::small(&mut inner, &tr.t("drop-text"));
    inner.add_space(6.0);
    w::primary(&mut inner, true, &tr.t("choose-files")).clicked()
}

pub(crate) fn show(app: &mut App, ui: &mut Ui) {
    let tr = app.tr();
    files(app, ui, tr);
    let Some(Ok(input)) = app.draft.input.clone() else {
        return;
    };
    name(app, ui, tr);
    ui.scope(|ui| tools(app, ui, tr, &input));
    reference(app, ui, tr, &input);
    finish(app, ui, tr, input);
}

fn files(app: &mut App, ui: &mut Ui, tr: Tr) {
    match &app.draft.input {
        None => {
            if drop_zone(ui, tr) {
                app.pick_input();
            }
        }
        Some(Err(p)) => {
            let text = problem_text(tr, *p);
            w::banner(ui, Tone::Error, |ui| ui.label(text));
            ui.add_space(4.0);
            if drop_zone(ui, tr) {
                app.pick_input();
            }
        }
        Some(Ok(i)) => {
            let mut change = false;
            w::card(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new(tr.t(&format!("input-kind-{}", i.id()))).font(bold(15.0)),
                    );
                    w::small(ui, &tr.bytes(i.bytes()));
                    change = w::text_button(ui, &tr.t("change")).clicked();
                });
                for f in i.files() {
                    w::code(ui, &short_path(f, 88));
                }
            });
            if change {
                app.pick_input();
            }
        }
    }
}

fn name(app: &mut App, ui: &mut Ui, tr: Tr) {
    ui.add_space(8.0);
    let r = w::field(ui, &tr.t("sample-name"), &mut app.draft.name, "HG002");
    app.draft.typed |= r.changed();
    let c = color(palette(ui).error);
    match check_name(&app.draft.name, &app.library.samples_dir()) {
        Err(p) => ui.colored_label(c, tr.t(p.key())),
        Ok(()) => ui.scope(|ui| w::small(ui, &tr.t("name-hint"))).response,
    };
}

fn tools(app: &mut App, ui: &mut Ui, tr: Tr, input: &Input) {
    w::heading(ui, &tr.t("analyses"));
    let list = match &app.tools {
        Tools::Asking => {
            ui.horizontal(|ui| {
                ui.spinner();
                w::muted(ui, &tr.t("tools-asking"));
            });
            return;
        }
        Tools::Unknown(e) => {
            w::muted(ui, &tr.t("tools-unknown"));
            if !e.is_empty() {
                w::small(ui, e);
            }
            return;
        }
        Tools::Known(t) => t,
    };
    w::muted(ui, &tr.t("analyses-text"));
    ui.spacing_mut().interact_size.y = 20.0;
    ui.spacing_mut().item_spacing.y = 3.0;
    for t in list
        .iter()
        .filter(|t| t.accepts(input.id()) && t.id != "report")
    {
        let mut on = t.available && !app.draft.off.contains(&t.id);
        // Schritte, von denen alles andere abhängt, lassen sich nicht abwählen.
        let fixed = t.id == "fq2bam";
        ui.horizontal(|ui| {
            let r = ui.add_enabled(
                t.available && !fixed,
                egui::Checkbox::new(&mut on, t.name.get(tr.0)),
            );
            if let Some(v) = &t.version {
                ui.label(RichText::new(v).font(mono(12.0)).weak());
            }
            if r.changed() {
                app.draft.off.retain(|o| *o != t.id);
                if !on {
                    app.draft.off.push(t.id.clone());
                }
            }
        });
        if !t.available && t.missing.is_empty() {
            ui.horizontal(|ui| {
                ui.add_space(26.0);
                w::small(ui, &tr.f("tool-no-program", &[("name", &t.tool)]));
            });
        }
        for m in &t.missing {
            ui.horizontal_wrapped(|ui| {
                ui.add_space(26.0);
                let size = m.bytes.map(|b| tr.bytes(b)).unwrap_or_default();
                let key = if size.is_empty() {
                    "tool-missing"
                } else {
                    "tool-missing-size"
                };
                w::small(
                    ui,
                    &tr.f(key, &[("what", m.name.get(tr.0)), ("size", &size)]),
                );
            });
        }
    }
    let lacks = list
        .iter()
        .any(|t| t.accepts(input.id()) && !t.missing.is_empty());
    if lacks {
        ui.add_space(4.0);
        if w::secondary(ui, &tr.t("data-open")).clicked() {
            app.show_file(FilePage::Data);
        }
    }
}

fn reference(app: &mut App, ui: &mut Ui, tr: Tr, input: &Input) {
    w::heading(ui, &tr.t("reference"));
    let need = if matches!(input, Input::Cram { .. }) {
        "reference-cram"
    } else {
        "reference-text"
    };
    w::muted(ui, &tr.t(need));
    ui.horizontal(|ui| {
        if let Some(r) = &app.draft.reference {
            w::code(ui, &short_path(r, 60));
        }
        if w::secondary(ui, &tr.t("choose-reference")).clicked() {
            let ext = ["fa", "fasta", "fna", "gz"];
            app.work.pick(
                Pick::Reference,
                &tr.t("choose-reference"),
                Some(("FASTA", &ext)),
            );
        }
        if app.draft.reference.is_some() && w::text_button(ui, &tr.t("remove")).clicked() {
            app.draft.reference = None;
        }
    });
}

fn finish(app: &mut App, ui: &mut Ui, tr: Tr, input: Input) {
    ui.add_space(10.0);
    let dir = app.library.samples_dir();
    // Der Ordner entsteht erst beim Anlegen; gefragt wird der nächste vorhandene.
    let exists = dir.ancestors().find(|d| d.is_dir());
    if let Some(free) = exists.and_then(gc_sys::free_disk_bytes) {
        // Aus FASTQ entstehen Sortierteile und BAM, zusammen grob das Zweieinhalbfache.
        let need = match input {
            Input::Fastq { .. } => input.bytes() / 2 * 5,
            _ => input.bytes() / 5,
        };
        let args = [
            ("free", &*tr.bytes(free)),
            ("need", &*tr.bytes(need)),
            ("path", &*short_path(&dir, 60)),
        ];
        if free < need {
            w::banner(ui, Tone::Warn, |ui| ui.label(tr.f("disk-low", &args)));
        } else {
            w::small(ui, &tr.f("disk-free", &args));
        }
    }
    ui.add_space(4.0);
    let ok = check_name(&app.draft.name, &dir).is_ok();
    let (mut start, mut create) = (false, false);
    ui.horizontal(|ui| {
        start = w::primary(ui, ok && app.program.is_some(), &tr.t("create-start")).clicked();
        create = ui
            .add_enabled(ok, egui::Button::new(tr.t("create-only")))
            .clicked();
    });
    ui.add_space(20.0);
    if !(start || create) {
        return;
    }
    let chosen = match &app.tools {
        Tools::Known(all) if !app.draft.off.is_empty() => all
            .iter()
            .filter(|t| t.available && t.accepts(input.id()) && !app.draft.off.contains(&t.id))
            .map(|t| t.id.clone())
            .collect(),
        _ => Vec::new(),
    };
    match app
        .library
        .create(&app.draft.name, input, app.draft.reference.clone(), chosen)
    {
        Ok(s) => {
            app.draft.done = true;
            app.select(&s.dir);
            if start {
                app.start(&s);
            }
            app.work.refresh(&app.library.settings);
        }
        Err(e) => app.error(e.to_string()),
    }
}
