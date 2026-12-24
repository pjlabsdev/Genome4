//! Ansicht „Varianten“: Tabelle der Varianten mit Wirkung oder ClinVar-Eintrag, mit Auswahl und
//! Suche. Gelesen wird in einem eigenen Faden; die Einzelheiten stehen in der Seitenleiste.

use crate::app::App;
use crate::format::Tr;
use crate::sample::Opened;
use crate::theme::{color, mono, palette, sans};
use crate::widgets::{self as w, Tone};
use eframe::egui::{
    self, Align2, Context, CornerRadius, FontId, Key, Pos2, Rect, ScrollArea, Sense, Ui,
    accesskit::Role, pos2, vec2,
};
use genome_engine::genes::{Genome, Hit, Region, thousands};
use genome_engine::library::Sample;
use genome_engine::run::{self, State};
use genome_engine::variants::{self, Class, Impact, Progress, Variant, Variants, VariantsError};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::Ordering;
use std::sync::mpsc::{Receiver, channel};
use std::time::Duration;

const ROW: f32 = 27.0;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Choice {
    Pathogenic,
    High,
    #[default]
    Protein,
    All,
}

/// Was die Liste gerade zeigt; ändert es sich, wird neu ausgewählt.
#[derive(Clone, Debug, PartialEq)]
struct Filter {
    choice: Choice,
    rare: bool,
    query: String,
}

impl Default for Filter {
    fn default() -> Self {
        Filter {
            choice: Choice::default(),
            rare: true,
            query: String::new(),
        }
    }
}

type Answer = Result<Variants, VariantsError>;

/// Eine Datei, die gerade gelesen wird oder gelesen ist.
struct Source {
    path: PathBuf,
    /// Ende des Schritts; ein neuer Lauf schreibt dieselbe Datei neu.
    finished: Option<String>,
    size: u64,
    progress: Arc<Progress>,
    rx: Receiver<Answer>,
    answer: Option<Answer>,
}

impl Drop for Source {
    fn drop(&mut self) {
        self.progress.stop.store(true, Ordering::Relaxed);
    }
}

#[derive(Default)]
pub(crate) struct VariantsState {
    source: Option<Source>,
    filter: Filter,
    shown: Option<(Filter, Vec<usize>)>,
    picked: Option<usize>,
}

impl VariantsState {
    pub fn picked(&self) -> Option<&Variant> {
        match &self.source.as_ref()?.answer {
            Some(Ok(v)) => v.list.get(self.picked?),
            _ => None,
        }
    }

    fn open(&mut self, path: PathBuf, finished: Option<String>, dir: &Path, ctx: &Context) {
        let known = self.source.as_ref();
        if known.is_some_and(|s| s.path == path && s.finished == finished) {
            return;
        }
        let (tx, rx) = channel();
        let progress = Arc::new(Progress::default());
        self.shown = None;
        self.picked = None;
        self.source = Some(Source {
            size: path.metadata().map_or(0, |m| m.len()),
            path: path.clone(),
            finished,
            progress: progress.clone(),
            rx,
            answer: None,
        });
        let (dir, ctx) = (dir.to_path_buf(), ctx.clone());
        std::thread::spawn(move || {
            let _ = tx.send(variants::load(&path, &dir, &progress));
            ctx.request_repaint();
        });
    }
}

/// Text der Suche: eine Stelle, ein ganzer Genname oder ein Teil von Name und rsID.
fn matches(v: &Variant, q: &str, place: Option<Region>) -> bool {
    if let Some(r) = place {
        let x = v.region();
        return x.contig == r.contig && x.start <= r.end && x.end >= r.start;
    }
    q.is_empty()
        || v.gene.to_lowercase().starts_with(q)
        || v.rsid.split(", ").any(|id| id == q)
        || v.protein.to_lowercase().contains(q)
}

fn choose(all: &Variants, f: &Filter) -> Vec<usize> {
    let q = f.query.trim().to_lowercase();
    let hits = if q.is_empty() {
        Vec::new()
    } else {
        Genome::grch38().search(&q, 1)
    };
    let place = hits.iter().find_map(|h| match h {
        Hit::Region(r) => Some(*r),
        Hit::Gene(_) => None,
    });
    let wanted = |v: &Variant| {
        let kind = match f.choice {
            Choice::Pathogenic => v
                .clinvar
                .as_ref()
                .is_some_and(|c| c.class == Class::Pathogenic),
            Choice::High => v.impact == Impact::High,
            Choice::Protein => v.impact >= Impact::Moderate,
            Choice::All => true,
        };
        let common = f.rare && all.has_frequency && v.frequency.is_some_and(|x| x > 0.01);
        kind && !common && matches(v, &q, place)
    };
    let list = all.list.iter().enumerate();
    list.filter(|(_, v)| wanted(v)).map(|(i, _)| i).collect()
}

pub(crate) fn consequence(tr: Tr, term: &str) -> String {
    let key = match term {
        "transcript_ablation" => "effect-transcript-ablation",
        "splice_acceptor_variant" => "effect-splice-acceptor",
        "splice_donor_variant" => "effect-splice-donor",
        "stop_gained" => "effect-stop-gained",
        "frameshift_variant" => "effect-frameshift",
        "stop_lost" => "effect-stop-lost",
        "start_lost" => "effect-start-lost",
        "inframe_insertion" => "effect-inframe-insertion",
        "inframe_deletion" => "effect-inframe-deletion",
        "missense_variant" => "effect-missense",
        "protein_altering_variant" => "effect-protein-altering",
        "splice_region_variant" => "effect-splice-region",
        "splice_donor_5th_base_variant" => "effect-splice-donor-5th-base",
        "splice_donor_region_variant" => "effect-splice-donor-region",
        "splice_polypyrimidine_tract_variant" => "effect-splice-polypyrimidine-tract",
        "synonymous_variant" => "effect-synonymous",
        "stop_retained_variant" => "effect-stop-retained",
        "start_retained_variant" => "effect-start-retained",
        "5_prime_UTR_variant" => "effect-5-prime-utr",
        "3_prime_UTR_variant" => "effect-3-prime-utr",
        "intron_variant" => "effect-intron",
        "upstream_gene_variant" => "effect-upstream-gene",
        "downstream_gene_variant" => "effect-downstream-gene",
        "intergenic_variant" => "effect-intergenic",
        "non_coding_transcript_exon_variant" => "effect-non-coding-transcript-exon",
        // Seltene Begriffe bleiben, wie sie in der Datei stehen.
        _ => return term.replace('_', " "),
    };
    tr.t(key)
}

pub(crate) fn frequency(tr: Tr, f: Option<f32>) -> String {
    let Some(f) = f else {
        return tr.t("variant-no-frequency");
    };
    let percent = f64::from(f) * 100.0;
    let digits = match percent {
        10.0.. => 0,
        1.0.. => 1,
        0.1.. => 2,
        0.01.. => 3,
        _ => 4,
    };
    format!("{} %", tr.number(percent, digits))
}

pub(crate) fn zygosity(tr: Tr, v: &Variant) -> String {
    tr.t(if v.homozygous {
        "zygosity-both"
    } else if v.genotype.is_empty() {
        "zygosity-unknown"
    } else if v.genotype.contains(['/', '|']) {
        "zygosity-one"
    } else {
        "zygosity-single"
    })
}

/// `A>G`; lange Allele gekürzt.
pub(crate) fn change(v: &Variant) -> String {
    let short = |a: &str| match a.len() {
        0..=8 => a.to_string(),
        n => format!("{}...({n} bp)", a.get(..4).unwrap_or(a)),
    };
    format!("{}>{}", short(&v.reference), short(&v.alt))
}

fn clinvar(tr: Tr, v: &Variant) -> String {
    let Some(c) = &v.clinvar else {
        return String::new();
    };
    tr.t(match c.class {
        Class::Pathogenic if c.text.starts_with("Likely") => "clinvar-likely-pathogenic",
        Class::Pathogenic => "clinvar-pathogenic",
        Class::Conflicting => "clinvar-conflicting",
        Class::Uncertain => "clinvar-uncertain",
        Class::Benign => "clinvar-benign",
        Class::Other => "clinvar-other",
    })
}

/// Annotierte VCF der Probe und wann der Schritt fertig war.
pub(crate) fn annotated(s: &Sample) -> Option<(PathBuf, &Option<String>)> {
    let step = s.run.as_ref()?.step("anno")?;
    let file = (step.state == State::Done).then_some(step.files.vcf.as_ref()?)?;
    Some((run::resolve(&s.dir, file)?, &step.finished))
}

pub(crate) fn show(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let Some(o) = &mut app.opened else { return };
    w::title(ui, &tr.t("tab-variants"), "");
    let Some((path, finished)) = annotated(s) else {
        w::muted(ui, &tr.t("variants-no-step"));
        return;
    };
    let ctx = ui.ctx().clone();
    o.variants.open(path, finished.clone(), &s.dir, &ctx);
    let state = &mut o.variants;
    let Some(source) = &mut state.source else {
        return;
    };
    if source.answer.is_none() {
        source.answer = source.rx.try_recv().ok();
    }
    let all = match &source.answer {
        Some(Ok(v)) => v,
        Some(Err(e)) => {
            w::banner(ui, Tone::Error, |ui| match e {
                VariantsError::NoAnnotation(_) => ui.label(tr.t("variants-no-csq")),
                VariantsError::OtherAssembly(_) => ui.label(tr.t("variants-assembly")),
                VariantsError::Io(e) => ui.label(e.to_string()),
            });
            return;
        }
        None => {
            let read = source.progress.read.load(Ordering::Relaxed);
            let name = tr.t("variants-reading");
            ui.label(&name);
            w::progress(ui, read as f32 / source.size.max(1) as f32, &name);
            w::small(ui, &tr.t("variants-reading-text"));
            ctx.request_repaint_after(Duration::from_millis(200));
            return;
        }
    };
    filters(ui, tr, all, &mut state.filter);
    if state.shown.as_ref().is_none_or(|(f, _)| *f != state.filter) {
        state.shown = Some((state.filter.clone(), choose(all, &state.filter)));
    }
    let shown = state.shown.as_ref().map_or(&[][..], |(_, l)| l);
    let args = [
        ("shown", &*thousands(shown.len() as u64)),
        ("all", &*thousands(all.list.len() as u64)),
        ("total", &*thousands(all.total)),
    ];
    w::small(ui, &tr.f("variants-count", &args));
    if shown.is_empty() {
        w::muted(ui, &tr.t("variants-empty"));
        return;
    }
    let open = w::sheet(ui, |ui| table(ui, tr, all, shown, &mut state.picked));
    if let Some(r) = open {
        crate::map::jump(o, r);
    }
}

fn filters(ui: &mut Ui, tr: Tr, all: &Variants, f: &mut Filter) {
    ui.horizontal_wrapped(|ui| {
        let hint = tr.t("variants-search");
        ui.add(
            egui::TextEdit::singleline(&mut f.query)
                .hint_text(hint.clone())
                .margin(egui::Margin::symmetric(8, 5))
                .desired_width(200.0),
        )
        .accessible_name(hint);
        for (c, key, hint, on) in [
            (
                Choice::Pathogenic,
                "variants-pathogenic",
                "variants-pathogenic-hint",
                all.has_clinvar,
            ),
            (Choice::High, "variants-high", "variants-high-hint", true),
            (Choice::Protein, "variants-protein", "", true),
            (Choice::All, "variants-all", "", true),
        ] {
            let r = ui.add_enabled(on, egui::RadioButton::new(f.choice == c, tr.t(key)));
            if r.clicked() {
                f.choice = c;
            }
            if !hint.is_empty() {
                r.on_hover_text(tr.t(hint));
            }
        }
        let mut rare = f.rare && all.has_frequency;
        let label = tr.t("variants-rare");
        let r = ui.add_enabled(all.has_frequency, egui::Checkbox::new(&mut rare, label));
        if r.changed() {
            f.rare = rare;
        }
        r.on_hover_text(tr.t("variants-rare-hint"));
    });
}

/// Spalten: Überschrift und Anteil an der Breite.
const COLUMNS: [(&str, f32); 7] = [
    ("variants-col-gene", 0.12),
    ("variants-col-place", 0.18),
    ("variants-col-change", 0.16),
    ("variant-effect", 0.20),
    ("variant-frequency", 0.11),
    ("ClinVar", 0.13),
    ("variant-genotype", 0.10),
];

/// Schreibt in eine Spalte und schneidet an deren Ende ab.
fn cell(ui: &Ui, row: Rect, column: usize, text: &str, font: FontId, c: egui::Color32) {
    let before: f32 = COLUMNS[..column].iter().map(|x| x.1).sum();
    let left = row.left() + 8.0 + before * (row.width() - 8.0);
    let right = left + COLUMNS[column].1 * (row.width() - 8.0) - 8.0;
    let area = Rect::from_min_max(pos2(left, row.top()), pos2(right, row.bottom()));
    let at = Pos2::new(left, row.center().y);
    let q = ui.painter().with_clip_rect(area.intersect(ui.clip_rect()));
    q.text(at, Align2::LEFT_CENTER, text, font, c);
}

/// Doppelklick öffnet die Stelle in der Karte.
fn table(
    ui: &mut Ui,
    tr: Tr,
    all: &Variants,
    shown: &[usize],
    picked: &mut Option<usize>,
) -> Option<Region> {
    let p = palette(ui);
    let g = Genome::grch38();
    ui.spacing_mut().item_spacing.y = 0.0;
    let (head, _) = ui.allocate_exact_size(vec2(ui.available_width(), ROW), Sense::hover());
    for (i, (key, _)) in COLUMNS.iter().enumerate() {
        let name = if *key == "ClinVar" {
            (*key).into()
        } else {
            tr.t(key)
        };
        cell(ui, head, i, &name, sans(12.0), color(p.muted));
    }
    let line = egui::Stroke::new(1.0, color(p.line));
    ui.painter().hline(head.x_range(), head.bottom(), line);
    // Pfeiltasten wandern durch die Liste, solange kein Feld den Zeiger hat.
    let mut moved = None;
    if ui.memory(|m| m.focused().is_none())
        && let Some(at) = picked.and_then(|k| shown.iter().position(|i| *i == k))
    {
        let step = ui.input(|i| {
            i32::from(i.key_pressed(Key::ArrowDown)) - i32::from(i.key_pressed(Key::ArrowUp))
        });
        if step != 0 {
            let at = at.saturating_add_signed(step as isize).min(shown.len() - 1);
            *picked = Some(shown[at]);
            moved = Some(at);
        }
    }
    let mut open = None;
    ScrollArea::vertical()
        .auto_shrink([false, false])
        .id_salt("varianten")
        .show_viewport(ui, |ui, view| {
            let top = ui.min_rect().top();
            ui.set_height(ROW * shown.len() as f32);
            let width = ui.available_width();
            let place = |n: usize| {
                let min = pos2(ui.min_rect().left(), top + n as f32 * ROW);
                Rect::from_min_size(min, vec2(width, ROW))
            };
            if let Some(at) = moved {
                ui.scroll_to_rect(place(at), None);
            }
            let first = (view.top() / ROW).max(0.0) as usize;
            let last = ((view.bottom() / ROW).ceil() as usize).min(shown.len());
            for (n, &i) in shown.iter().enumerate().take(last).skip(first) {
                let v = &all.list[i];
                let r = place(n);
                let resp = ui.interact(r, ui.scope_id().with(i), Sense::click());
                let on = *picked == Some(i);
                let position = format!(
                    "{}:{}",
                    g.contigs[v.contig].name,
                    thousands(u64::from(v.pos))
                );
                let what = if v.protein.is_empty() {
                    change(v)
                } else {
                    v.protein.clone()
                };
                let effect = consequence(tr, &v.consequence);
                let known = clinvar(tr, v);
                resp.widget_info(|| {
                    let name = format!("{} {position} {what}, {effect}, {known}", v.gene);
                    egui::WidgetInfo::selected(Role::Button, true, on, name)
                });
                if on || resp.hovered() {
                    let ground = if on { p.accent_soft } else { p.soft };
                    let round = CornerRadius::same(pj_design::RADIUS_CONTROL);
                    ui.painter().rect_filled(r, round, color(ground));
                }
                let (text, muted) = (color(p.text), color(p.muted));
                cell(ui, r, 0, &v.gene, sans(13.5), text);
                cell(ui, r, 1, &position, mono(12.0), muted);
                cell(ui, r, 2, &what, mono(12.0), text);
                cell(ui, r, 3, &effect, sans(13.0), text);
                let often = frequency(tr, v.frequency);
                cell(ui, r, 4, &often, sans(13.0), muted);
                let tone = match v.clinvar.as_ref().map(|c| c.class) {
                    Some(Class::Pathogenic) => color(p.error),
                    Some(Class::Conflicting) => color(p.warn),
                    _ => muted,
                };
                cell(ui, r, 5, &known, sans(13.0), tone);
                cell(ui, r, 6, &zygosity(tr, v), sans(13.0), muted);
                if resp.clicked() {
                    *picked = Some(i);
                }
                if resp.double_clicked() {
                    open = Some(v.region());
                }
            }
        });
    open
}

/// Für die Suche über alles: springt zur Ansicht und sucht dort.
pub(crate) fn find(o: &mut Opened, text: &str) {
    o.tab = Some(crate::sample::Tab::Variants);
    o.variants.picked = None;
    o.variants.filter = Filter {
        choice: Choice::All,
        rare: false,
        query: text.into(),
    };
}
