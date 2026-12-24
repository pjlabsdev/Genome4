//! Ansicht „Varianten“: Tabelle der Varianten mit Wirkung oder ClinVar-Eintrag, mit Auswahl und
//! Suche. Gelesen wird in einem eigenen Faden; die Einzelheiten stehen in der Seitenleiste.

use crate::app::App;
use crate::format::Tr;
use crate::sample::Opened;
use crate::theme::{color, mono, palette, sans};
use crate::widgets::{self as w, Tone};
use eframe::egui::{
    self, Color32, Context, CornerRadius, FontId, Key, Rect, ScrollArea, Sense, Ui,
    accesskit::Role, pos2, vec2,
};
use genome_engine::genes::{Genome, Hit, Region, thousands};
use genome_engine::library::Sample;
use genome_engine::report::Certainty;
use genome_engine::run::{self, State};
use genome_engine::variants::{
    self, Class, Impact, Progress, Support, Variant, Variants, VariantsError,
};
use std::io;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::Ordering;
use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::time::Duration;

const ROW: f32 = 27.0;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) enum Choice {
    Pathogenic,
    High,
    #[default]
    Protein,
    All,
}

/// Was die Liste gerade zeigt; ändert es sich, wird neu ausgewählt.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Filter {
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
    pub filter: Filter,
    shown: Option<(Filter, Vec<usize>)>,
    picked: Option<usize>,
}

impl VariantsState {
    /// Die gelesene Liste und das Ende ihres Schritts, an dem ein neuer Lauf zu erkennen ist.
    pub fn list(&self) -> Option<(&Variants, &Option<String>)> {
        let source = self.source.as_ref()?;
        Some((source.answer.as_ref()?.as_ref().ok()?, &source.finished))
    }

    pub fn picked(&self) -> Option<&Variant> {
        match &self.source.as_ref()?.answer {
            Some(Ok(v)) => v.list.get(self.picked?),
            _ => None,
        }
    }

    /// Stößt das Lesen an und holt die Liste ab, ohne etwas anzuzeigen; `false`: die Probe hat
    /// keine annotierten Varianten.
    pub fn poll(&mut self, s: &Sample, ctx: &Context) -> bool {
        let Some((path, finished)) = annotated(s) else {
            return false;
        };
        self.open(path, finished.clone(), &s.dir, ctx);
        if let Some(source) = &mut self.source
            && source.answer.is_none()
        {
            source.answer = match source.rx.try_recv() {
                Ok(a) => Some(a),
                Err(TryRecvError::Empty) => None,
                Err(e @ TryRecvError::Disconnected) => Some(Err(io::Error::other(e).into())),
            };
        }
        true
    }

    pub fn failed(&self) -> bool {
        let answer = self.source.as_ref().and_then(|s| s.answer.as_ref());
        answer.is_some_and(Result::is_err)
    }

    pub fn pick(&mut self, i: usize) {
        self.picked = Some(i);
    }

    pub fn is_picked(&self, i: usize) -> bool {
        self.picked == Some(i)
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

/// Auswahl nach Art, Häufigkeit und Suchtext.
pub(crate) fn wanted(f: &Filter, has_frequency: bool) -> impl Fn(&Variant) -> bool {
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
    let (choice, rare) = (f.choice, f.rare && has_frequency);
    move |v: &Variant| {
        let kind = match choice {
            Choice::Pathogenic => v
                .clinvar
                .as_ref()
                .is_some_and(|c| c.class == Class::Pathogenic),
            Choice::High => v.impact == Impact::High,
            Choice::Protein => v.impact >= Impact::Moderate,
            Choice::All => true,
        };
        let common = rare && v.frequency.is_some_and(|x| x > 0.01);
        kind && !common && matches(v, &q, place)
    }
}

fn choose(all: &Variants, f: &Filter) -> Vec<usize> {
    let wanted = wanted(f, all.has_frequency);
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

/// Änderung am Protein, sonst an der DNA.
pub(crate) fn what(v: &Variant) -> String {
    if v.protein.is_empty() {
        change(v)
    } else {
        v.protein.clone()
    }
}

/// Textschlüssel der Einstufung in ClinVar.
pub(crate) fn clinvar_key(v: &Variant) -> Option<&'static str> {
    let c = v.clinvar.as_ref()?;
    Some(match c.class {
        Class::Pathogenic if c.text.starts_with("Likely") => "clinvar-likely-pathogenic",
        Class::Pathogenic => "clinvar-pathogenic",
        Class::Conflicting => "clinvar-conflicting",
        Class::Uncertain => "clinvar-uncertain",
        Class::Benign => "clinvar-benign",
        Class::Other => "clinvar-other",
    })
}

pub(crate) fn clinvar(tr: Tr, v: &Variant) -> String {
    clinvar_key(v).map_or(String::new(), |key| tr.t(key))
}

/// Annotierte VCF der Probe und wann der Schritt fertig war.
pub(crate) fn annotated(s: &Sample) -> Option<(PathBuf, &Option<String>)> {
    let step = s.run.as_ref()?.step("anno")?;
    let file = (step.state == State::Done).then_some(step.files.vcf.as_ref()?)?;
    Some((run::resolve(&s.dir, file)?, &step.finished))
}

/// Zeigt, was dem Lesen im Weg steht oder wie weit es ist; `true`, wenn die Liste da ist.
pub(crate) fn ready(ui: &mut Ui, tr: Tr, state: &mut VariantsState, s: &Sample) -> bool {
    let ctx = ui.ctx().clone();
    if !state.poll(s, &ctx) {
        w::muted(ui, &tr.t("variants-no-step"));
        return false;
    }
    let Some(source) = &state.source else {
        return false;
    };
    match &source.answer {
        Some(Ok(_)) => true,
        Some(Err(e)) => {
            w::banner(ui, Tone::Error, |ui| match e {
                VariantsError::NoAnnotation(_) => ui.label(tr.t("variants-no-csq")),
                VariantsError::OtherAssembly(_) => ui.label(tr.t("variants-assembly")),
                VariantsError::Io(e) => ui.label(e.to_string()),
            });
            false
        }
        None => {
            let read = source.progress.read.load(Ordering::Relaxed);
            let name = tr.t("variants-reading");
            ui.label(&name);
            w::progress(ui, read as f32 / source.size.max(1) as f32, &name);
            w::small(ui, &tr.t("variants-reading-text"));
            ctx.request_repaint_after(Duration::from_millis(200));
            false
        }
    }
}

pub(crate) fn show(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let Some(o) = &mut app.opened else { return };
    w::title(ui, &tr.t("tab-variants"), "");
    let state = &mut o.variants;
    if !ready(ui, tr, state, s) {
        return;
    }
    let Some(Ok(all)) = state.source.as_ref().and_then(|x| x.answer.as_ref()) else {
        return;
    };
    search(ui, tr, Has::of(all), &mut state.filter);
    if state.shown.as_ref().is_none_or(|(f, _)| *f != state.filter) {
        state.shown = Some((state.filter.clone(), choose(all, &state.filter)));
    }
    let shown = state.shown.as_ref().map_or(&[][..], |(_, l)| l);
    let args = [
        ("shown", &*tr.count(shown.len() as u64)),
        ("all", &*tr.count(all.list.len() as u64)),
        ("total", &*tr.count(all.total)),
    ];
    let mut count = tr.f("variants-count", &args);
    if all.filtered > 0 {
        let args = [("n", &*tr.count(all.filtered))];
        count = format!("{count} {}", tr.f("variants-filtered", &args));
    }
    w::small(ui, &count);
    if shown.iter().any(|i| weak(&all.list[*i])) {
        legend(ui, tr);
    }
    let last = [(tr.t("variant-genotype"), 0.13)];
    let open = table(ui, tr, &last, shown, &mut state.picked, |i| {
        let v = &all.list[i];
        (v, vec![Cell::copies(tr, v)])
    });
    if let Some(r) = open {
        crate::map::jump(o, r);
    }
}

/// Der Genotyp ist schwach belegt.
pub(crate) fn weak(v: &Variant) -> bool {
    v.support() == Support::Weak
}

/// Erklärt den gestrichelten Ring vor einem Genotyp.
pub(crate) fn legend(ui: &mut Ui, tr: Tr) {
    ui.horizontal(|ui| {
        w::certainty(ui, Certainty::None, &tr.t("uncertain"));
        w::small(ui, &format!("{} {}", tr.t("variants-unsure"), rule(tr)));
    });
}

/// Die Grenzen, unter denen ein Genotyp als unsicher gilt.
pub(crate) fn rule(tr: Tr) -> String {
    let args = [
        ("depth", &*variants::MIN_DEPTH.to_string()),
        ("quality", &*variants::MIN_QUALITY.to_string()),
        ("share", &*tr.number(variants::MIN_SHARE * 100.0, 0)),
    ];
    tr.f("variants-weak", &args)
}

/// Zelle einer Probe: der Genotyp, bei schwacher Beleglage mit gestricheltem Ring.
pub(crate) struct Cell {
    text: String,
    weak: bool,
}

impl Cell {
    pub fn text(text: String) -> Cell {
        Cell { text, weak: false }
    }

    pub fn copies(tr: Tr, v: &Variant) -> Cell {
        Cell {
            text: zygosity(tr, v),
            weak: weak(v),
        }
    }
}

/// Suchfeld über der Liste, daneben die Auswahl, die im Menüband gilt.
pub(crate) fn search(ui: &mut Ui, tr: Tr, has: Has, f: &mut Filter) {
    ui.horizontal_wrapped(|ui| {
        let hint = tr.t("variants-search");
        ui.add(
            egui::TextEdit::singleline(&mut f.query)
                .hint_text(hint.clone())
                .margin(egui::Margin::symmetric(8, 5))
                .desired_width(200.0),
        )
        .accessible_name(hint);
        let mut now = tr.t(f.choice.label());
        if f.rare && has.frequency {
            now += &format!(" · {}", tr.t("variants-rare"));
        }
        w::small(ui, &tr.f("variants-now", &[("what", &now)]));
    });
}

/// Welche Angaben die Annotation enthält; ohne sie geht der Filter dazu nicht.
#[derive(Clone, Copy, Default)]
pub(crate) struct Has {
    clinvar: bool,
    frequency: bool,
}

impl Has {
    pub fn of(v: &Variants) -> Has {
        Has {
            clinvar: v.has_clinvar,
            frequency: v.has_frequency,
        }
    }

    /// Ein Vergleich braucht die Angabe auf beiden Seiten.
    pub fn and(self, other: Has) -> Has {
        Has {
            clinvar: self.clinvar && other.clinvar,
            frequency: self.frequency && other.frequency,
        }
    }
}

impl Choice {
    /// Spalten im Menüband.
    const COLUMNS: [[Choice; 2]; 2] = [
        [Choice::Pathogenic, Choice::High],
        [Choice::Protein, Choice::All],
    ];

    fn label(self) -> &'static str {
        match self {
            Choice::Pathogenic => "variants-pathogenic",
            Choice::High => "variants-high",
            Choice::Protein => "variants-protein",
            Choice::All => "variants-all",
        }
    }
}

/// Die Filter als Gruppe im Menüband; `has` fehlt, solange keine Liste da ist. Gibt den neuen
/// Filter zurück, wenn einer angeklickt wurde.
pub(crate) fn filters(ui: &mut Ui, tr: Tr, has: Option<Has>, f: &Filter) -> Option<Filter> {
    let mut new = f.clone();
    let any = has.is_some();
    let has = has.unwrap_or_default();
    for two in Choice::COLUMNS {
        crate::ribbon::choices(ui, |ui| {
            for c in two {
                let on = any && (c != Choice::Pathogenic || has.clinvar);
                let r = ui.add_enabled(on, egui::RadioButton::new(f.choice == c, tr.t(c.label())));
                if r.clicked() {
                    new.choice = c;
                }
                let hint = match c {
                    Choice::Pathogenic => "variants-pathogenic-hint",
                    Choice::High => "variants-high-hint",
                    _ => continue,
                };
                r.on_hover_text(tr.t(hint));
            }
        });
    }
    crate::ribbon::choices(ui, |ui| {
        let mut rare = f.rare && (has.frequency || !any);
        let label = tr.t("variants-rare");
        let r = ui.add_enabled(has.frequency, egui::Checkbox::new(&mut rare, label));
        if r.changed() {
            new.rare = rare;
        }
        r.on_hover_text(tr.t("variants-rare-hint"));
    });
    (new != *f).then_some(new)
}

/// Spalten der Variante: Überschrift und Breite; die Genotypen der Proben folgen.
const COLUMNS: [(&str, f32); 6] = [
    ("variants-col-gene", 0.13),
    ("variants-col-place", 0.16),
    ("variants-col-change", 0.16),
    ("variant-effect", 0.20),
    ("variant-frequency", 0.13),
    ("ClinVar", 0.13),
];

/// Tabelle der Zeilen `shown`; `row` liefert zu einer Zeile die Variante und ihre Genotypen.
/// Ein Doppelklick gibt die Stelle für die Karte zurück.
pub(crate) fn table<'a>(
    ui: &mut Ui,
    tr: Tr,
    genotypes: &[(String, f32)],
    shown: &[usize],
    picked: &mut Option<usize>,
    row: impl Fn(usize) -> (&'a Variant, Vec<Cell>),
) -> Option<Region> {
    if shown.is_empty() {
        w::muted(ui, &tr.t("variants-empty"));
        return None;
    }
    w::sheet(ui, |ui| rows(ui, tr, genotypes, shown, picked, row))
}

fn rows<'a>(
    ui: &mut Ui,
    tr: Tr,
    genotypes: &[(String, f32)],
    shown: &[usize],
    picked: &mut Option<usize>,
    row: impl Fn(usize) -> (&'a Variant, Vec<Cell>),
) -> Option<Region> {
    let p = palette(ui);
    let g = Genome::grch38();
    let widths: Vec<f32> = COLUMNS
        .iter()
        .map(|c| c.1)
        .chain(genotypes.iter().map(|c| c.1))
        .collect();
    let whole: f32 = widths.iter().sum();
    // Schreibt in eine Spalte; was nicht hineinpasst, endet mit „…“.
    let cell = |ui: &Ui, row: Rect, column: usize, text: &str, font: FontId, c: Color32| {
        let unit = (row.width() - 8.0) / whole;
        let left = row.left() + 8.0 + widths[..column].iter().sum::<f32>() * unit;
        let right = left + widths[column] * unit - 8.0;
        let area = Rect::from_x_y_ranges(left..=right, row.y_range());
        let q = ui.painter().with_clip_rect(area.intersect(ui.clip_rect()));
        let mut job = egui::text::LayoutJob::simple_singleline(text.into(), font, c);
        job.wrap = egui::text::TextWrapping::truncate_at_width(area.width());
        let line = ui.painter().layout_job(job);
        let at = pos2(left, row.center().y - line.size().y / 2.0);
        q.galley(at, line, c);
    };
    ui.spacing_mut().item_spacing.y = 0.0;
    let (head, _) = ui.allocate_exact_size(vec2(ui.available_width(), ROW), Sense::hover());
    let names = COLUMNS.iter().map(|(key, _)| match *key {
        "ClinVar" => (*key).to_string(),
        key => tr.t(key),
    });
    let names = names.chain(genotypes.iter().map(|c| c.0.clone()));
    for (i, name) in names.enumerate() {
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
            w::page_keys(ui);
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
                let (v, copies) = row(i);
                let r = place(n);
                let resp = ui.interact(r, ui.scope_id().with(i), Sense::click());
                let on = *picked == Some(i);
                let position = format!(
                    "{}:{}",
                    g.contigs[v.contig].name,
                    thousands(u64::from(v.pos))
                );
                let what = what(v);
                let effect = consequence(tr, &v.consequence);
                let known = clinvar(tr, v);
                resp.widget_info(|| {
                    let mut name = format!("{} {position} {what}, {effect}, {known}", v.gene);
                    for (c, (sample, _)) in copies.iter().zip(genotypes) {
                        if c.weak {
                            name = format!("{name}, {sample}: {}", tr.t("uncertain"));
                        }
                    }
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
                for (k, c) in copies.iter().enumerate() {
                    let column = COLUMNS.len() + k;
                    let mut area = r;
                    if c.weak {
                        let unit = (r.width() - 8.0) / whole;
                        let left = r.left() + 8.0 + widths[..column].iter().sum::<f32>() * unit;
                        let at = pos2(left + 5.0, r.center().y);
                        w::paint_certainty(ui, ui.painter(), at, 4.5, Certainty::None);
                        area = r.translate(vec2(14.0, 0.0));
                    }
                    cell(ui, area, column, &c.text, sans(13.0), muted);
                }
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
