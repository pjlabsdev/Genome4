//! Alle Handlungen der App an einer Stelle. Menüband, Titelleiste, Statusleiste, Tasten und
//! Suche rufen dieselben auf; ob eine gerade geht und warum nicht, steht nur hier.

use crate::app::{App, FilePage};
use crate::icons::Icon;
use crate::sample::Tab;
use crate::variants::annotated;
use crate::work::Pick;
use eframe::egui::{Context, Key, KeyboardShortcut, Modifiers, ViewportCommand};
use genome_engine::genes::Region;
use genome_engine::launch;
use genome_engine::library::{Sample, Theme};
use genome_engine::run::{self, Run};
use std::path::PathBuf;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Cmd {
    File(FilePage),
    OpenFolder,
    Start,
    Stop,
    Report,
    Folder,
    View(Tab),
    AllFindings,
    ToolPage,
    /// Zeigt die gewählte Variante oder den Ort des gewählten Befunds auf der Karte.
    OnMap,
    MapWhole,
    MapBack,
    ZoomIn,
    ZoomOut,
    /// Breite des Ausschnitts in Basen; 0: das ganze Chromosom.
    Span(u32),
    Next,
    Previous,
    Panel,
    Ribbon,
    Theme,
    Find,
    Keys,
    Quit,
}

pub(crate) const ALL: [Cmd; 35] = [
    Cmd::File(FilePage::New),
    Cmd::OpenFolder,
    Cmd::Start,
    Cmd::Stop,
    Cmd::View(Tab::Analysis),
    Cmd::View(Tab::Findings),
    Cmd::View(Tab::Variants),
    Cmd::View(Tab::Map),
    Cmd::View(Tab::Compare),
    Cmd::View(Tab::Report),
    Cmd::View(Tab::Log),
    Cmd::Report,
    Cmd::Folder,
    Cmd::AllFindings,
    Cmd::ToolPage,
    Cmd::OnMap,
    Cmd::MapWhole,
    Cmd::MapBack,
    Cmd::ZoomIn,
    Cmd::ZoomOut,
    Cmd::Span(0),
    Cmd::Span(1_000_000),
    Cmd::Span(50_000),
    Cmd::Span(100),
    Cmd::Next,
    Cmd::Previous,
    Cmd::Panel,
    Cmd::Ribbon,
    Cmd::Theme,
    Cmd::Keys,
    Cmd::File(FilePage::Start),
    Cmd::File(FilePage::Info),
    Cmd::File(FilePage::Data),
    Cmd::File(FilePage::Settings),
    Cmd::Quit,
];

impl Cmd {
    pub fn icon(self) -> Icon {
        match self {
            Cmd::File(p) => p.icon(),
            Cmd::OpenFolder => Icon::Open,
            Cmd::Start => Icon::Start,
            Cmd::Stop => Icon::Stop,
            Cmd::Report => Icon::Report,
            Cmd::Folder => Icon::Folder,
            Cmd::View(t) => t.icon(),
            Cmd::AllFindings => Icon::Findings,
            Cmd::ToolPage => Icon::WebPage,
            Cmd::OnMap => Icon::Map,
            Cmd::MapWhole => Icon::Map,
            Cmd::MapBack => Icon::Left,
            Cmd::ZoomIn => Icon::ZoomIn,
            Cmd::ZoomOut => Icon::ZoomOut,
            Cmd::Span(0) => Icon::Fit,
            Cmd::Span(1_000_000) => Icon::Level1,
            Cmd::Span(50_000) => Icon::Level2,
            Cmd::Span(_) => Icon::Level3,
            Cmd::Next => Icon::Right,
            Cmd::Previous => Icon::Left,
            Cmd::Panel => Icon::Panel,
            Cmd::Ribbon => Icon::Up,
            Cmd::Theme => Icon::Dark,
            Cmd::Find => Icon::Find,
            Cmd::Keys => Icon::Keyboard,
            Cmd::Quit => Icon::Close,
        }
    }

    /// Schlüssel der Aufschrift.
    pub fn label(self) -> &'static str {
        match self {
            Cmd::File(p) => p.label(),
            Cmd::OpenFolder => "open-folder",
            Cmd::Start => "start",
            Cmd::Stop => "stop",
            Cmd::Report => "open-report",
            Cmd::Folder => "show-folder",
            Cmd::View(t) => t.label(),
            Cmd::AllFindings => "all-findings",
            Cmd::ToolPage => "open-page",
            Cmd::OnMap => "show-on-map",
            Cmd::MapWhole => "map-whole",
            Cmd::MapBack => "map-back",
            Cmd::ZoomIn => "zoom-in",
            Cmd::ZoomOut => "zoom-out",
            Cmd::Span(0) => "span-chromosome",
            Cmd::Span(1_000_000) => "span-genes",
            Cmd::Span(50_000) => "span-reads",
            Cmd::Span(_) => "span-bases",
            Cmd::Next => "next-sample",
            Cmd::Previous => "previous-sample",
            Cmd::Panel => "properties",
            Cmd::Ribbon => "ribbon-close",
            Cmd::Theme => "dark-mode",
            Cmd::Find => "cmd-open",
            Cmd::Keys => "keys",
            Cmd::Quit => "quit",
        }
    }

    /// Schlüssel der Erklärung, wo die Aufschrift nicht reicht.
    fn hint(self) -> Option<&'static str> {
        Some(match self {
            Cmd::Stop => "stop-hint",
            Cmd::Report => "open-report-hint",
            Cmd::Span(0) => "span-chromosome-hint",
            Cmd::Span(1_000_000) => "span-genes-hint",
            Cmd::Span(50_000) => "span-reads-hint",
            Cmd::Span(_) => "span-bases-hint",
            Cmd::Panel => "properties-hint",
            Cmd::Find => "cmd-hint",
            Cmd::File(FilePage::New) => "drop-text",
            Cmd::File(FilePage::Data) => "data-text",
            Cmd::OpenFolder => "open-folder-hint",
            _ => return None,
        })
    }

    pub fn shortcut(self) -> Option<KeyboardShortcut> {
        let cmd = |k| Some(KeyboardShortcut::new(Modifiers::COMMAND, k));
        match self {
            Cmd::File(FilePage::New) => cmd(Key::N),
            Cmd::OpenFolder => cmd(Key::O),
            Cmd::Report => cmd(Key::P),
            // In der Reihenfolge der Arbeit, wie die Register.
            Cmd::View(Tab::Analysis) => cmd(Key::Num1),
            Cmd::View(Tab::Findings) => cmd(Key::Num2),
            Cmd::View(Tab::Variants) => cmd(Key::Num3),
            Cmd::View(Tab::Map) => cmd(Key::Num4),
            Cmd::View(Tab::Compare) => cmd(Key::Num5),
            Cmd::View(Tab::Report) => cmd(Key::Num6),
            Cmd::View(Tab::Log) => cmd(Key::Num7),
            Cmd::Find => cmd(Key::K),
            Cmd::File(FilePage::Settings) => cmd(Key::Comma),
            Cmd::Panel => cmd(Key::I),
            Cmd::Ribbon => cmd(Key::F1),
            Cmd::Next => cmd(Key::PageDown),
            Cmd::Previous => cmd(Key::PageUp),
            Cmd::Keys => Some(KeyboardShortcut::new(Modifiers::NONE, Key::F1)),
            _ => None,
        }
    }
}

/// Tasten, wie sie auf der Tastatur dieses Systems stehen.
pub(crate) fn keys_text(ctx: &Context, s: &KeyboardShortcut) -> String {
    ctx.format_shortcut(s)
}

/// Der Gesamtbericht, wenn es ihn gibt.
pub(crate) fn overall_report(s: &Sample) -> Option<PathBuf> {
    let html = s.run.as_ref()?.overall.html.as_ref()?;
    run::resolve(&s.dir, html).filter(|p| p.is_file())
}

impl App {
    /// Zustand für eingerastete Knöpfe.
    pub(crate) fn is_on(&self, c: Cmd) -> bool {
        match c {
            Cmd::View(t) => self.view() == Some(t),
            Cmd::AllFindings => self.opened.as_ref().is_some_and(|o| o.tool.is_none()),
            Cmd::MapWhole => self.opened.as_ref().is_some_and(|o| o.map.span().is_none()),
            Cmd::Panel => !self.library.settings.panel_closed,
            _ => false,
        }
    }

    /// `Err`: Schlüssel des Grunds, warum es gerade nicht geht.
    pub(crate) fn gate(&self, c: Cmd) -> Result<(), &'static str> {
        let ok = |yes: bool, why: &'static str| if yes { Ok(()) } else { Err(why) };
        let s = self.current();
        let sample = || s.as_ref().ok_or("no-sample-open");
        let map = || {
            sample()?;
            let o = self.opened.as_ref().ok_or("no-sample-open")?;
            ok(self.view() == Some(Tab::Map), "gate-map")?;
            Ok(o)
        };
        match c {
            Cmd::Start => {
                let s = sample()?;
                ok(!s.alive && !self.children.contains(&s.dir), "gate-running")?;
                ok(!self.other_runs(&s.dir), "gate-other-runs")?;
                ok(s.file.is_some(), "start-no-input")?;
                let all = |r: &Run| r.complete() && r.skipped() == 0;
                ok(!s.run.as_ref().is_some_and(all), "gate-complete")?;
                ok(self.program.is_some(), "program-missing")
            }
            Cmd::Stop => {
                let s = sample()?;
                ok(s.alive, "gate-not-running")?;
                ok(!launch::cancel_requested(&s.dir), "stopping")
            }
            Cmd::Report => ok(overall_report(sample()?).is_some(), "gate-no-report"),
            Cmd::Folder | Cmd::View(_) | Cmd::File(FilePage::Info) => sample().map(|_| ()),
            Cmd::AllFindings => {
                sample()?;
                let any = self.opened.as_ref().is_some_and(|o| !o.parts.is_empty());
                ok(any, "findings-none")
            }
            Cmd::OnMap => {
                sample()?;
                ok(self.picked_place().is_some(), "gate-no-place")
            }
            Cmd::ToolPage => ok(self.tool_page().is_some(), "gate-no-tool"),
            Cmd::MapWhole => map().map(|_| ()),
            Cmd::MapBack => ok(map()?.map.can_go_back(), "gate-no-way-back"),
            Cmd::ZoomIn | Cmd::ZoomOut | Cmd::Span(_) => {
                ok(map()?.map.span().is_some(), "gate-region")
            }
            Cmd::Next | Cmd::Previous => ok(self.samples.len() > 1, "gate-one-sample"),
            _ => Ok(()),
        }
    }

    /// Ort dessen, was in der offenen Ansicht gewählt ist.
    fn picked_place(&self) -> Option<Region> {
        let o = self.opened.as_ref()?;
        match self.view()? {
            Tab::Findings => {
                let (step, i) = o.picked.as_ref()?;
                let l = o.parts.iter().find(|l| l.step == *step)?;
                let part = l.part.as_ref().ok()?;
                Some(crate::map::gene_of(&part.tool, part.findings.get(*i)?)?.region())
            }
            Tab::Variants => Some(o.variants.picked()?.region()),
            Tab::Compare if o.compare.shows_variants() => {
                Some(o.compare.picked(&o.variants)?.region())
            }
            _ => None,
        }
    }

    /// Der nächste Schritt auf dem Weg von der Datei zum Bericht, von der offenen Ansicht aus.
    pub(crate) fn next_step(&self) -> Option<Cmd> {
        let s = self.current()?;
        let results = self.opened.as_ref().is_some_and(|o| !o.parts.is_empty());
        let start = || self.gate(Cmd::Start).is_ok().then_some(Cmd::Start);
        match self.view()? {
            Tab::Analysis | Tab::Log => {
                let done = s.run.as_ref().is_some_and(Run::complete);
                let start = if done { None } else { start() };
                start.or(results.then_some(Cmd::View(Tab::Findings)))
            }
            Tab::Findings if !results => Some(Cmd::View(Tab::Analysis)),
            Tab::Findings if annotated(&s).is_some() => Some(Cmd::View(Tab::Variants)),
            Tab::Findings | Tab::Variants | Tab::Map | Tab::Compare => Some(Cmd::View(Tab::Report)),
            Tab::Report => {
                let open = self.gate(Cmd::Report).is_ok().then_some(Cmd::Report);
                open.or_else(start)
            }
        }
    }

    pub(crate) fn run(&mut self, ctx: &Context, c: Cmd) {
        if self.gate(c).is_err() {
            return;
        }
        match c {
            Cmd::File(p) => self.show_file(p),
            Cmd::OpenFolder => {
                let title = self.tr().t("open-folder");
                self.work.pick(Pick::SampleFolder, &title, None);
            }
            Cmd::Start => {
                if let Some(s) = self.current() {
                    self.file = None;
                    self.start(&s);
                }
            }
            Cmd::Stop => {
                if let Some(s) = self.current() {
                    self.cancel(&s);
                }
            }
            Cmd::Report => {
                if let Some(p) = self.current().and_then(|s| overall_report(&s)) {
                    self.open_external(p);
                }
            }
            Cmd::Folder => {
                if let Some(s) = self.current() {
                    self.open_external(&s.dir);
                }
            }
            Cmd::ToolPage => {
                if let Some(p) = self.tool_page() {
                    self.open_external(p);
                }
            }
            Cmd::OnMap => {
                if let (Some(r), Some(o)) = (self.picked_place(), &mut self.opened) {
                    crate::map::jump(o, r);
                }
            }
            Cmd::View(t) => {
                self.file = None;
                if let Some(o) = &mut self.opened {
                    o.tab = Some(t);
                }
            }
            Cmd::AllFindings => {
                self.file = None;
                if let Some(o) = &mut self.opened {
                    o.tab = Some(Tab::Findings);
                    o.tool = None;
                }
            }
            Cmd::MapWhole | Cmd::MapBack | Cmd::ZoomIn | Cmd::ZoomOut | Cmd::Span(_) => {
                let Some(o) = &mut self.opened else { return };
                match c {
                    Cmd::MapWhole => o.map.whole(),
                    Cmd::MapBack => o.map.back(),
                    Cmd::ZoomIn => o.map.zoom_by(0.4),
                    Cmd::ZoomOut => o.map.zoom_by(2.5),
                    Cmd::Span(n) => o.map.set_span(if n == 0 { f64::MAX } else { f64::from(n) }),
                    _ => {}
                }
            }
            Cmd::Next | Cmd::Previous => {
                let n = self.samples.len();
                let now = self.opened.as_ref().map(|o| &o.dir);
                let at = self.samples.iter().position(|s| Some(&s.dir) == now);
                let step = if c == Cmd::Next { 1 } else { n - 1 };
                let dir = self.samples[(at.unwrap_or(0) + step) % n].dir.clone();
                self.select(&dir);
            }
            Cmd::Panel | Cmd::Ribbon | Cmd::Theme => {
                let s = &mut self.library.settings;
                match c {
                    Cmd::Panel => s.panel_closed = !s.panel_closed,
                    Cmd::Ribbon => s.ribbon_closed = !s.ribbon_closed,
                    _ if ctx.global_style().visuals.dark_mode => s.theme = Theme::Light,
                    _ => s.theme = Theme::Dark,
                }
                self.settings_changed(ctx);
            }
            Cmd::Find => self.command = Some(Default::default()),
            Cmd::Keys => self.keys = !self.keys,
            Cmd::Quit => ctx.send_viewport_cmd(ViewportCommand::Close),
        }
    }

    /// Text für den Hinweis am Zeiger: Name, Tasten, Erklärung oder der Grund, warum es nicht geht.
    pub(crate) fn tip(&self, ctx: &Context, c: Cmd) -> String {
        let tr = self.tr();
        let mut t = tr.t(self.label_of(c));
        if let Some(k) = c.shortcut() {
            t += &format!(" ({})", keys_text(ctx, &k));
        }
        match (self.gate(c), c.hint()) {
            (Err(why), _) => t += &format!("\n{}", tr.t(why)),
            (_, Some(h)) => t += &format!("\n{}", tr.t(h)),
            _ => {}
        }
        t
    }

    /// Manche Aufschrift hängt vom Zustand ab.
    pub(crate) fn label_of(&self, c: Cmd) -> &'static str {
        match c {
            Cmd::Start if self.current().is_some_and(|s| s.run.is_some()) => "continue",
            Cmd::Ribbon if self.library.settings.ribbon_closed => "ribbon-open-again",
            _ => c.label(),
        }
    }

    pub(crate) fn shortcuts(&mut self, ctx: &Context) {
        // Mit mehr Zusatztasten zuerst gäbe es hier nicht: jede Taste kommt nur einmal vor.
        let hit = ALL.into_iter().chain([Cmd::Find]).find(|c| {
            c.shortcut()
                .is_some_and(|k| ctx.input_mut(|i| i.consume_shortcut(&k)))
        });
        let find = KeyboardShortcut::new(Modifiers::COMMAND, Key::F);
        let hit = hit.or_else(|| {
            ctx.input_mut(|i| i.consume_shortcut(&find))
                .then_some(Cmd::Find)
        });
        if let Some(c) = hit {
            if c == Cmd::Find && self.command.is_some() {
                self.command = None;
            } else {
                self.run(ctx, c);
            }
        }
    }
}
