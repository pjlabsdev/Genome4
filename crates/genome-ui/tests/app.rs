//! Bedient die App ohne Bildschirm, mit echten Berichten von GIAB HG002.
//!
//! Mit `GENOME_APP_BILDER=ORDNER` legt jeder Test zusätzlich Bilder ab (hell und dunkel); dafür
//! braucht es eine Grafikausgabe, auch eine rein rechnende.

use eframe::egui::accesskit::Role;
use egui_kittest::Harness;
use egui_kittest::kittest::{NodeT, Queryable};
use genome_engine::library::{Library, Settings, Theme};
use genome_engine::text::Lang;
use genome_ui::App;
use genome_ui::work::{Answer, Desktop, Pick};
use std::cell::Cell;
use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

mod kaputt;

struct Home(PathBuf);

impl Home {
    fn new(name: &str) -> Home {
        let d = std::env::temp_dir().join(format!("genome app {name} {}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("samples")).unwrap();
        Home(d)
    }

    fn sample(&self, name: &str) -> PathBuf {
        let d = self.0.join("samples").join(name);
        std::fs::create_dir_all(&d).unwrap();
        d
    }
}

impl Drop for Home {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../genome-engine/tests/daten")
}

fn write(dir: &Path, name: &str, text: &str) {
    std::fs::write(dir.join(name), text).unwrap();
}

/// Fertige Probe mit drei echten Berichten und einem gescheiterten Schritt.
fn finished(home: &Home) -> PathBuf {
    let d = home.sample("HG002");
    for t in ["apoe", "kir", "hla"] {
        std::fs::create_dir_all(d.join(t)).unwrap();
        std::fs::copy(
            data().join(format!("{t}.report.json")),
            d.join(t).join("HG002.report.json"),
        )
        .unwrap();
    }
    write(&d, "HG002.genome.html", "<!doctype html>");
    write(
        &d,
        "apoe/HG002.json",
        r#"{"sites":[{"id":"rs429358","pos_grch38":44908684,"genotype":"T/T","pl":[0,123,1701],"gq":99,
        "depth":48,"ref_count":48,"alt_count":0,"mean_qual":36.7}]}"#,
    );
    let step = |id: &str, en: &str, de: &str, tool: &str, min: u32| {
        format!(
            r#"{{"id":"{id}","name":{{"en":"{en}","de":"{de}"}},"tool":"{tool}","version":"1.0.0",
            "state":"done","started":"2026-12-24T09:00:00Z","finished":"2026-12-24T09:{min:02}:12Z",
            "files":{{"report":"{id}/HG002.report.json"}}}}"#
        )
    };
    let run = format!(
        r#"{{"schema":"genome.run.v1","sample":"HG002","assembly":"GRCh38","state":"done",
        "started":"2026-12-24T09:00:00Z","finished":"2026-12-24T09:09:00Z",
        "overall":{{"html":"HG002.genome.html"}},
        "steps":[{},{},{},
        {{"id":"lpa","name":{{"en":"Lipoprotein(a)","de":"Lipoprotein(a)"}},"tool":"lpa-wgs","version":"1.0.0","state":"failed",
          "error":{{"code":"LPA_TEST","message":{{"en":"Too few reads.","de":"Zu wenige Reads."}},
          "cause":{{"en":"The BAM holds no reads on chromosome 6.","de":"Die BAM enthält keine Lesungen auf Chromosom 6."}},
          "action":{{"en":"Use the complete BAM.","de":"Verwende die ganze BAM."}}}}}}]}}"#,
        step("apoe", "APOE", "APOE", "apoe-wgs", 1),
        step("hla", "HLA typing", "HLA-Typisierung", "hla-wgs", 6),
        step("kir", "KIR typing", "KIR-Typisierung", "kir-wgs", 2),
    );
    write(&d, "run.json", &run);
    write(
        &d,
        "run.log.jsonl",
        &(0..300)
            .map(|i| {
                format!(
                    "{{\"time\":\"2026-12-24T09:{:02}:{:02}.000Z\",\"t_ms\":{i},\"tool\":\"genome\",\"level\":\"{}\",\"code\":\"HLA_READS\",\"msg\":\"Reads collected\",\"fields\":{{\"n\":{i}}}}}\n",
                    i / 60, i % 60, if i == 7 { "warn" } else { "info" }
                )
            })
            .collect::<String>(),
    );
    let bam = data().join("apoe_hg002.bam");
    let sample = serde_input(&bam);
    write(&d, "sample.json", &sample);
    d
}

fn serde_input(bam: &Path) -> String {
    format!(
        r#"{{"schema":"genome.sample.v1","name":"HG002","created":1798102863,"input":{{"kind":"bam","path":{:?}}}}}"#,
        bam.display().to_string()
    )
}

/// Laufende Probe; die Sperre gehört dem Rückgabewert.
fn running(home: &Home) -> std::fs::File {
    let d = home.sample("HG003");
    write(
        &d,
        "run.json",
        r#"{"schema":"genome.run.v1","sample":"HG003","assembly":"GRCh38","state":"running","started":"2026-12-24T09:00:00Z",
        "steps":[
        {"id":"fq2bam","name":{"en":"Alignment","de":"Ausrichten"},"tool":"genome","version":"4.0.0","state":"running","started":"2026-12-24T09:00:00Z",
         "progress":{"stage":"Aligning reads","done":310,"total":620,"unit":"reads","eta_s":5400}},
        {"id":"call","name":{"en":"Small variants","de":"Kleine Varianten"},"tool":"call-wgs","state":"waiting","needs":["fq2bam"]},
        {"id":"hla","name":{"en":"HLA typing","de":"HLA-Typisierung"},"tool":"hla-wgs","state":"waiting"},
        {"id":"anno","name":{"en":"Annotation","de":"Annotation"},"tool":"anno-wgs","state":"skipped","reason":{"en":"The annotation cache is missing.","de":"Der Annotationsspeicher fehlt."}}]}"#,
    );
    let f = std::fs::File::create(d.join("run.lock")).unwrap();
    f.lock().unwrap();
    f
}

fn pictures() -> Option<PathBuf> {
    std::env::var_os("GENOME_APP_BILDER").map(PathBuf::from)
}

/// Steht für Dateidialoge und fremde Programme: antwortet reihum mit Abbruch, einem Pfad, den es
/// nicht gibt, und dem Ordner des Tests. So gehen alle Systeme denselben Weg.
struct NoDesktop {
    home: PathBuf,
    asked: Cell<usize>,
}

impl Desktop for NoDesktop {
    fn pick(&self, _: Pick, title: &str, _: Option<(&str, &[&str])>) -> Answer {
        assert!(!title.is_empty());
        let n = self.asked.replace(self.asked.get() + 1);
        let answer = match n % 3 {
            0 => None,
            1 => Some(vec![self.home.join("gibt es nicht")]),
            _ => Some(vec![self.home.clone()]),
        };
        Box::pin(async move { answer })
    }

    fn open(&self, target: &OsStr) -> Result<(), String> {
        Err(format!("{} not opened", target.to_string_lossy()))
    }
}

fn open(home: &Home, settings: Settings, lang: Lang, size: [f32; 2]) -> Harness<'static, App> {
    let mut lib = Library::open(home.0.clone());
    let settings_theme = settings.theme;
    lib.settings = settings;
    let mut b = Harness::builder()
        .with_size(size)
        .with_max_steps(60)
        .with_step_dt(0.1);
    if settings_theme == Theme::Light {
        b = b.with_theme(eframe::egui::Theme::Light);
    }
    if pictures().is_some() {
        b = b.wgpu().with_pixels_per_point(2.0);
    }
    let desktop = NoDesktop {
        home: home.0.clone(),
        asked: Cell::new(0),
    };
    b.build_eframe(move |cc| App::new(&cc.egui_ctx, lib, lang, Box::new(desktop)))
}

/// Wartet auf die Nebenfäden der App.
fn wait(h: &mut Harness<'_, App>, label: &str) {
    let end = Instant::now() + Duration::from_secs(60);
    while h.query_all_by_label_contains(label).next().is_none() {
        assert!(Instant::now() < end, "„{label}“ erscheint nicht");
        std::thread::sleep(Duration::from_millis(20));
        h.step();
    }
    h.run_steps(3);
}

fn picture(h: &mut Harness<'_, App>, name: &str) {
    let Some(dir) = pictures() else { return };
    std::fs::create_dir_all(&dir).unwrap();
    h.run_steps(2);
    h.render()
        .unwrap()
        .save(dir.join(format!("{name}.png")))
        .unwrap();
}

/// Ein Knopf; dieselbe Aufschrift kann daneben als Text stehen.
fn press(h: &mut Harness<'_, App>, name: &str) {
    h.get_by(|n| {
        n.label().as_deref() == Some(name)
            && matches!(n.role(), Role::Button | Role::RadioButton | Role::Tab)
    })
    .click();
}

/// Register im Menüband oder Seite im Bereich „Datei“.
fn tab(h: &mut Harness<'_, App>, name: &str) {
    h.get_by(|n| n.label().as_deref() == Some(name) && n.role() == Role::Tab)
        .click();
}

/// Ein Programm ist da, wird in diesen Tests aber nie gebraucht.
fn some_program(home: &Home) -> Settings {
    let p = home.0.join("genome");
    std::fs::write(&p, b"").unwrap();
    Settings {
        program: Some(p),
        ..Settings::default()
    }
}

fn no_program() -> Settings {
    Settings {
        program: Some("gibt-es-nicht".into()),
        ..Settings::default()
    }
}

#[test]
fn findings_of_all_tools_and_one_result_in_both_languages() {
    let home = Home::new("befunde");
    finished(&home);
    let _lock = running(&home);
    for (lang, theme, code) in [
        (Lang::En, Theme::Light, "en"),
        (Lang::De, Theme::Dark, "de"),
    ] {
        let set = Settings {
            theme,
            ..some_program(&home)
        };
        let mut h = open(&home, set, lang, [1360.0, 860.0]);
        wait(&mut h, "HG002");
        // Die laufende Probe steht oben und ist offen.
        wait(
            &mut h,
            if lang == Lang::En {
                "You can close this window"
            } else {
                "Du kannst dieses Fenster schließen"
            },
        );
        picture(&mut h, &format!("lauf-{code}"));
        h.get_by_label_contains("HG002,").click();
        wait(&mut h, "ε2/ε3");
        h.get_by_label_contains("A*01:01:01:01");
        picture(&mut h, &format!("befunde-{code}"));
        let say = |en: &'static str, de: &'static str| if lang == Lang::En { en } else { de };
        // Ein Klick auf einen Befund zeigt rechts seine Einzelheiten.
        h.get_by_label_contains("A*01:01:01:01").click();
        h.run_steps(3);
        press(
            &mut h,
            say("Show HLA-A on the map", "HLA-A auf der Karte zeigen"),
        );
        h.run_steps(3);
        h.get_by_label_contains(say("Map of chr6:29,9", "Karte von chr6:29,9"));
        tab(&mut h, say("Findings", "Befunde"));
        h.run_steps(3);
        // Messwerte, Herkunft und Validierung; von dort zu den Reads der Stelle.
        h.get_by_label_contains("rs429358").click();
        h.run_steps(3);
        h.get_by_label("0, 123, 1701");
        h.get_by_label(say("Origin", "Herkunft"));
        picture(&mut h, &format!("beweis-{code}"));
        press(
            &mut h,
            say(
                "Show the reads at chr19:44,908,684",
                "Reads bei chr19:44,908,684 zeigen",
            ),
        );
        h.run_steps(3);
        h.get_by_label_contains(say("Map of chr19:44,908,6", "Karte von chr19:44,908,6"));
        tab(&mut h, say("Findings", "Befunde"));
        h.run_steps(3);
        press(
            &mut h,
            say(
                "HLA typing: Full result",
                "HLA-Typisierung: Ganzes Ergebnis",
            ),
        );
        h.run_steps(3);
        picture(&mut h, &format!("hla-{code}"));
        h.get_all_by_label(say("All findings", "Alle Befunde"))
            .last()
            .unwrap()
            .click();
        h.run_steps(3);
        press(&mut h, say("APOE: Full result", "APOE: Ganzes Ergebnis"));
        h.run_steps(3);
        assert!(h.query_all_by_label_contains("Christchurch").count() > 0);
        picture(&mut h, &format!("apoe-{code}"));
        tab(&mut h, say("Analysis", "Analyse"));
        h.run_steps(3);
        // Fehler mit Ursache und Abhilfe.
        h.get_by_label(if lang == Lang::En {
            "Use the complete BAM."
        } else {
            "Verwende die ganze BAM."
        });
        picture(&mut h, &format!("analyse-{code}"));
        press(&mut h, say("Log", "Protokoll"));
        wait(&mut h, "300 ");
        press(
            &mut h,
            if lang == Lang::En {
                "Warnings"
            } else {
                "Warnungen"
            },
        );
        h.run_steps(3);
        h.get_by_label_contains(if lang == Lang::En {
            "1 line."
        } else {
            "1 Zeile."
        });
        picture(&mut h, &format!("protokoll-{code}"));
        for (r, name) in [
            (say("Findings", "Befunde"), "befunde"),
            (say("Variants", "Varianten"), "varianten"),
            (say("Map", "Karte"), "karte"),
            (say("Compare", "Vergleich"), "vergleich"),
            (say("Report", "Bericht"), "bericht"),
            (say("View", "Ansicht"), "ansicht"),
        ] {
            tab(&mut h, r);
            h.run_steps(3);
            picture(&mut h, &format!("menueband-{name}-{code}"));
        }
        tab(&mut h, say("File", "Datei"));
        h.run_steps(3);
        picture(&mut h, &format!("datei-{code}"));
        for (page, name) in [
            (say("Information", "Informationen"), "info"),
            (say("Settings", "Einstellungen"), "einstellungen"),
        ] {
            tab(&mut h, page);
            h.run_steps(3);
            picture(&mut h, &format!("{name}-{code}"));
        }
        // Esc führt zurück zur Probe.
        h.key_press(eframe::egui::Key::Escape);
        h.run_steps(3);
        // Das Register „Ansicht“ steht noch offen, dahinter der Bericht.
        h.get_by_label(say("Overall report", "Gesamtbericht"));
    }
}

#[test]
fn a_new_sample_from_files() {
    let home = Home::new("neu");
    let mut h = open(&home, no_program(), Lang::En, [1000.0, 760.0]);
    wait(&mut h, "Start with a sample");
    wait(&mut h, "No samples yet.");
    picture(&mut h, "start-en");
    let bam = data().join("apoe_hg002.bam");
    // Falsche Datei zuerst: die App sagt, was geht.
    h.state_mut().take_files(vec![data().join("README.md")]);
    h.run_steps(3);
    h.get_by_label_contains("This file type is not supported");
    h.state_mut().take_files(vec![bam.clone()]);
    h.run_steps(3);
    picture(&mut h, "neue-probe-en");
    // Ohne Programm kann man anlegen, aber nicht starten.
    assert!(
        h.get_by_label("Create and start")
            .accesskit_node()
            .is_disabled()
    );
    press(&mut h, "Create only");
    wait(&mut h, "The analysis has not been started yet.");
    let made = home.0.join("samples").join("apoe_hg002");
    let text = std::fs::read_to_string(made.join("sample.json")).unwrap();
    assert!(text.contains("genome.sample.v1"), "{text}");
    // Derselbe Name noch einmal: die App schlägt den nächsten freien vor.
    h.state_mut().take_files(vec![bam]);
    h.run_steps(3);
    press(&mut h, "Create only");
    wait(&mut h, "apoe_hg002-2");
}

/// Mit einem Ersatzprogramm: Werkzeugliste, Start, Abbruch, Fehler beim Start.
#[cfg(unix)]
#[test]
fn start_stop_and_an_early_error() {
    use std::os::unix::fs::PermissionsExt;
    let home = Home::new("lauf");
    let program = home.0.join("genome");
    let script = r#"#!/bin/sh
if [ "$1" = tools ]; then
  echo '[{"id":"hla","name":{"en":"HLA typing","de":"HLA-Typisierung"},"version":"1.3.0","available":true,"inputs":["bam"],"needs":[],"missing":[]},
  {"id":"anno","name":{"en":"Annotation","de":"Annotation"},"version":"1.0.0","available":false,"inputs":["bam"],"needs":["call"],"missing":[{"name":{"en":"Annotation cache","de":"Annotationsspeicher"},"size":27600000000,"command":"genome data get anno"}]}]'
  exit 0
fi
echo "$@" > "$5/args.txt"
if [ "$3" = kaputt ]; then echo "error: no reference data"; exit 1; fi
echo '{"schema":"genome.run.v1","sample":"x","state":"running","steps":[{"id":"hla","tool":"hla-wgs","state":"running"}]}' > "$5/run.json"
i=0
while [ $i -lt 100 ] && [ ! -e "$5/run.cancel" ]; do sleep 0.1; i=$((i+1)); done
rm -f "$5/run.cancel"
echo '{"schema":"genome.run.v1","sample":"x","state":"cancelled","steps":[{"id":"hla","tool":"hla-wgs","state":"cancelled"}]}' > "$5/run.json"
exit 4
"#;
    std::fs::write(&program, script).unwrap();
    std::fs::set_permissions(&program, std::fs::Permissions::from_mode(0o755)).unwrap();
    let set = Settings {
        program: Some(program),
        ..Settings::default()
    };
    let mut h = open(&home, set, Lang::En, [1000.0, 900.0]);
    wait(&mut h, "No samples yet.");
    let bam = home.0.join("probe.bam");
    std::fs::write(&bam, b"x").unwrap();
    h.state_mut().take_files(vec![bam.clone()]);
    wait(&mut h, "HLA typing");
    h.get_by_label_contains("Missing: Annotation cache (27.6 GB)");
    picture(&mut h, "werkzeuge-en");
    h.get_by_label("Get reference data");
    press(&mut h, "Create and start");
    let dir = home.0.join("samples").join("probe");
    let end = Instant::now() + Duration::from_secs(20);
    while !dir.join("run.json").exists() {
        assert!(Instant::now() < end);
        h.step();
        std::thread::sleep(Duration::from_millis(20));
    }
    let args = std::fs::read_to_string(dir.join("args.txt")).unwrap();
    assert!(args.starts_with("run --sample probe --out "), "{args}");
    assert!(args.contains("--bam"), "{args}");
    // Das Ersatzprogramm hält keine Sperre; der Abbruch geht über die Datei.
    genome_engine::launch::cancel(&dir).unwrap();
    wait(&mut h, "Stopped");
    assert!(h.query_all_by_label("Continue analysis").count() > 0);

    let bad = home.0.join("kaputt.bam");
    std::fs::write(&bad, b"x").unwrap();
    h.state_mut().take_files(vec![bad]);
    h.run_steps(3);
    press(&mut h, "Create and start");
    wait(&mut h, "error: no reference data");
}

/// Mit einem Ersatzprogramm: Zustand, Laden mit Fortschritt, Anhalten, Fehler, Fertig.
#[cfg(unix)]
#[test]
fn reference_data_from_missing_to_ready() {
    use std::os::unix::fs::PermissionsExt;
    let home = Home::new("daten");
    let dir = home.0.join("daten");
    std::fs::create_dir_all(&dir).unwrap();
    let program = home.0.join("genome");
    let script = r#"#!/bin/sh
D="$(dirname "$0")/daten"
if [ "$1" = tools ]; then echo '[]'; exit 0; fi
if [ "$2" = status ]; then
  if [ -e "$D/fertig" ]; then A=ready; R=true; else A=missing; R=false; fi
  echo '{"schema":"genome.data.v1","result":{"data_dir":"'"$D"'","free_bytes":900000000000,"ready":'$R',"parts":[
  {"id":"ref","state":"'$A'","bytes_needed":3157546955,"bytes_present":0,"version":"GCA_000001405.15","license":"frei"},
  {"id":"index","state":"'$A'","bytes_needed":7764429866,"bytes_present":0,"version":"gcfm 2 standard","license":"frei"},
  {"id":"hla","state":"'$A'","bytes_needed":30000000,"bytes_present":0,"version":"IPD-IMGT/HLA 3.66.0","license":"CC BY-ND"}]}}'
  exit 0
fi
echo "$@" >> "$D/args.txt"
L="$D/genome-data.log.jsonl"
echo '{"code":"LAUF.START","fields":{"parameter":{"teile":["ref","index","hla"]}}}' > "$L"
echo '{"code":"DATEN.TEIL_BEGINNT","fields":{"teil":"ref"}}' >> "$L"
echo '{"code":"DATEN.TEIL_FERTIG","fields":{"teil":"ref"}}' >> "$L"
echo '{"code":"DATEN.TEIL_BEGINNT","fields":{"teil":"index"}}' >> "$L"
echo '{"code":"STUFE.LEBT","msg":"index.bloecke","fields":{"done":1,"total":2}}' >> "$L"
case $(wc -l < "$D/args.txt" | tr -d ' ') in
  1) exec sleep 60 ;;
  2) echo '{"code":"DATEN.NETZ","level":"error","msg":"weg","fields":{}}' >> "$L"
     echo '{"code":"LAUF.FEHLGESCHLAGEN","level":"error","fields":{}}' >> "$L"; exit 3 ;;
  3) rm "$L"; exit 2 ;;
esac
touch "$D/fertig"
"#;
    std::fs::write(&program, script).unwrap();
    std::fs::set_permissions(&program, std::fs::Permissions::from_mode(0o755)).unwrap();
    let set = Settings {
        program: Some(program),
        ..Settings::default()
    };
    let mut h = open(&home, set, Lang::En, [1100.0, 860.0]);
    wait(&mut h, "No samples yet.");
    press(&mut h, "Reference data");
    wait(&mut h, "About 11.0 GB on the disk");
    picture(&mut h, "daten-en");
    press(&mut h, "Download what is missing");
    wait(&mut h, "Working on: Alignment index");
    picture(&mut h, "daten-laedt-en");
    press(&mut h, "Stop download");
    wait(&mut h, "Download what is missing");
    let args = std::fs::read_to_string(dir.join("args.txt")).unwrap();
    let all = format!("data get ref index hla --data-dir {}", dir.display());
    assert_eq!(args.trim(), all);
    press(&mut h, "Download what is missing");
    wait(&mut h, "Not finished: Alignment index");
    h.get_by_label_contains("The source could not be reached.");
    picture(&mut h, "daten-fehler-en");
    press(&mut h, "Download what is missing");
    wait(&mut h, "Not finished: Reference data");
    press(&mut h, "Download what is missing");
    wait(&mut h, "Everything is there. All analyses can run.");
}

/// Mit dem echten `genome data` und Netz: `GENOME_ECHT` nennt `genome`, `GENOME_TOOLS` den Ordner
/// mit `kir-wgs`.
#[test]
#[ignore = "braucht gebaute Werkzeuge und Netz"]
fn the_real_kir_database() {
    let home = Home::new("echte daten");
    let set = Settings {
        program: Some(std::env::var_os("GENOME_ECHT").unwrap().into()),
        data_dir: Some(home.0.join("daten")),
        ..Settings::default()
    };
    let mut h = open(&home, set, Lang::De, [1100.0, 860.0]);
    wait(&mut h, "Noch keine Proben.");
    press(&mut h, "Referenzdaten");
    wait(&mut h, "KIR-Datenbank: Laden");
    picture(&mut h, "echt-daten");
    press(&mut h, "KIR-Datenbank: Laden");
    wait(&mut h, "In Arbeit: KIR-Datenbank");
    let end = Instant::now() + Duration::from_secs(300);
    while h.query_by_label("Bereit").is_none() {
        assert!(Instant::now() < end);
        h.step();
        std::thread::sleep(Duration::from_millis(100));
    }
    picture(&mut h, "echt-daten-fertig");
}

/// Mit dem echten Programm: `GENOME_ECHT` nennt `genome`, `GENOME_TOOLS` den Ordner mit `apoe-wgs`.
#[test]
#[ignore = "braucht gebaute Werkzeuge"]
fn a_real_run_from_file_to_findings() {
    let home = Home::new("echt");
    let set = Settings {
        program: Some(std::env::var_os("GENOME_ECHT").unwrap().into()),
        ..Settings::default()
    };
    let mut h = open(&home, set, Lang::De, [1360.0, 860.0]);
    wait(&mut h, "Noch keine Proben.");
    h.state_mut()
        .take_files(vec![data().join("apoe_hg002.bam")]);
    wait(&mut h, "Das Programm lpa-wgs wurde nicht gefunden");
    picture(&mut h, "echt-neu");
    press(&mut h, "Anlegen und starten");
    wait(&mut h, "Fertig, 8 ausgelassen");
    picture(&mut h, "echt-analyse");
    tab(&mut h, "Befunde");
    wait(&mut h, "ε2/ε3");
    picture(&mut h, "echt-befunde");
}

/// Befehlszeile: ein Tippen führt zum Befund, zum Gen oder zu einer Handlung.
#[test]
fn the_command_line_finds_findings_genes_and_actions() {
    use eframe::egui::{Key, Modifiers};
    let home = Home::new("befehl");
    finished(&home);
    let mut h = open(&home, some_program(&home), Lang::En, [1360.0, 860.0]);
    wait(&mut h, "ε2/ε3");
    let ask = |h: &mut Harness<'_, App>, text: &str| {
        h.key_press_modifiers(Modifiers::COMMAND, Key::K);
        h.run_steps(3);
        h.get_by_label("Gene, position, finding, sample or action")
            .type_text(text);
        h.run_steps(3);
    };
    ask(&mut h, "rs429358");
    h.get_by_label_contains("48 × T, 0 × C), quality 99, Finding");
    h.key_press(Key::Enter);
    h.run_steps(3);
    h.get_by_label("APOE from the genome: rs429358, rs7412 and ε genotype");
    ask(&mut h, "BRCA2");
    picture(&mut h, "befehl-en");
    h.key_press(Key::Enter);
    h.run_steps(3);
    h.get_by_label_contains("Map of chr13:32,3");
    ask(&mut h, "settings");
    h.key_press(Key::Enter);
    h.run_steps(3);
    h.get_by_label("Appearance");
    ask(&mut h, "xyzxyz");
    h.get_by_label("Nothing found.");
    h.key_press(Key::Escape);
    h.run_steps(3);
    assert!(h.query_by_label("Nothing found.").is_none());
}

/// Der Knopf rechts führt von der Analyse bis zum Bericht, Schritt für Schritt.
#[test]
fn one_button_leads_from_the_analysis_to_the_report() {
    let home = Home::new("ablauf");
    let dir = finished(&home);
    let vcf = std::fs::read_to_string(data().join("varianten.vcf")).unwrap();
    annotated(&dir, &vcf, None);
    let mut h = open(&home, some_program(&home), Lang::En, [1360.0, 860.0]);
    wait(&mut h, "ε2/ε3");
    let open_tab = |h: &Harness<'_, App>| {
        let on = h.get_by(|n| {
            n.role() == Role::Tab && n.toggled() == Some(eframe::egui::accesskit::Toggled::True)
        });
        on.accesskit_node().label().unwrap_or_default()
    };
    assert_eq!(open_tab(&h), "Findings");
    press(&mut h, "Next: Variants");
    wait(&mut h, "variants in all");
    assert_eq!(open_tab(&h), "Variants");
    // Das Menüband bietet an, was mit der gewählten Variante als Nächstes zu tun ist.
    let on_map = |h: &Harness<'_, App>| h.get_by_label("On the map").accesskit_node().is_disabled();
    assert!(on_map(&h));
    h.get_by_label_contains("p.Cys282Tyr").click();
    h.run_steps(3);
    assert!(!on_map(&h));
    press(&mut h, "On the map");
    h.run_steps(3);
    assert_eq!(open_tab(&h), "Map");
    press(&mut h, "Next: Report");
    h.run_steps(3);
    assert_eq!(open_tab(&h), "Report");
    h.get_by_label("Check before you pass it on");
    picture(&mut h, "bericht-pruefen-en");
    // Zurück zu genau den Befunden, die noch zu prüfen sind.
    press(&mut h, "Partly certain: Show");
    h.run_steps(3);
    assert_eq!(open_tab(&h), "Findings");
    h.get_by_label_contains("hidden");
}

/// Im kleinsten erlaubten Fenster bleibt alles bedienbar; ein Klick auf einen Befund öffnet dann
/// das ganze Ergebnis, weil die Seitenleiste keinen Platz hat.
#[test]
fn the_smallest_window() {
    let home = Home::new("klein");
    finished(&home);
    let mut h = open(&home, some_program(&home), Lang::De, [760.0, 500.0]);
    wait(&mut h, "ε2/ε3");
    for r in [
        "Analyse",
        "Varianten",
        "Karte",
        "Vergleich",
        "Bericht",
        "Ansicht",
        "Befunde",
    ] {
        tab(&mut h, r);
        h.run_steps(3);
        picture(&mut h, &format!("klein-{r}"));
    }
    press(&mut h, "Menüband einklappen");
    h.run_steps(3);
    picture(&mut h, "klein-eingeklappt");
    // Auch eingeklappt führen die Register durch die Ansichten.
    tab(&mut h, "Bericht");
    h.run_steps(3);
    h.get_by_label("Gesamtbericht");
    tab(&mut h, "Befunde");
    h.run_steps(3);
    h.get_by_label_contains("ε2/ε3").click();
    h.run_steps(3);
    h.get_by_label("APOE aus dem Genom: rs429358, rs7412 und ε-Genotyp");
}

/// Karte: alle Chromosomen mit Befunden, Suche nach einem Gen, einzelne Lesungen einer echten BAM.
/// `GENOME_APP_BAM` nimmt für die Bilder eine größere Datei.
#[test]
fn the_map_from_chromosomes_to_single_reads() {
    let home = Home::new("karte");
    let dir = finished(&home);
    if let Some(bam) = std::env::var_os("GENOME_APP_BAM") {
        write(&dir, "sample.json", &serde_input(Path::new(&bam)));
    }
    for (lang, theme, code) in [
        (Lang::En, Theme::Light, "en"),
        (Lang::De, Theme::Dark, "de"),
    ] {
        let set = Settings {
            theme,
            ..some_program(&home)
        };
        let mut h = open(&home, set, lang, [1360.0, 860.0]);
        wait(&mut h, "ε2/ε3");
        press(&mut h, if lang == Lang::En { "Map" } else { "Karte" });
        h.run_steps(4);
        assert!(h.query_all_by_label_contains("HLA-A: A*01:01").count() > 0);
        picture(&mut h, &format!("karte-alle-{code}"));
        for (text, name) in [
            ("chr19", "chromosom"),
            ("chr19:44.8M-45.0M", "abdeckung"),
            ("APOE", "gen"),
            ("chr19:44908650-44908860", "lesungen"),
            ("chr19:44908800-44908845", "basen"),
        ] {
            let field = if lang == Lang::En {
                "Gene or position"
            } else {
                "Gen oder Stelle"
            };
            h.state_mut().search_map(text);
            h.get_by_label(field);
            h.run_steps(2);
            std::thread::sleep(Duration::from_millis(400));
            h.run_steps(3);
            picture(&mut h, &format!("karte-{name}-{code}"));
        }
        let spoken = if lang == Lang::En {
            "Map of"
        } else {
            "Karte von"
        };
        h.get_by_label_contains(&format!("{spoken} chr19:44,908,7"));
    }
}

/// Ergänzt einen fertigen Schritt Annotation mit dieser VCF, oder mit `real` statt ihrer.
fn annotated(dir: &Path, vcf: &str, real: Option<&Path>) {
    write(dir, "anno.vcf", vcf);
    let file = real.unwrap_or(Path::new("anno.vcf")).display().to_string();
    let run = std::fs::read_to_string(dir.join("run.json")).unwrap();
    let step = format!(
        r#""steps":[{{"id":"anno","name":{{"en":"Annotation","de":"Annotation"}},"tool":"anno-wgs","state":"done","files":{{"vcf":{file:?}}}}},"#,
    );
    write(dir, "run.json", &run.replacen("\"steps\":[", &step, 1));
}

/// Früherer Stand derselben Probe: anderes HLA-Allel, ältere Datenbank, andere Einstufung in
/// ClinVar, eine Variante mehr. KIR lief seither nicht neu, APOE brachte dasselbe.
#[test]
fn what_changed_since_the_previous_run() {
    let home = Home::new("stand");
    let now = finished(&home);
    let vcf = std::fs::read_to_string(data().join("varianten.vcf")).unwrap();
    let old = now.join("history/2026-12-24T08-59-00.000Z");
    let hla = std::fs::read_to_string(now.join("hla/HG002.report.json")).unwrap();
    for (id, text) in [
        (
            "hla",
            hla.replace("A*26:01:01:01", "A*02:01:01:01").replacen(
                r#""version": "0.1.0""#,
                r#""version": "0.9.0""#,
                1,
            ),
        ),
        (
            "apoe",
            std::fs::read_to_string(now.join("apoe/HG002.report.json")).unwrap(),
        ),
    ] {
        std::fs::create_dir_all(old.join(id)).unwrap();
        write(&old, &format!("{id}/HG002.report.json"), &text);
    }
    let steps = ["hla", "apoe"].map(|id| {
        format!(
            r#"{{"id":"{id}","state":"done","finished":"2026-12-01T18:30:00Z","files":{{"report":"{id}/HG002.report.json"}}}}"#
        )
    });
    write(
        &old,
        "run.json",
        &format!(
            r#"{{"schema":"genome.run.v1","sample":"HG002","state":"done","finished":"2026-12-01T18:31:00Z","steps":[{}]}}"#,
            steps.join(",")
        ),
    );
    annotated(&old, &vcf, None);
    // Seither ist rs1800562 nicht mehr „unsicher“, rs7412 neu und rs1799945 fort.
    let was = vcf
        .lines()
        .filter(|l| !l.contains("rs7412"))
        .map(|l| l.replace("CLNSIG=Pathogenic", "CLNSIG=Uncertain_significance") + "\n");
    write(&old, "anno.vcf", &was.collect::<String>());
    let is = vcf.lines().filter(|l| !l.contains("rs1799945"));
    annotated(
        &now,
        &is.map(|l| format!("{l}\n")).collect::<String>(),
        None,
    );
    for (lang, theme, code) in [
        (Lang::En, Theme::Light, "en"),
        (Lang::De, Theme::Dark, "de"),
    ] {
        let en = lang == Lang::En;
        let word = |a: &'static str, b: &'static str| if en { a } else { b };
        let set = Settings {
            theme,
            ..some_program(&home)
        };
        let mut h = open(&home, set, lang, [1360.0, 860.0]);
        h.state_mut().open_folder(now.clone());
        wait(&mut h, "ε2/ε3");
        tab(&mut h, word("Findings", "Befunde"));
        h.get_by_label_contains(word(
            "different from the run before",
            "anders als im Lauf davor",
        ));
        picture(&mut h, &format!("stand-hinweis-{code}"));
        // Ein früheres Ergebnis genügt für die Ansicht, eine zweite Probe gibt es hier nicht.
        tab(&mut h, word("Compare", "Vergleich"));
        h.run_steps(3);
        h.get_by(|n| n.role() == Role::ComboBox);
        tab(&mut h, word("Findings", "Befunde"));
        h.run_steps(3);
        press(&mut h, word("Show changes", "Änderungen zeigen"));
        h.run_steps(3);
        h.get_by_label_contains("A*02:01:01:01");
        h.get_by_label_contains(word("0.9.0 before", "vorher 0.9.0"));
        // APOE lief neu und brachte dasselbe; KIR lief nicht neu und fehlt.
        h.get_by_label(word("No differences.", "Keine Unterschiede."));
        let kir = word("KIR typing", "KIR-Typisierung");
        assert!(
            h.query_by(|n| n.role() == Role::Label && n.value().as_deref() == Some(kir))
                .is_none()
        );
        let family = word("Family", "Familie");
        assert!(
            h.get_by(|n| n.role() == Role::Button && n.label().as_deref() == Some(family))
                .accesskit_node()
                .is_disabled()
        );
        picture(&mut h, &format!("stand-befunde-{code}"));
        let variants = word("Variants", "Varianten");
        h.get_by(|n| n.role() == Role::Button && n.label().as_deref() == Some(variants))
            .click();
        // Häufige Varianten zählen erst mit, wenn „selten“ aus ist.
        wait(
            &mut h,
            word(
                "1 changed, 0 new, 0 no longer",
                "1 geändert, 0 neu, 0 nicht mehr",
            ),
        );
        h.get_by_label(word("Rare only (under 1 %)", "Nur seltene (unter 1 %)"))
            .click();
        h.run_steps(3);
        h.get_by_label_contains(word(
            "1 changed, 1 new, 1 no longer",
            "1 geändert, 1 neu, 1 nicht mehr",
        ));
        picture(&mut h, &format!("stand-varianten-{code}"));
    }
}

/// Dasselbe Genom mit zwei Ständen von ClinVar annotiert: `GENOME_APP_VCF` jetzt,
/// `GENOME_APP_VCF2` vorher. Zeigt die Zählung für jede Auswahl.
#[test]
#[ignore = "braucht zwei annotierte VCF"]
fn what_changed_in_a_real_genome() {
    let file = |name| PathBuf::from(std::env::var_os(name).expect(name));
    let home = Home::new("stand-echt");
    let now = finished(&home);
    let old = now.join("history/2026-12-24T08-59-00.000Z");
    std::fs::create_dir_all(&old).unwrap();
    write(
        &old,
        "run.json",
        r#"{"schema":"genome.run.v1","sample":"HG002","state":"done","finished":"2026-12-01T18:31:00Z","steps":[]}"#,
    );
    let run = std::fs::read_to_string(old.join("run.json")).unwrap();
    let vcf = file("GENOME_APP_VCF2").display().to_string();
    let step = format!(r#""steps":[{{"id":"anno","state":"done","files":{{"vcf":{vcf:?}}}}}]"#);
    write(&old, "run.json", &run.replace("\"steps\":[]", &step));
    annotated(&now, "", Some(&file("GENOME_APP_VCF")));
    let mut h = open(&home, some_program(&home), Lang::De, [1360.0, 860.0]);
    h.state_mut().open_folder(now);
    wait(&mut h, "ε2/ε3");
    tab(&mut h, "Vergleich");
    h.run_steps(3);
    h.get_by(|n| n.role() == Role::ComboBox).click();
    h.run_steps(3);
    h.get_by_label_contains("Ergebnis vom 01.12.2026").click();
    h.run_steps(3);
    h.get_by(|n| n.role() == Role::Button && n.label().as_deref() == Some("Varianten"))
        .click();
    wait(&mut h, " geändert, ");
    for (choice, name) in [
        ("Ändert das Protein", "protein"),
        ("ClinVar: pathogen", "pathogen"),
        ("Alle mit Wirkung oder in ClinVar", "alle"),
    ] {
        press(&mut h, choice);
        h.run_steps(3);
        let count = h.get_by_label_contains(" geändert, ");
        println!(
            "{choice}: {}",
            count.accesskit_node().value().unwrap_or_default()
        );
        picture(&mut h, &format!("stand-echt-{name}"));
    }
}

/// Vergleich: gleiche, nur in Zahlen verschiedene und verschiedene Aussagen, Varianten beider
/// Proben. `GENOME_APP_VCF` und `GENOME_APP_VCF2` nehmen für die Bilder echte Dateien.
#[test]
fn two_samples_side_by_side() {
    let home = Home::new("vergleich");
    let first = finished(&home);
    let second = home.sample("HG003");
    let real = |name| std::env::var_os(name).map(PathBuf::from);
    let (one, two) = (real("GENOME_APP_VCF"), real("GENOME_APP_VCF2"));
    let vcf = std::fs::read_to_string(data().join("varianten.vcf")).unwrap();
    for t in ["apoe", "kir", "hla"] {
        std::fs::create_dir_all(second.join(t)).unwrap();
        let name = format!("{t}/HG002.report.json");
        let text = std::fs::read_to_string(first.join(&name)).unwrap();
        let text = text
            .replace("A*26:01:01:01", "A*02:01:01:01")
            .replace("\"n\":48", "\"n\":31")
            .replace("\"n\": 48", "\"n\": 31");
        write(&second, &name, &text);
    }
    let run = std::fs::read_to_string(first.join("run.json")).unwrap();
    write(&second, "run.json", &run.replace("\"HG002\"", "\"HG003\""));
    annotated(&first, &vcf, one.as_deref());
    // Der zweiten Probe fehlt rs1800562, rs1799945 hat sie nur einmal.
    let other: String = vcf
        .lines()
        .filter(|l| !l.contains("rs1800562"))
        .map(|l| l.replace("1/1:0,33:33", "0/1:15,18:33") + "\n")
        .collect();
    annotated(&second, &other, two.as_deref());
    for (lang, theme, code) in [
        (Lang::En, Theme::Light, "en"),
        (Lang::De, Theme::Dark, "de"),
    ] {
        let en = lang == Lang::En;
        let word = |a: &'static str, b: &'static str| if en { a } else { b };
        let set = Settings {
            theme,
            ..some_program(&home)
        };
        let mut h = open(&home, set, lang, [1360.0, 860.0]);
        h.state_mut().open_folder(first.clone());
        wait(&mut h, "ε2/ε3");
        wait(&mut h, "HG003,");
        h.key_press_modifiers(eframe::egui::Modifiers::COMMAND, eframe::egui::Key::K);
        h.run_steps(2);
        h.get_by_label(word(
            "Gene, position, finding, sample or action",
            "Gen, Stelle, Befund, Probe oder Handlung",
        ))
        .type_text("HG003");
        h.run_steps(2);
        h.get_by_label_contains(word("Compare with HG003", "Mit HG003 vergleichen"))
            .click();
        h.run_steps(3);
        // Verschieden sind nur HLA-A und eine Zahl; Gleiches ist ausgeblendet.
        h.get_by_label_contains("A*02:01:01:01");
        h.get_by_label_contains("A*26:01:01:01");
        h.get_by_label(word(
            "Only the numbers differ",
            "Nur die Zahlen sind anders",
        ));
        assert!(h.query_by_label_contains("HLA-B").is_none());
        picture(&mut h, &format!("vergleich-befunde-{code}"));
        h.get_by_label(word("Only differences", "Nur Unterschiede"))
            .click();
        h.run_steps(3);
        assert_eq!(h.query_all_by_label_contains("HLA-B:").count(), 2);
        let variants = word("Variants", "Varianten");
        h.get_by(|n| n.role() == Role::Button && n.label().as_deref() == Some(variants))
            .click();
        wait(&mut h, word(" in both, ", " in beiden, "));
        picture(&mut h, &format!("vergleich-varianten-{code}"));
        if one.is_some() {
            continue;
        }
        h.get_by_label_contains("p.Cys282Tyr").click();
        h.run_steps(3);
        h.get_by_label("rs1800562");
        assert!(h.query_by_label_contains("p.His63Asp").is_none());
        h.get_by_label(word("Rare only (under 1 %)", "Nur seltene (unter 1 %)"))
            .click();
        h.run_steps(3);
        h.get_by_label_contains("p.His63Asp");
        assert!(h.query_by_label_contains("p.Arg176Cys").is_none());
        press(&mut h, word("In both", "In beiden"));
        h.run_steps(3);
        h.get_by_label_contains("p.Arg176Cys");
        h.get_by_label_contains(word(
            "2 in both, 1 only in HG002, 0 only in HG003.",
            "2 in beiden, 1 nur in HG002, 0 nur in HG003.",
        ));
    }
}

/// Familie: Herkunft der Varianten eines Kindes. `GENOME_APP_VCF`, `GENOME_APP_VCF2` und
/// `GENOME_APP_VCF3` nehmen für die Bilder echte Dateien: Kind und beide Eltern.
#[test]
fn a_child_and_its_parents() {
    let home = Home::new("familie");
    let child = finished(&home);
    let run = std::fs::read_to_string(child.join("run.json")).unwrap();
    let vcf = std::fs::read_to_string(data().join("varianten.vcf")).unwrap();
    let real = |name| std::env::var_os(name).map(PathBuf::from);
    let without = |ids: &[&str]| -> String {
        let keep = |l: &&str| !ids.iter().any(|id| l.contains(id));
        vcf.lines().filter(keep).map(|l| format!("{l}\n")).collect()
    };
    annotated(&child, &vcf, real("GENOME_APP_VCF").as_deref());
    for (name, vcf, file) in [
        ("HG003", without(&["rs1799945"]), "GENOME_APP_VCF2"),
        (
            "HG004",
            without(&["rs1800562", "rs1799945"]),
            "GENOME_APP_VCF3",
        ),
    ] {
        let dir = home.sample(name);
        let own = run.replace("\"HG002\"", &format!("\"{name}\""));
        write(&dir, "run.json", &own);
        annotated(&dir, &vcf, real(file).as_deref());
    }
    for (lang, theme, code) in [
        (Lang::En, Theme::Dark, "en"),
        (Lang::De, Theme::Light, "de"),
    ] {
        let word = |a: &'static str, b: &'static str| if lang == Lang::En { a } else { b };
        let set = Settings {
            theme,
            ..some_program(&home)
        };
        let mut h = open(&home, set, lang, [1360.0, 860.0]);
        h.state_mut().open_folder(child.clone());
        wait(&mut h, "ε2/ε3");
        wait(&mut h, "HG004,");
        tab(&mut h, word("Compare", "Vergleich"));
        h.run_steps(3);
        let combo = |h: &mut Harness<App>, label: &'static str, name: &'static str| {
            h.get_by(|n| n.role() == Role::ComboBox && n.label().as_deref() == Some(label))
                .click();
            h.run_steps(3);
            // Der gleiche Name steht auch in der Leiste der Proben.
            let all: Vec<_> = h.query_all_by_label(name).collect();
            all.last().unwrap().click();
            drop(all);
            h.run_steps(3);
        };
        combo(&mut h, word("Compare with", "Vergleichen mit"), "HG003");
        press(&mut h, word("Family", "Familie"));
        h.run_steps(3);
        h.get_by_label_contains(word("HG002 as the child", "HG002 als das Kind"));
        combo(&mut h, word("Other parent", "Anderes Elternteil"), "HG004");
        wait(
            &mut h,
            word(" variants. Not found", " Varianten. Nicht gefunden"),
        );
        picture(&mut h, &format!("familie-alle-{code}"));
        let rare = word("Rare only (under 1 %)", "Nur seltene (unter 1 %)");
        if real("GENOME_APP_VCF").is_none() {
            h.get_by_label(rare).click();
            // Eine von drei Varianten fehlt bei beiden Eltern: die Warnung steht da.
            h.get_by_label_contains(word(
                "are in neither parent",
                "stehen bei keinem Elternteil",
            ));
        }
        for (group, name, text) in [
            (
                "neither",
                word("In neither parent", "Bei keinem Elternteil"),
                "p.His63Asp",
            ),
            (
                "first",
                word("Only from HG003", "Nur von HG003"),
                "p.Cys282Tyr",
            ),
            (
                "both",
                word("Both copies affected", "Beide Kopien betroffen"),
                "",
            ),
            (
                "conflict",
                word("Does not fit inheritance", "Passt nicht zur Vererbung"),
                "",
            ),
        ] {
            press(&mut h, name);
            h.run_steps(3);
            picture(&mut h, &format!("familie-{group}-{code}"));
            if real("GENOME_APP_VCF").is_none() && !text.is_empty() {
                h.get_by_label_contains(text).click();
                h.run_steps(3);
                assert!(h.query_by_label_contains("p.Arg176Cys").is_none());
            }
        }
    }
}

/// Varianten: auswählen, suchen, Einzelheiten, Sprung in die Karte. `GENOME_APP_VCF` nimmt für
/// die Bilder eine echte annotierte Datei.
#[test]
fn variants_from_the_list_to_the_map() {
    let home = Home::new("varianten");
    let dir = finished(&home);
    let real = std::env::var_os("GENOME_APP_VCF").map(PathBuf::from);
    let text = std::fs::read_to_string(data().join("varianten.vcf")).unwrap();
    annotated(&dir, &text, real.as_deref());
    for (lang, theme, code) in [
        (Lang::En, Theme::Light, "en"),
        (Lang::De, Theme::Dark, "de"),
    ] {
        let en = lang == Lang::En;
        let word = |a: &'static str, b: &'static str| if en { a } else { b };
        let set = Settings {
            theme,
            ..some_program(&home)
        };
        let mut h = open(&home, set, lang, [1360.0, 860.0]);
        wait(&mut h, "ε2/ε3");
        tab(&mut h, word("Variants", "Varianten"));
        wait(&mut h, word("variants in all", "Insgesamt hat die Probe"));
        picture(&mut h, &format!("varianten-{code}"));
        if real.is_some() {
            tab(&mut h, word("Map", "Karte"));
            for (n, place) in ["chr13:32310000-32400000", "chr1:1-248956422"]
                .into_iter()
                .enumerate()
            {
                h.run_steps(3);
                let field = word("Gene or position", "Gen oder Stelle");
                h.get_by(|n| n.role() == Role::TextInput && n.label().as_deref() == Some(field))
                    .click();
                h.run_steps(2);
                h.key_press_modifiers(eframe::egui::Modifiers::COMMAND, eframe::egui::Key::A);
                h.get_by(|n| n.role() == Role::TextInput && n.label().as_deref() == Some(field))
                    .type_text(place);
                h.run_steps(2);
                h.key_press(eframe::egui::Key::Enter);
                h.run_steps(4);
                picture(&mut h, &format!("karte-varianten-{n}-{code}"));
            }
            continue;
        }
        // Voreinstellung: selten und Proteinänderung. rs7412 ist häufig und erscheint erst mit allen.
        assert!(h.query_by_label_contains("p.Arg176Cys").is_none());
        h.get_by_label_contains("p.Cys282Tyr").click();
        h.run_steps(3);
        h.get_by_label("NM_000410.4 (MANE Select)");
        h.get_by_label(word(
            "21 of 40 with this variant",
            "21 von 40 mit dieser Variante",
        ));
        picture(&mut h, &format!("varianten-gewaehlt-{code}"));
        press(
            &mut h,
            word(
                "Show chr6:26,092,913 on the map",
                "chr6:26,092,913 auf der Karte zeigen",
            ),
        );
        h.run_steps(3);
        h.get_by_label_contains(word("Map of chr6:26,092,", "Karte von chr6:26,092,"));
        // Auf der Karte steht dieselbe Variante als Punkt; rechts bleiben ihre Einzelheiten.
        h.get_by_label("NM_000410.4 (MANE Select)");
        h.get_by_label(word(
            "HFE p.Cys282Tyr, Amino acid change, ClinVar: Pathogenic",
            "HFE p.Cys282Tyr, Aminosäuretausch, ClinVar: Pathogen",
        ))
        .click();
        h.run_steps(3);
        picture(&mut h, &format!("karte-variante-{code}"));
        // Suche über alles führt zu den Varianten eines Gens, auch zu häufigen.
        h.key_press_modifiers(eframe::egui::Modifiers::COMMAND, eframe::egui::Key::K);
        h.run_steps(2);
        h.get_by_label(word(
            "Gene, position, finding, sample or action",
            "Gen, Stelle, Befund, Probe oder Handlung",
        ))
        .type_text("APOE");
        h.run_steps(2);
        h.get_by_label_contains(word("Variants of APOE", "Varianten zu APOE"))
            .click();
        h.run_steps(3);
        h.get_by_label_contains("p.Arg176Cys");
        assert!(h.query_by_label_contains("p.Cys282Tyr").is_none());
    }
}

/// Bilder aller Ansichten einer echten fertigen Probe, zum Ansehen: `GENOME_APP_PROBE` nennt ihren
/// Ordner, `GENOME_APP_BILDER` das Ziel.
#[test]
#[ignore = "braucht den Ordner eines fertigen Laufs"]
fn pictures_of_a_real_sample() {
    let dir = PathBuf::from(std::env::var_os("GENOME_APP_PROBE").expect("GENOME_APP_PROBE"));
    let home = Home::new("probe");
    for (lang, code, full) in [
        (Lang::En, "en", ": Full result"),
        (Lang::De, "de", ": Ganzes Ergebnis"),
    ] {
        let en = lang == Lang::En;
        let mut h = open(&home, some_program(&home), lang, [1360.0, 1900.0]);
        h.state_mut().open_folder(dir.clone());
        h.run_steps(3);
        wait(&mut h, full);
        picture(&mut h, &format!("probe-befunde-{code}"));
        let tools: Vec<String> = h
            .query_all_by_label_contains(full)
            .filter_map(|n| n.accesskit_node().label())
            .collect();
        for t in &tools {
            press(&mut h, t);
            h.run_steps(3);
            let name = t.trim_end_matches(full).replace(' ', "-");
            picture(&mut h, &format!("probe-{name}-{code}"));
            let all = if en { "All findings" } else { "Alle Befunde" };
            h.get_all_by_label(all).last().unwrap().click();
            h.run_steps(3);
        }
        // Rechts daneben, worauf ein Befund beruht.
        for (finding, name) in [("HLA-A:", "hla"), ("BRCA1:", "brca"), ("KIV-2", "lpa")] {
            let first = h.query_all_by_label_contains(finding).next();
            first.expect(finding).click();
            h.run_steps(3);
            picture(&mut h, &format!("probe-beweis-{name}-{code}"));
        }
        for (view, name) in [
            ("Analysis", "analyse"),
            ("Variants", "varianten"),
            ("Map", "karte"),
        ] {
            let de = match name {
                "analyse" => "Analyse",
                "varianten" => "Varianten",
                _ => "Karte",
            };
            press(&mut h, if en { view } else { de });
            h.run_steps(3);
            if name == "varianten" {
                wait(&mut h, if en { "in all" } else { "Insgesamt" });
            }
            picture(&mut h, &format!("probe-{name}-{code}"));
        }
    }
}

/// Cmd und Plus vergrößert die Schrift und nicht zugleich die Karte; die Größe bleibt gespeichert.
#[test]
fn the_text_size_is_kept() {
    use eframe::egui::{Key, Modifiers};
    let home = Home::new("schrift");
    finished(&home);
    let mut h = open(&home, some_program(&home), Lang::En, [1360.0, 860.0]);
    wait(&mut h, "ε2/ε3");
    h.state_mut().search_map("chr19:44908650-44908860");
    h.run_steps(3);
    let map = |h: &Harness<'_, App>| {
        let n = h.get_by_label_contains("Map of chr19");
        n.accesskit_node().label().unwrap()
    };
    h.get_by_label_contains("Map of chr19").click();
    h.run_steps(3);
    let before = map(&h);
    h.key_press_modifiers(Modifiers::COMMAND, Key::Plus);
    h.run_steps(4);
    assert_eq!(map(&h), before);
    assert_eq!(h.ctx.zoom_factor(), 1.1);
    h.key_press(Key::Plus);
    h.run_steps(4);
    assert_ne!(map(&h), before);
    let kept = Library::open(home.0.clone()).settings;
    assert_eq!(kept.size, Some(110));
    let mut again = open(&home, kept, Lang::En, [1360.0, 860.0]);
    again.run_steps(3);
    assert_eq!(again.ctx.zoom_factor(), 1.1);
    again.key_press_modifiers(Modifiers::COMMAND, Key::Num0);
    again.run_steps(3);
    assert_eq!(Library::open(home.0.clone()).settings.size, None);
    for size in [150, 200] {
        let set = Settings {
            size: Some(size),
            ..some_program(&home)
        };
        // Dem Fenster von 1360 mal 860 bleibt so viel weniger Platz.
        let fits = |n: f32| n * 100.0 / f32::from(size);
        let mut h = open(&home, set, Lang::De, [fits(1360.0), fits(860.0)]);
        wait(&mut h, "ε2/ε3");
        picture(&mut h, &format!("schrift-{size}"));
    }
}

/// Misst Start, Ansichten, Suche und Zoom an einer echten Probe (`GENOME_APP_PROBE`), ohne die Zeit
/// der Grafikkarte. Ziele: Start unter 1 s, Suche unter 100 ms, Bild unter 16 ms.
#[test]
#[ignore = "braucht den Ordner eines fertigen Laufs und einen ruhigen Rechner"]
fn how_fast_is_the_window() {
    use eframe::egui::{Key, Modifiers};
    fn frames(h: &mut Harness<'_, App>, name: &str, n: usize, limit: u128) {
        let mut times: Vec<Duration> = (0..n)
            .map(|_| {
                let start = Instant::now();
                h.step();
                let out = h.output();
                let shapes = h.ctx.tessellate(out.shapes.clone(), out.pixels_per_point);
                assert!(!shapes.is_empty());
                start.elapsed()
            })
            .collect();
        times.sort();
        let (mid, last) = (times[n / 2], times[n - 1]);
        println!("{name}: Mitte {mid:.1?}, längstes {last:.1?}");
        assert!(last.as_millis() < limit, "{name}");
    }
    let dir = PathBuf::from(std::env::var_os("GENOME_APP_PROBE").expect("GENOME_APP_PROBE"));
    let home = Home::new("tempo");
    let start = Instant::now();
    let mut h = open(&home, some_program(&home), Lang::De, [1920.0, 1080.0]);
    h.state_mut().open_folder(dir);
    frames(&mut h, "Erste Bilder nach dem Öffnen", 3, 1000);
    wait(&mut h, ": Ganzes Ergebnis");
    println!("Befunde stehen nach {:.1?}", start.elapsed());
    let start = Instant::now();
    tab(&mut h, "Varianten");
    wait(&mut h, "Insgesamt");
    println!("Varianten stehen nach {:.1?}", start.elapsed());
    for view in ["Analyse", "Protokoll", "Befunde", "Karte", "Varianten"] {
        // Das Protokoll ist eine Schaltfläche im Register Analyse.
        press(&mut h, view);
        frames(&mut h, view, 60, 100);
    }
    press(&mut h, "Alle mit Wirkung oder in ClinVar");
    frames(&mut h, "Auswahl aller Varianten", 5, 100);
    h.get_by_label("Gen, rsID oder Stelle").click();
    for letter in ["B", "R", "C", "A"] {
        h.get_by_label("Gen, rsID oder Stelle").type_text(letter);
        frames(&mut h, "Buchstabe im Feld der Varianten", 3, 100);
    }
    h.key_press_modifiers(Modifiers::COMMAND, Key::K);
    h.run_steps(3);
    let field = "Gen, Stelle, Befund, Probe oder Handlung";
    for letter in ["B", "R", "C", "A"] {
        h.get_by_label(field).type_text(letter);
        frames(&mut h, "Buchstabe in der Suche", 3, 100);
    }
    h.key_press(Key::Escape);
    tab(&mut h, "Karte");
    h.run_steps(3);
    h.state_mut().search_map("BRCA2");
    h.run_steps(3);
    h.get_by_label_contains("Karte von").click();
    h.run_steps(3);
    for key in [Key::Plus, Key::Minus] {
        for _ in 0..12 {
            h.key_press(key);
            frames(&mut h, "Zoom", 10, 100);
        }
    }
}

/// Jeder Schlüssel in `t("…")`, `f("…")`, `n("…")` steht in den Texten; jeder Text wird benutzt.
#[test]
fn every_text_exists_and_is_used() {
    let keys = genome_engine::text::keys(Lang::En);
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut source = String::new();
    for dir in ["src", "../genome-engine/src"] {
        for f in std::fs::read_dir(root.join(dir)).unwrap().flatten() {
            source += &std::fs::read_to_string(f.path()).unwrap();
        }
    }
    for call in ["tr.t(\"", "tr.f(\"", "tr.n(\"", "tr().t(\""] {
        for rest in source.split(call).skip(1) {
            let key = rest.split('"').next().unwrap();
            assert!(keys.contains(&key), "Text fehlt: {key}");
        }
    }
    for k in keys {
        let built = k.starts_with("input-kind-") || k.ends_with("-none");
        assert!(
            built || source.contains(&format!("\"{k}\"")),
            "Text wird nicht benutzt: {k}"
        );
    }
}

/// Ohne Maus und mit Bildschirmleser: Alles Anklickbare hat einen Namen und ist mit der
/// Tabulatortaste erreichbar.
#[test]
fn everything_clickable_has_a_name_and_takes_the_focus() {
    use eframe::egui::accesskit::Action;
    fn check(h: &Harness<'_, App>, place: &str, bad: &mut Vec<String>) {
        for n in h.root().children_recursive() {
            let a = n.accesskit_node();
            // Texte sind nur zum Markieren anklickbar.
            if a.is_disabled()
                || a.role() == Role::Label
                || !a.data().supports_action(Action::Click)
            {
                continue;
            }
            let name = a.label().or_else(|| a.value()).unwrap_or_default();
            let focus = a.data().supports_action(Action::Focus);
            // Rollbalken ersetzen Tasten, den Grund der Titelleiste ihre Knöpfe.
            if !focus && matches!(a.role(), Role::ScrollBar | Role::Unknown) {
                continue;
            }
            if name.trim().is_empty() || !focus {
                bad.push(format!(
                    "{place}: {:?} „{name}“ {focus} {:?}",
                    a.role(),
                    n.rect()
                ));
            }
        }
    }
    let home = Home::new("zugang");
    let dir = finished(&home);
    let vcf = std::fs::read_to_string(data().join("varianten.vcf")).unwrap();
    annotated(&dir, &vcf, None);
    let mut h = open(&home, some_program(&home), Lang::En, [1360.0, 860.0]);
    let mut bad = Vec::new();
    check(&h, "Start", &mut bad);
    wait(&mut h, "ε2/ε3");
    for view in [
        "Findings", "Variants", "Map", "Compare", "Report", "View", "Analysis",
    ] {
        tab(&mut h, view);
        h.run_steps(5);
        check(&h, view, &mut bad);
    }
    press(&mut h, "Log");
    h.run_steps(5);
    check(&h, "Log", &mut bad);
    tab(&mut h, "File");
    h.run_steps(5);
    check(&h, "File", &mut bad);
    for page in ["New sample", "Settings", "Reference data", "Information"] {
        tab(&mut h, page);
        h.run_steps(5);
        check(&h, page, &mut bad);
    }
    bad.sort();
    bad.dedup();
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Bild ab und Pos1 rollen, ohne dass der Zeiger darüber steht, und nicht beim Schreiben.
#[test]
fn keys_scroll_the_page() {
    use eframe::egui::Key;
    let home = Home::new("rollen");
    finished(&home);
    let mut h = open(&home, some_program(&home), Lang::En, [1360.0, 600.0]);
    wait(&mut h, "ε2/ε3");
    let top = |h: &Harness<'_, App>| h.get_by_label("HLA typing: Full result").rect().top();
    let before = top(&h);
    h.key_press(Key::PageDown);
    h.run_steps(8);
    assert!(top(&h) < before - 50.0, "{before} {}", top(&h));
    h.key_press(Key::Home);
    h.run_steps(8);
    assert_eq!(top(&h), before);
}

/// Schwach belegte Genotypen, ausgefilterte Varianten und Werkzeuge ohne Ergebnis sind als solche
/// zu erkennen.
#[test]
fn what_is_uncertain_says_so() {
    let home = Home::new("unsicher");
    let dir = finished(&home);
    let text = std::fs::read_to_string(data().join("varianten.vcf")).unwrap();
    let text = text.replace("GT:AD:DP\t0/1:19,21:40", "GT:AD:DP:GQ\t0/1:3,4:7:15");
    let mut lines: Vec<&str> = text.trim_end().lines().collect();
    let out = lines[lines.len() - 1].replace("PASS", "LowQual");
    lines.push(&out);
    // rs1799945: genug Reads, aber von der Variantensuche selbst als unsicher gekennzeichnet.
    let at = lines.iter().position(|l| l.contains("rs1799945")).unwrap();
    let marked = lines[at].replacen(
        "PASS\t",
        "PASS\tPV=0.9812;PG=0.9990;UNSURE;DOUBT=OVERLAP;",
        1,
    );
    lines[at] = &marked;
    annotated(&dir, &(lines.join("\n") + "\n"), None);
    let mut h = open(&home, some_program(&home), Lang::En, [1360.0, 860.0]);
    wait(&mut h, "ε2/ε3");
    h.get_by_label("Not examined, so nothing is listed here for: Lipoprotein(a) (failed).");
    picture(&mut h, "ohne-ergebnis-en");
    press(&mut h, "Show the reasons");
    h.run_steps(3);
    h.get_by_label("Too few reads.");
    tab(&mut h, "Variants");
    wait(&mut h, "variants in all");
    h.get_by_label_contains("variant caller and not listed: 1.");
    h.get_by_label_contains("fewer than 10 reads");
    h.get_by(|n| {
        let l = n.label().unwrap_or_default();
        l.contains("p.Cys282Tyr") && l.ends_with("Genotype: Uncertain")
    })
    .click();
    h.run_steps(3);
    h.get_by_label("4 of 7 with this variant");
    h.get_by_label("Uncertain");
    picture(&mut h, "variante-unsicher-en");
    press(&mut h, "Show chr6:26,092,913 on the map");
    h.run_steps(3);
    h.get_by_label("HFE p.Cys282Tyr, Amino acid change, ClinVar: Pathogenic, Uncertain");
    picture(&mut h, "karte-unsicher-en");
    tab(&mut h, "Variants");
    h.run_steps(3);
    h.get_by_label("Rare only (under 1 %)").click();
    h.run_steps(3);
    h.get_by(|n| n.label().unwrap_or_default().contains("p.His63Asp"))
        .click();
    h.run_steps(3);
    h.get_by_label("98.12 %");
    h.get_by_label(
        "A single-base change under a possible deletion. \
         Marked as unsure by the variant caller. Check before any use.",
    );
    picture(&mut h, "variante-unsure-en");
}

/// Abbruch im Dateidialog ändert nichts, ein gewählter Ordner gilt sofort.
#[test]
fn a_folder_from_the_dialog() {
    let home = Home::new("dialog");
    let mut h = open(&home, some_program(&home), Lang::En, [1100.0, 860.0]);
    h.run_steps(2);
    tab(&mut h, "Settings");
    h.run_steps(2);
    let mut answers = Vec::new();
    for _ in 0..3 {
        press(&mut h, "Reference data: Choose");
        for _ in 0..5 {
            h.run_steps(1);
            std::thread::sleep(Duration::from_millis(20));
        }
        let text = std::fs::read_to_string(home.0.join("settings.json")).unwrap_or_default();
        let v: serde_json::Value = serde_json::from_str(&text).unwrap_or_default();
        answers.push(v["data_dir"].as_str().map(PathBuf::from));
    }
    let missing = home.0.join("gibt es nicht");
    assert_eq!(answers, [None, Some(missing), Some(home.0.clone())]);
}

/// Solange eine Probe rechnet, startet keine zweite.
#[test]
fn one_analysis_at_a_time() {
    let home = Home::new("zugleich");
    let dir = finished(&home);
    let _lock = running(&home);
    let mut h = open(&home, some_program(&home), Lang::En, [1360.0, 860.0]);
    wait(&mut h, "HG003");
    h.state_mut().select(&dir);
    h.run_steps(3);
    tab(&mut h, "Analysis");
    h.run_steps(3);
    let start = h.get_all_by_label("Continue analysis").next().unwrap();
    assert!(start.accesskit_node().is_disabled());
    h.key_press_modifiers(eframe::egui::Modifiers::COMMAND, eframe::egui::Key::Enter);
    h.run_steps(3);
    assert!(!dir.join("run.output.txt").exists());
}

/// Eine abgezogene Platte wird genannt; der Eintrag lässt sich entfernen.
#[test]
fn a_folder_that_is_not_there() {
    let home = Home::new("platte");
    let gone = home.0.join("gone");
    let set = Settings {
        extra: vec![gone.clone()],
        ..some_program(&home)
    };
    let mut h = open(&home, set, Lang::En, [1000.0, 700.0]);
    wait(&mut h, "This folder is not there at the moment");
    picture(&mut h, "ordner-fehlt-en");
    press(&mut h, "Remove from the list");
    wait(&mut h, "No samples yet.");
    assert!(Library::open(home.0.clone()).settings.extra.is_empty());
}
