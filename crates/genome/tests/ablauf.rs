//! `genome run` von außen, mit kleinen Ersatzprogrammen statt der echten Werkzeuge.
#![cfg(unix)]

use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::time::{Duration, Instant};

use serde_json::Value;

/// Schreibt, was ein Werkzeug schreibt: Ergebnis und Berichtsteil. `$2` ist das Präfix.
const GOOD: &str = r#"#!/bin/sh
[ "$1" = --version ] && { echo "tool 1.0.0 (abc)"; exit 0; }
echo x >> "$2.calls"
echo '{}' > "$2.json"
"#;
const BAD: &str = r#"#!/bin/sh
[ "$1" = --version ] && { echo "tool 1.0.0"; exit 0; }
echo "no reads in the region" >&2
exit 1
"#;
const SLOW: &str = r#"#!/bin/sh
[ "$1" = --version ] && { echo "tool 1.0.0"; exit 0; }
exec sleep 60
"#;

struct Place {
    root: PathBuf,
}

impl Place {
    fn new(name: &str) -> Place {
        let root =
            std::env::temp_dir().join(format!("genome-ablauf-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(root.join("tools")).unwrap();
        // Nur ein Kopf: Die Ersatzprogramme lesen die BAM nicht.
        gc_io::bam::create_from_text(
            root.join("x.bam"),
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n",
            1,
        )
        .map(gc_io::bam::finish)
        .unwrap()
        .unwrap();
        std::fs::write(root.join("x.bam.bai"), b"").unwrap();
        Place { root }
    }

    fn tool(&self, name: &str, script: &str) {
        let p = self.root.join("tools").join(name);
        std::fs::write(&p, script).unwrap();
        std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o755)).unwrap();
    }

    fn command(&self, tools: &str) -> Command {
        let mut c = Command::new(env!("CARGO_BIN_EXE_genome"));
        c.env("GENOME_TOOLS", self.root.join("tools"))
            .args(["run", "--sample", "S1", "--threads", "1", "--tools", tools])
            .arg("--bam")
            .arg(self.root.join("x.bam"))
            .arg("--out")
            .arg(self.out())
            .arg("--data-dir")
            .arg(self.root.join("data"));
        c
    }

    fn run(&self, tools: &str) -> Output {
        self.command(tools).output().unwrap()
    }

    fn out(&self) -> PathBuf {
        self.root.join("out")
    }

    fn state(&self) -> Value {
        read(&self.out().join("run.json"))
    }

    fn step(&self, id: &str) -> String {
        self.state()["steps"]
            .as_array()
            .unwrap()
            .iter()
            .find(|s| s["id"] == id)
            .map_or("-".into(), |s| s["state"].as_str().unwrap().to_string())
    }

    fn calls(&self, id: &str) -> usize {
        std::fs::read_to_string(self.out().join(id).join("S1.calls"))
            .map_or(0, |t| t.lines().count())
    }

    /// Wartet, bis der Schritt läuft.
    fn wait_for(&self, id: &str) {
        let start = Instant::now();
        while !(self.out().join("run.json").is_file() && self.step(id) == "running") {
            assert!(
                start.elapsed() < Duration::from_secs(20),
                "{id} läuft nicht an"
            );
            std::thread::sleep(Duration::from_millis(50));
        }
    }
}

impl Drop for Place {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.root);
    }
}

fn read(p: &Path) -> Value {
    serde_json::from_slice(&std::fs::read(p).unwrap()).unwrap()
}

#[test]
fn one_failing_tool_does_not_stop_the_rest_and_done_steps_are_kept() {
    let p = Place::new("teil");
    p.tool("apoe-wgs", GOOD);
    p.tool("lpa-wgs", BAD);
    let out = p.run("apoe,lpa,kir");
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    assert_eq!(p.step("apoe"), "done");
    assert_eq!(p.step("lpa"), "failed");
    assert_eq!(p.step("kir"), "skipped", "Programm fehlt");
    let html = p.out().join("S1.genome.html");
    assert!(html.is_file());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap().trim(),
        html.display().to_string()
    );

    // Der Fehler steht mit den letzten Zeilen des Programms im Stand.
    let state = p.state();
    let lpa = &state["steps"][1];
    assert_eq!(lpa["error"]["code"], "ABLAUF.PROGRAMM_ENDE");
    assert!(
        lpa["error"]["cause"]["en"]
            .as_str()
            .unwrap()
            .contains("no reads")
    );

    // Zweiter Aufruf nur für lpa: apoe rechnet nicht noch einmal, bleibt aber im Bericht.
    p.tool("lpa-wgs", GOOD);
    let out = p.run("lpa");
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert_eq!(
        (p.step("apoe"), p.step("lpa")),
        ("done".into(), "done".into())
    );
    let order: Vec<Value> = p.state()["steps"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s["id"].clone())
        .collect();
    assert_eq!(order, ["apoe", "lpa", "report"]);

    // Dritter Aufruf für beide: nichts läuft neu.
    assert_eq!(p.run("apoe,lpa").status.code(), Some(0));
    assert_eq!((p.calls("apoe"), p.calls("lpa")), (1, 1));
}

/// hla-wgs legt beim ersten Lauf einen Zwischenspeicher in seinen Datenordner.
#[test]
fn a_cache_beside_the_database_does_not_repeat_the_step() {
    let p = Place::new("daten");
    let hla = p.root.join("data").join("hla");
    std::fs::create_dir_all(&hla).unwrap();
    std::fs::write(hla.join("hladb.json.gz"), b"x").unwrap();
    std::fs::write(hla.join("panel.fa"), b"x").unwrap();
    // Aufruf: DBDIR BAM PREFIX
    p.tool(
        "hla-wgs",
        &GOOD
            .replace("$2", "$3")
            .replace("echo '{}'", "sleep 1.1; echo x > \"$1/cache\"; echo '{}'"),
    );
    assert_eq!(p.run("hla").status.code(), Some(0));
    assert_eq!(p.run("hla").status.code(), Some(0));
    assert_eq!(p.calls("hla"), 1);
    // Eine neue Datenbank rechnet neu.
    std::fs::write(hla.join("hladb.json.gz"), b"xy").unwrap();
    assert_eq!(p.run("hla").status.code(), Some(0));
    assert_eq!(p.calls("hla"), 2);
}

/// Rechnet ein Schritt neu, bleibt sein voriger Bericht lesbar.
#[test]
fn a_new_result_keeps_the_previous_report() {
    let p = Place::new("frueher");
    let version = |n: u32, id: &str| {
        let good = GOOD.replace("1.0.0", &format!("{n}.0.0"));
        let report = format!("echo 'v{n}' > \"$2.report.json\"\n");
        p.tool(id, &(good + &report));
    };
    let kept = || {
        let mut all: Vec<PathBuf> = std::fs::read_dir(p.out().join("history"))
            .map_or(Vec::new(), |d| d.map(|e| e.unwrap().path()).collect());
        all.sort();
        all
    };
    let report = |dir: &Path, id: &str| {
        std::fs::read_to_string(dir.join(id).join("S1.report.json")).unwrap_or_default()
    };
    version(1, "apoe-wgs");
    version(1, "lpa-wgs");
    assert_eq!(p.run("apoe,lpa").status.code(), Some(0));
    assert_eq!(p.run("apoe,lpa").status.code(), Some(0));
    assert!(kept().is_empty(), "nichts neu gerechnet");

    // Abbruch nach dem ersten Schritt: Der fortgesetzte Lauf gehört zum selben Wechsel.
    version(2, "apoe-wgs");
    p.tool("lpa-wgs", &SLOW.replace("1.0.0", "2.0.0"));
    let mut run = p.command("apoe,lpa").spawn().unwrap();
    p.wait_for("lpa");
    std::fs::write(p.out().join("run.cancel"), b"").unwrap();
    assert_eq!(run.wait().unwrap().code(), Some(4));
    version(3, "apoe-wgs");
    version(3, "lpa-wgs");
    assert_eq!(p.run("apoe,lpa").status.code(), Some(0));
    let all = kept();
    assert_eq!(all.len(), 1, "{all:?}");
    assert_eq!(report(&all[0], "apoe"), "v1\n");
    assert_eq!(report(&all[0], "lpa"), "v1\n");
    assert_eq!(report(&p.out(), "apoe"), "v3\n");
    let state = read(&all[0].join("run.json"));
    let versions: Vec<&Value> = state["steps"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| &s["version"])
        .collect();
    assert_eq!(versions, ["1.0.0", "1.0.0"]);

    // Ein weiterer Lauf legt einen zweiten Stand an, nur mit dem, was er ersetzt.
    version(4, "lpa-wgs");
    assert_eq!(p.run("apoe,lpa").status.code(), Some(0));
    let all = kept();
    assert_eq!(all.len(), 2, "{all:?}");
    assert_eq!(report(&all[1], "lpa"), "v3\n");
    assert_eq!(report(&all[1], "apoe"), "");
    // Die App liest daraus zwei Stände, den jüngsten zuerst.
    let seen: Vec<usize> = genome_engine::history::load(&p.out(), "S1")
        .iter()
        .map(|s| s.run.as_ref().unwrap().steps.len())
        .collect();
    assert_eq!(seen, [1, 2]);

    // Scheitert der Schritt danach, sagt der Stand, wo das vorige Ergebnis liegt.
    p.tool("lpa-wgs", &BAD.replace("1.0.0", "5.0.0"));
    assert_eq!(p.run("apoe,lpa").status.code(), Some(3));
    let state = p.state();
    let reason = state["steps"][1]["reason"]["de"].as_str().unwrap();
    let folder = kept()[2].file_name().unwrap().to_os_string();
    let place = format!("history/{}/lpa", folder.to_str().unwrap());
    assert!(reason.contains(&place), "{reason}");
}

/// Relative und absolute Pfade meinen denselben Lauf: Fertiges bleibt.
#[test]
fn relative_paths_find_the_same_run() {
    let p = Place::new("pfade");
    p.tool("apoe-wgs", GOOD);
    assert_eq!(p.run("apoe").status.code(), Some(0));
    let again = Command::new(env!("CARGO_BIN_EXE_genome"))
        .current_dir(&p.root)
        .env("GENOME_TOOLS", p.root.join("tools"))
        .args(["run", "--sample", "S1", "--tools", "apoe", "--threads", "2"])
        .args(["--bam", "x.bam", "--out", "out", "--data-dir", "data"])
        .args(["--temp", "tmp"])
        .output()
        .unwrap();
    assert_eq!(again.status.code(), Some(0));
    assert_eq!(p.calls("apoe"), 1);
    // Auch über einen Verweis auf den Ordner.
    let link = p.root.join("verweis");
    std::os::unix::fs::symlink(&p.root, &link).unwrap();
    let linked = Command::new(env!("CARGO_BIN_EXE_genome"))
        .env("GENOME_TOOLS", link.join("tools"))
        .args(["run", "--sample", "S1", "--tools", "apoe"])
        .arg("--bam")
        .arg(link.join("x.bam"))
        .arg("--out")
        .arg(link.join("out"))
        .arg("--data-dir")
        .arg(link.join("data"))
        .output()
        .unwrap();
    assert_eq!(linked.status.code(), Some(0));
    assert_eq!(p.calls("apoe"), 1);
}

#[test]
fn stopping_ends_the_tool_and_is_no_failure() {
    let p = Place::new("abbruch");
    p.tool("apoe-wgs", SLOW);

    // Über die Datei, wie die Oberfläche es macht
    let mut child = p.command("apoe").spawn().unwrap();
    p.wait_for("apoe");
    // Derselbe Ordner ist währenddessen belegt.
    assert_eq!(p.run("apoe").status.code(), Some(2));
    std::fs::write(p.out().join("run.cancel"), b"").unwrap();
    assert_eq!(child.wait().unwrap().code(), Some(4));
    assert_eq!(p.step("apoe"), "cancelled");
    assert_eq!(p.state()["state"], "cancelled");
    assert!(!p.out().join("run.cancel").exists());

    // Über das Signal
    let mut child = p.command("apoe").spawn().unwrap();
    p.wait_for("apoe");
    let ok = Command::new("kill")
        .arg(child.id().to_string())
        .status()
        .unwrap();
    assert!(ok.success());
    assert_eq!(child.wait().unwrap().code(), Some(4));
    assert_eq!(p.step("apoe"), "cancelled");
}

#[test]
fn a_run_without_input_does_not_start() {
    let out = Command::new(env!("CARGO_BIN_EXE_genome"))
        .args(["run", "--sample", "S1", "--out", "nirgendwo"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(!Path::new("nirgendwo").exists());
}
