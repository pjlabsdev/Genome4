//! `genome data` als Programm: Zustand, Rückgabewerte, abgelehnte Referenz. Ohne Netz.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn folder(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("genome-daten-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn data(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_genome"))
        .arg("data")
        .args(args)
        .env("GENOME_DATA", dir)
        .env_remove("GENOME_TOOLS")
        .output()
        .expect("genome data")
}

#[test]
fn status_nennt_jeden_teil_und_legt_nichts_an() {
    let d = folder("status");
    let out = data(&d, &["status", "--json"]);
    assert!(out.status.success());
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).expect("JSON");
    assert_eq!(v["schema"], "genome.data.v1");
    assert_eq!(v["result"]["ready"], false);
    assert_eq!(v["result"]["data_dir"], d.display().to_string());
    let parts = v["result"]["parts"].as_array().unwrap();
    let ids: Vec<_> = parts.iter().map(|p| p["id"].as_str().unwrap()).collect();
    assert_eq!(ids, ["ref", "index", "hla", "kir", "anno", "loci"]);
    for p in parts {
        assert_eq!(p["state"], "missing");
        assert!(
            p["command"]
                .as_str()
                .unwrap()
                .starts_with("genome data get ")
        );
        assert!(!p["needed_by"].as_array().unwrap().is_empty());
    }
    assert!(!d.exists());
}

#[test]
fn falscher_aufruf_endet_mit_2() {
    let d = folder("aufruf");
    assert_eq!(data(&d, &["get", "alles"]).status.code(), Some(2));
    assert_eq!(data(&d, &["get"]).status.code(), Some(2));
    assert_eq!(
        data(&d, &["get", "kir", "--from", "x.fa"]).status.code(),
        Some(2)
    );
    assert!(!d.exists());
}

#[test]
fn eine_andere_referenz_wird_abgelehnt_und_der_index_wartet_auf_sie() {
    let d = folder("referenz");
    std::fs::create_dir_all(&d).unwrap();
    let fa = d.join("b37.fa");
    std::fs::write(&fa, ">1\nACGT\n").unwrap();
    let out = data(&d, &["get", "ref", "index", "--from", fa.to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(1));
    let log = std::fs::read_to_string(d.join("genome-data.log.jsonl")).unwrap();
    for code in [
        "DATEN.REFERENZ_FALSCH",
        "DATEN.REFERENZ_FEHLT",
        "LAUF.FEHLGESCHLAGEN",
    ] {
        assert!(log.contains(code), "{code} fehlt in\n{log}");
    }
    assert!(!d.join("ref/GRCh38.fa").exists());
    std::fs::remove_dir_all(d).unwrap();
}

/// Die Sperre kommt vor dem Protokoll, sonst leert ein zweiter Aufruf das des laufenden.
#[test]
fn ein_zweiter_lauf_laesst_das_protokoll_des_ersten_stehen() {
    let d = folder("sperre");
    std::fs::create_dir_all(&d).unwrap();
    let held = std::fs::File::create(d.join("genome-data.lock")).unwrap();
    held.lock().unwrap();
    let log = d.join("genome-data.log.jsonl");
    std::fs::write(&log, "laufender Lauf\n").unwrap();
    for args in [&["get", "kir"][..], &["verify"]] {
        let out = data(&d, args);
        assert_eq!(out.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&out.stderr).contains("DATEN.GESPERRT"));
        assert_eq!(std::fs::read_to_string(&log).unwrap(), "laufender Lauf\n");
    }
    drop(held);
    std::fs::remove_dir_all(d).unwrap();
}
