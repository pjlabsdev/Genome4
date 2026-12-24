use super::*;

/// Ein Berichtsteil mit richtiger Prüfsumme, wie ihn die Werkzeuge schreiben.
fn part_text(bytes: u64, ok: bool) -> String {
    let body = format!(
        r#"{{"schema":"genome.report.v1","head":{{"tool":"x","inputs":[{{"name":"a.bam","bytes":{bytes}}}]}},"findings":[{{"id":"f","text":{{"key":"f","args":{{"n":7}}}},"certainty":{{"level":"certain"}}}}],"results":[{{"id":"t","kind":"table","title":{{"key":"t"}},"columns":[{{"key":"c"}}],"rows":[["<b>"],[null]]}}],"quality":{{"ok":{ok},"items":[{{"id":"d","label":{{"key":"d"}},"value":3,"ok":{ok},"requirement":{{"key":"r"}}}}]}},"references":[{{"id":"a","apa":"A.","doi":"10.1/X"}},{{"id":"b","apa":"A.","doi":"10.1/x"}}],"messages":{{"de":"f = {{ $n }} gefunden\nt = Tabelle\nc = Spalte\nd = Tiefe\nr = mindestens 5\n","en":"f = {{ $n }} found\nt = Table\nc = Column\nd = depth\nr = at least 5\n"}}}}"#
    );
    let crc = crc32(body.as_bytes());
    format!(
        "{},\"checksum\":{{\"value\":\"{crc}\"}}}}",
        body.strip_suffix('}').unwrap()
    )
}

fn run_with(steps: Value) -> Value {
    json!({"schema": "genome.run.v1", "version": "1", "run": "r", "sample": "S", "assembly": "GRCh38",
        "started": "2026-12-24T09:00:00.000Z",
        "input": {"kind": "bam", "files": [{"role": "bam", "path": "/x/a.bam", "bytes": 42}]},
        "steps": steps})
}

fn step(id: &str, state: &str, files: Value) -> Value {
    json!({"id": id, "name": {"en": id, "de": id}, "tool": id, "version": "1", "state": state,
        "reason": if state == "done" { Value::Null } else { json!({"en": "no program", "de": "kein Programm"}) },
        "files": files})
}

fn folder(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("gc-report-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn missing_foreign_and_changed_parts_are_named() {
    let d = folder("teile");
    std::fs::write(d.join("good.json"), part_text(42, true)).unwrap();
    std::fs::write(d.join("other.json"), part_text(41, true)).unwrap();
    std::fs::write(
        d.join("changed.json"),
        part_text(42, true).replace("\"value\":3", "\"value\":4"),
    )
    .unwrap();
    std::fs::write(d.join("low.json"), part_text(42, false)).unwrap();
    let run = run_with(json!([
        step("apoe", "done", json!({"report": "good.json"})),
        step("lpa", "done", json!({"report": "other.json"})),
        step("kir", "done", json!({"report": "changed.json"})),
        step("hla", "done", json!({"report": "low.json"})),
        step("loci", "done", json!({})),
        step("call", "skipped", json!({})),
        step("report", "running", json!({})),
    ]));
    let r = collect(&d, &run);
    let of = |id: &str| -> Vec<&str> {
        r.warnings
            .iter()
            .filter(|w| w.0 == id)
            .map(|w| w.1.0.as_str())
            .collect()
    };
    assert!(of("apoe").is_empty(), "{:?}", of("apoe"));
    assert!(of("lpa")[0].contains("another input"));
    assert!(of("kir")[0].contains("checksum"));
    assert!(of("hla")[0].contains("depth"));
    assert!(of("loci")[0].contains("no report part"));
    assert!(of("call")[0].contains("no program"));
    // Kapitel in fester Reihenfolge, ohne den Bericht selbst
    let ids: Vec<&str> = r.chapters.iter().map(|c| c.id.as_str()).collect();
    assert_eq!(ids, ["call", "loci", "hla", "kir", "lpa", "apoe"]);
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn page_shows_both_languages_escapes_and_lists_each_source_once() {
    let d = folder("seite");
    std::fs::write(d.join("p.json"), part_text(42, true)).unwrap();
    let run = run_with(json!([step("apoe", "done", json!({"report": "p.json"}))]));
    let files = write(&d, &run).unwrap();
    let page = std::fs::read_to_string(&files[0].1).unwrap();
    assert!(page.contains("7 found") && page.contains("7 gefunden"));
    assert!(page.contains("&lt;b&gt;") && !page.contains("<td><b></td>"));
    // je Sprache einmal, obwohl die DOI zweimal vorkommt (in anderer Schreibweise)
    assert_eq!(page.matches("href=\"https://doi.org/10.1/").count(), 2);
    let all: Value = serde_json::from_str(&std::fs::read_to_string(&files[1].1).unwrap()).unwrap();
    assert_eq!(all["schema"], SCHEMA);
    assert_eq!(
        all["chapters"][0]["findings"][0]["text"]["de"],
        "7 gefunden"
    );
    assert_eq!(all["chapters"][0]["intact"], true);
    std::fs::remove_dir_all(&d).unwrap();
}
