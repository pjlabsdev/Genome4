//! Verfälscht Dateien einer fertigen Probe und bedient danach die App wahllos: Kein Zustand auf dem
//! Datenträger darf sie abstürzen lassen.

use super::*;
use serde_json::Value;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Mutex;

/// Kleiner Zufallsgenerator (xorshift64*), damit sich jeder Fall mit seiner Nummer wiederholen lässt.
struct Dice(u64);

impl Dice {
    fn new(seed: u64) -> Dice {
        Dice((seed + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15))
    }

    fn roll(&mut self, n: usize) -> usize {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        ((self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 33) % n.max(1) as u64) as usize
    }

    fn pick<'a, T>(&mut self, all: &'a [T]) -> &'a T {
        &all[self.roll(all.len())]
    }
}

fn nodes(v: &Value) -> usize {
    1 + match v {
        Value::Array(a) => a.iter().map(nodes).sum(),
        Value::Object(o) => o.values().map(nodes).sum(),
        _ => 0,
    }
}

fn nth<'a>(v: &'a mut Value, n: &mut usize) -> Option<&'a mut Value> {
    if *n == 0 {
        return Some(v);
    }
    *n -= 1;
    let inner: Vec<&mut Value> = match v {
        Value::Array(a) => a.iter_mut().collect(),
        Value::Object(o) => o.values_mut().collect(),
        _ => Vec::new(),
    };
    inner.into_iter().find_map(|x| nth(x, n))
}

fn odd(d: &mut Dice) -> Value {
    let long = "Ä€𝄞".repeat(3000);
    let all = [
        r#"null"#,
        "true",
        "0",
        "-1",
        "1e308",
        "-1e308",
        "1e-320",
        "0.5",
        "4294967295",
        "18446744073709551615",
        "-9223372036854775808",
        r#""""#,
        r#""NaN""#,
        r#""../../../etc""#,
        r#""{ $x } {""#,
        r#""\u0000\n\t""#,
        "[]",
        "{}",
        "[[]]",
        r#"[null,{"a":[1]}]"#,
        r#"{"en":null,"de":3}"#,
        r#""2026-13-45T99:99:99Z""#,
        r#""chr99""#,
        r#""é""#,
    ];
    match d.roll(all.len() + 1) {
        n if n < all.len() => serde_json::from_str(all[n]).unwrap(),
        _ => Value::String(long),
    }
}

fn spoil_json(v: &mut Value, d: &mut Dice) {
    let mut n = d.roll(nodes(v));
    let Some(x) = nth(v, &mut n) else { return };
    match (d.roll(4), &mut *x) {
        (0, Value::Object(o)) if !o.is_empty() => {
            let key = o.keys().nth(d.roll(o.len())).unwrap().clone();
            o.remove(&key);
        }
        (0, Value::Array(a)) if !a.is_empty() => {
            a.truncate(d.roll(a.len()));
        }
        (1, Value::Array(a)) if !a.is_empty() => {
            let one = a[0].clone();
            a.extend(std::iter::repeat_n(one, 40));
        }
        _ => *x = odd(d),
    }
}

/// Verfälscht eine Datei und sagt, wie.
fn spoil(path: &Path, d: &mut Dice) -> String {
    let bytes = std::fs::read(path).unwrap();
    let name = path.file_name().unwrap().to_string_lossy().into_owned();
    let json = path.extension().is_some_and(|e| e == "json");
    let kind = d.roll(if json { 16 } else { 5 });
    let mut out = bytes.clone();
    match kind {
        0 => {
            std::fs::remove_file(path).unwrap();
            return format!("{name} fehlt");
        }
        1 => {
            std::fs::remove_file(path).unwrap();
            std::fs::create_dir(path).unwrap();
            return format!("{name} ist ein Ordner");
        }
        2 => out.truncate(d.roll(bytes.len())),
        3 | 4 => {
            for _ in 0..=d.roll(20) {
                if !out.is_empty() {
                    let at = d.roll(out.len());
                    out[at] = d.roll(256) as u8;
                }
            }
        }
        _ => {
            let mut v: Value = serde_json::from_slice(&bytes).unwrap();
            for _ in 0..=d.roll(3) {
                spoil_json(&mut v, d);
            }
            out = serde_json::to_vec(&v).unwrap();
        }
    }
    std::fs::write(path, out).unwrap();
    format!("{name}, Art {kind}")
}

/// Klickt und tippt wahllos, außer auf das, was ein anderes Programm oder einen Dialog öffnet.
fn use_at_random(h: &mut Harness<'_, App>, d: &mut Dice, clicks: usize) -> String {
    use eframe::egui::accesskit::Action;
    use eframe::egui::{Key, Modifiers};
    const OUTSIDE: [&str; 9] = [
        "open", "folder", "choose", "quit", "close", "report", "page", "http", "browse",
    ];
    let mut done = String::new();
    for _ in 0..clicks {
        let nodes: Vec<_> = h
            .root()
            .children_recursive()
            .filter(|n| {
                let a = n.accesskit_node();
                let name = a.label().unwrap_or_default().to_lowercase();
                a.role() != Role::Label
                    && a.role() != Role::Link
                    && !a.is_disabled()
                    && a.data().supports_action(Action::Click)
                    && !name.is_empty()
                    && !OUTSIDE.iter().any(|o| name.contains(o))
            })
            .collect();
        if nodes.is_empty() {
            break;
        }
        let n = d.pick(&nodes);
        done += &format!(" > {}", n.accesskit_node().label().unwrap_or_default());
        if n.accesskit_node().role() == Role::TextInput {
            let text = *d.pick(&[
                "BRCA2",
                "chr6:1-2",
                "chr99:5",
                "0",
                "é𝄞",
                "rs7412",
                "chrX:9999999999",
            ]);
            n.click();
            n.type_text(text);
            h.run_steps(1);
            h.key_press(Key::Enter);
        } else {
            n.click();
        }
        h.run_steps(2);
        if d.roll(6) == 0 {
            let key = *d.pick(&[
                Key::ArrowDown,
                Key::ArrowUp,
                Key::Enter,
                Key::Escape,
                Key::PageDown,
                Key::Home,
                Key::End,
                Key::Tab,
                Key::Plus,
                Key::Minus,
                Key::Space,
            ]);
            done += &format!(" > {key:?}");
            h.key_press(key);
            h.run_steps(1);
        }
        if d.roll(8) == 0 {
            let n = *d.pick(&[
                Key::Num1,
                Key::Num2,
                Key::Num3,
                Key::Num4,
                Key::Num5,
                Key::Num6,
            ]);
            done += &format!(" > {n:?}");
            h.key_press_modifiers(Modifiers::COMMAND, n);
            h.run_steps(2);
        }
    }
    done
}

static PANICS: Mutex<Vec<String>> = Mutex::new(Vec::new());

/// `make` legt eine heile Probe an; danach werden die genannten Dateien verfälscht.
fn cases(from: usize, count: usize, clicks: usize, make: impl Fn(&Home) -> PathBuf) {
    let before = std::panic::take_hook();
    // Auch Abstürze in Nebenläufen zählen, nicht nur im Fenster. Nebenläufe der App haben keinen
    // Namen; einen fremden Namen trägt nur ein anderer Test, der gleichzeitig scheitert.
    let own = std::thread::current().id();
    std::panic::set_hook(Box::new(move |info| {
        let thread = std::thread::current();
        if thread.id() != own && thread.name().is_some() {
            eprintln!("{info}");
            return;
        }
        let text = format!("{} [{}]", info, thread.name().unwrap_or("Nebenlauf"));
        PANICS.lock().unwrap().push(text);
    }));
    let mut bad = Vec::new();
    for case in from..from + count {
        let mut d = Dice::new(case as u64);
        let home = Home::new(&format!("kaputt {case}"));
        let dir = make(&home);
        let mut files = Vec::new();
        let mut folders = vec![dir.clone()];
        while let Some(f) = folders.pop() {
            for e in std::fs::read_dir(f).unwrap().flatten() {
                if e.file_type().unwrap().is_dir() {
                    folders.push(e.path());
                } else if [".json", ".jsonl", ".vcf", ".gz"]
                    .iter()
                    .any(|x| e.file_name().to_string_lossy().ends_with(x))
                {
                    files.push(e.path());
                }
            }
        }
        files.sort();
        let what = if case == 0 {
            "nichts".into()
        } else {
            spoil(d.pick(&files), &mut d)
        };
        PANICS.lock().unwrap().clear();
        let mut done = String::new();
        let _ = catch_unwind(AssertUnwindSafe(|| {
            let mut h = open(&home, some_program(&home), Lang::En, [1360.0, 860.0]);
            // Der Testrahmen bricht bei Zeichen ohne Schriftbild ab, die App zeigt ein Kästchen.
            h.ctx
                .set_missing_glyph_policy(eframe::egui::epaint::text::MissingGlyphPolicy::Tofu);
            h.state_mut().open_folder(dir.clone());
            for _ in 0..6 {
                h.run_steps(2);
                std::thread::sleep(Duration::from_millis(15));
            }
            for _ in 0..clicks {
                done += &use_at_random(&mut h, &mut d, 1);
            }
        }));
        let panics = std::mem::take(&mut *PANICS.lock().unwrap());
        if std::env::var_os("GENOME_APP_ZEIGEN").is_some() {
            println!("{case} {what}:{done}");
        }
        if !panics.is_empty() {
            bad.push(format!(
                "Fall {case}, {what}:{done}\n  {}",
                panics.join("\n  ")
            ));
        }
    }
    std::panic::set_hook(before);
    assert!(
        bad.is_empty(),
        "{} von {count}\n{}",
        bad.len(),
        bad.join("\n")
    );
}

fn with_variants(home: &Home) -> PathBuf {
    let dir = finished(home);
    let vcf = std::fs::read_to_string(data().join("varianten.vcf")).unwrap();
    annotated(&dir, &vcf, None);
    dir
}

#[test]
fn no_broken_file_brings_the_window_down() {
    cases(0, 24, 12, with_variants);
}

/// Viele Fälle: `GENOME_APP_FAELLE=von-anzahl`, mit `GENOME_APP_PROBE` an einer echten Probe.
#[test]
#[ignore = "dauert Minuten"]
fn no_broken_file_brings_the_window_down_long() {
    let range = std::env::var("GENOME_APP_FAELLE").unwrap_or("0-2000".into());
    let (from, count) = range.split_once('-').unwrap();
    let (from, count) = (from.parse().unwrap(), count.parse().unwrap());
    let Some(real) = std::env::var_os("GENOME_APP_PROBE").map(PathBuf::from) else {
        return cases(from, count, 25, with_variants);
    };
    cases(from, count, 25, |home| {
        fn copy(from: &Path, to: &Path) {
            std::fs::create_dir_all(to).unwrap();
            for e in std::fs::read_dir(from).unwrap().flatten() {
                let (a, b) = (e.path(), to.join(e.file_name()));
                if a.is_dir() {
                    copy(&a, &b);
                } else if a.metadata().is_ok_and(|m| m.len() < 3_000_000) {
                    std::fs::copy(&a, &b).unwrap();
                }
            }
        }
        let to = home.0.join("samples").join("HG002");
        copy(&real, &to);
        to
    });
}
