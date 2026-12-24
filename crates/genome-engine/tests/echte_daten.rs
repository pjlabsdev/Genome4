//! Prüft die Leser an echten Ausgaben der Werkzeuge (siehe `daten/README.md`).

use genome_engine::genes::Genome;
use genome_engine::reads::{Piece, Source};
use genome_engine::report::{Certainty, ChartKind, Checksum, Content, Part};
use genome_engine::text::Lang;
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("daten")
        .join(name)
}

fn part(name: &str) -> Part {
    Part::load(&data(name)).unwrap()
}

/// Jeder Text jedes Bausteins muss sich in beiden Sprachen ohne Rest setzen lassen.
#[test]
fn every_text_resolves_in_both_languages() {
    for name in ["apoe.report.json", "hla.report.json", "kir.report.json"] {
        let p = part(name);
        assert_eq!(p.checksum, Checksum::Ok, "{name}");
        assert_eq!(p.sample, "HG002");
        for lang in [Lang::En, Lang::De] {
            let mut all = vec![&p.title];
            all.extend(&p.notice);
            for f in &p.findings {
                all.push(&f.text);
                all.extend(&f.certainty_text);
                all.extend(&f.alternatives);
                assert_ne!(f.certainty, Certainty::Unstated, "{name} {}", f.id);
            }
            for b in &p.results {
                all.push(&b.title);
                match &b.content {
                    Content::Table { columns, rows } => {
                        all.extend(columns);
                        for r in rows {
                            assert_eq!(r.len(), columns.len(), "{name} {}", b.id);
                            all.extend(r);
                        }
                    }
                    Content::Chart {
                        value_label,
                        row_label,
                        rows,
                        ..
                    } => {
                        all.extend([value_label, row_label]);
                        assert!(!rows.is_empty() && rows.iter().all(|r| !r.values.is_empty()));
                    }
                    Content::Value(v) => all.push(v),
                    Content::Other(k) => panic!("{name}: Art {k}"),
                }
            }
            for q in &p.quality {
                all.push(&q.label);
                all.extend(&q.requirement);
            }
            all.extend(p.meaning.iter().chain(&p.method).chain(&p.validation));
            all.extend(p.limits.iter().map(|l| &l.0));
            assert!(!p.validation.is_empty() && !p.method.is_empty());
            for m in all {
                let t = p.text(m, lang);
                assert!(!t.contains("{ $") && !t.contains("\"key\""), "{name}: {t}");
            }
        }
        assert!(p.paper.as_deref().unwrap().starts_with("https://doi.org/"));
        assert!(!p.references.is_empty());
    }
}

#[test]
fn findings_and_charts_as_the_tools_write_them() {
    let apoe = part("apoe.report.json");
    assert!(
        apoe.text(&apoe.findings[0].text, Lang::En)
            .starts_with("APOE genotype: ε2/ε3")
    );
    let chart = |p: &Part, id: &str| {
        let b = p.results.iter().find(|b| b.id == id).unwrap();
        let Content::Chart { kind, rows, .. } = &b.content else {
            panic!()
        };
        let rows: Vec<(String, Vec<f64>)> = rows
            .iter()
            .map(|r| (p.text(&r.label, Lang::En), r.values.clone()))
            .collect();
        (*kind, rows)
    };
    let (kind, rows) = chart(&apoe, "reads");
    assert_eq!(kind, ChartKind::StackedBar);
    assert_eq!(rows[1], ("rs7412".to_string(), vec![27.0, 31.0, 0.0]));
    let (kind, rows) = chart(&part("kir.report.json"), "resolution");
    assert_eq!(kind, ChartKind::Bar);
    assert_eq!(rows[2], ("5".to_string(), vec![17.0]));
}

#[test]
fn a_changed_number_breaks_the_checksum() {
    let text = std::fs::read_to_string(data("apoe.report.json")).unwrap();
    let changed = text.replacen("\"value\": 48", "\"value\": 49", 1);
    assert_ne!(text, changed);
    let p = Part::parse(&data("x"), &changed).unwrap();
    assert_eq!(p.checksum, Checksum::Wrong);
}

/// Sollwerte mit pysam (htslib) aus derselben Datei: Basenzahlen, Tiefe, Abweichungen.
#[test]
fn depth_bases_and_mismatches_equal_htslib() {
    let g = Genome::grch38();
    let mut s = Source::open(&data("apoe_hg002.bam")).unwrap();
    let region = g.parse_region("chr19:44908600-44908900").unwrap();
    let d = s.detail(region, &|| false).unwrap().unwrap();
    let at = |p: u32| d.counts[(p - region.start) as usize];
    assert_eq!(at(44_908_684), [0, 0, 1, 54, 0]);
    assert_eq!(at(44_908_822), [0, 30, 1, 30, 0]);
    let bases: u32 = d.counts.iter().flat_map(|c| &c[..4]).sum();
    assert_eq!(bases, 17_043);
    for (n, c) in d.depth.iter().zip(&d.counts) {
        assert_eq!(*n, c.iter().sum::<u32>());
    }
    assert!(!d.no_md);
    assert_eq!(d.reads.len(), 165);
    let mm: usize = d.reads.iter().map(|r| r.mismatches.len()).sum();
    assert_eq!(mm, 101);
    for r in &d.reads {
        for p in &r.pieces {
            if let Piece::Match { len, read, .. } = p {
                assert!((read + len) as usize <= r.bases.len());
            }
        }
    }
    // Abbruch und leeres Chromosom
    let far = g.parse_region("chr1:1000000-1000100").unwrap();
    assert!(s.detail(far, &|| false).unwrap().unwrap().reads.is_empty());
    // schmaler Ausschnitt mitten in den Lesungen: dieselbe Tiefe wie im breiten
    let one = g.parse_region("chr19:44908822").unwrap();
    let n = s.detail(one, &|| false).unwrap().unwrap();
    assert_eq!(n.depth, [d.depth[(44_908_822 - region.start) as usize]]);
    // Datenmenge aus dem Index nur dort, wo Lesungen sind
    let profile = s.profile(g.contig("19").unwrap());
    assert!(profile.iter().all(|&x| x >= 0.0));
}
