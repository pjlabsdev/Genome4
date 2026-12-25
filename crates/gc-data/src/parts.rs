//! Die Teile des Datenordners: was sie brauchen, wie sie entstehen, wie man sie prüft.

use std::ffi::OsStr;
use std::path::{Path, PathBuf};

use serde_json::json;

use crate::error::{self, DataError, Result};
use crate::pins::{self, FilePin, RefSource};
use crate::progress::Progress;
use crate::reference::{self, Spec};
use crate::state::{self, FileEntry, PartEntry, State};
use crate::{GetOptions, IndexBuilder, PartState, PartStatus, hash, http, tools, zip};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Part {
    Ref,
    Index,
    Hla,
    Kir,
    Anno,
    Loci,
}

const REF: &str = "ref/GRCh38.fa";
const FAI: &str = "ref/GRCh38.fa.fai";
const INDEX: &str = "ref/GRCh38.gcfm";

impl Part {
    /// In der Reihenfolge, in der `get all` arbeitet.
    pub const ALL: &'static [Part] = &[
        Part::Ref,
        Part::Index,
        Part::Hla,
        Part::Kir,
        Part::Anno,
        Part::Loci,
    ];

    pub fn id(self) -> &'static str {
        match self {
            Part::Ref => "ref",
            Part::Index => "index",
            Part::Hla => "hla",
            Part::Kir => "kir",
            Part::Anno => "anno",
            Part::Loci => "loci",
        }
    }

    pub fn parse(s: &str) -> Option<Part> {
        Part::ALL.iter().copied().find(|p| p.id() == s)
    }

    /// Das Programm, das diesen Teil baut oder lädt.
    fn tool(self) -> Option<&'static str> {
        match self {
            Part::Ref | Part::Index => None,
            Part::Hla => Some("hla-wgs"),
            Part::Kir => Some("kir-wgs"),
            Part::Anno => Some("anno-wgs"),
            Part::Loci => Some("loci-wgs"),
        }
    }

    fn version(self) -> &'static str {
        match self {
            Part::Ref => pins::REF_VERSION,
            Part::Index => pins::INDEX_VERSION,
            Part::Hla => pins::HLA_VERSION,
            Part::Kir => pins::KIR_VERSION,
            Part::Anno | Part::Loci => "",
        }
    }

    fn source(self) -> &'static str {
        match self {
            Part::Ref => "NCBI, ersatzweise 1000 Genomes Project",
            Part::Index => "hier gebaut aus der Referenz",
            Part::Hla => "ANHIG/IMGTHLA (GitHub), hier gebaut mit hla-wgs",
            Part::Kir => "ANHIG/IPDKIR (GitHub), hier gebaut mit kir-wgs",
            Part::Anno => "Datenpaket von anno-wgs",
            Part::Loci => "Einrichtung von loci-wgs",
        }
    }

    fn license(self) -> &'static str {
        match self {
            Part::Ref | Part::Index => "frei (GRC, NCBI)",
            Part::Hla | Part::Kir => "CC BY-ND",
            Part::Anno => "je Quelle, siehe anno-wgs",
            Part::Loci => "je Quelle, siehe loci-wgs",
        }
    }

    fn needed_by(self) -> &'static [&'static str] {
        match self {
            Part::Ref => &["call", "anno", "cnv", "sv", "loci"],
            Part::Index => &["fq2bam"],
            Part::Hla => &["hla"],
            Part::Kir => &["kir"],
            Part::Anno => &["anno"],
            Part::Loci => &["loci"],
        }
    }

    pub(crate) fn final_bytes(self) -> Option<u64> {
        match self {
            Part::Ref => Some(pins::REFERENCE.bytes),
            Part::Index => Some(pins::INDEX_BYTES),
            // gebaute Datenbank mit den Dateien daneben
            Part::Hla => Some(30_000_000),
            Part::Kir => Some(5_300_000),
            Part::Anno | Part::Loci => None,
        }
    }

    pub(crate) fn temp_bytes(self) -> u64 {
        match self {
            Part::Ref => pins::REF_SOURCE_BYTES,
            // hla.dat ausgepackt und das Archiv
            Part::Hla => 400_000_000,
            Part::Kir => pins::KIR_DAT.bytes,
            _ => 0,
        }
    }

    /// Was von einem früheren Lauf schon da ist und Platz belegt.
    pub(crate) fn part_bytes(self, dir: &Path) -> u64 {
        match self {
            Part::Ref => folder_bytes(&dir.join("ref"), |n| {
                n.starts_with("quelle") || n.starts_with("GRCh38.fa")
            }),
            Part::Index => folder_bytes(&dir.join("ref"), |n| n.starts_with("GRCh38.gcfm")),
            _ => folder_bytes(&dir.join(self.id()), |_| true),
        }
    }

    pub(crate) fn status(self, dir: &Path, state: &State) -> PartStatus {
        let mut s = PartStatus {
            id: self.id(),
            state: PartState::Missing,
            bytes_needed: self.final_bytes(),
            bytes_present: self.part_bytes(dir),
            version: self.version().to_string(),
            version_present: None,
            source: self.source(),
            license: self.license(),
            command: format!("genome data get {}", self.id()),
            needed_by: self.needed_by(),
            note: None,
        };
        if matches!(self, Part::Anno | Part::Loci) {
            self.ask_tool(dir, &mut s);
            return s;
        }
        match state.parts.get(self.id()) {
            Some(e) if e.complete(dir) => {
                s.version_present = Some(e.version.clone());
                let format = self.wanted_format();
                s.state = if e.version != self.version() {
                    PartState::Outdated
                } else if format.as_ref().is_some_and(|f| *f != e.built_with) {
                    s.note = Some("Das Programm erwartet ein neueres Format der Datenbank".into());
                    PartState::Outdated
                } else {
                    PartState::Ready
                };
            }
            _ if s.bytes_present > 0 => s.state = PartState::Partial,
            _ => {}
        }
        if s.state != PartState::Ready
            && let Some(t) = self.tool()
            && tools::find(t).is_none()
        {
            s.note = Some(format!("Das Programm {t} fehlt"));
        }
        s
    }

    /// Format, das das zuständige Programm schreibt und liest (hla-wgs nennt es selbst).
    fn wanted_format(self) -> Option<String> {
        if self == Part::Kir {
            return Some(pins::KIR_FORMAT.into());
        }
        if self != Part::Hla {
            return None;
        }
        let (code, out) = tools::ask(&tools::find("hla-wgs")?, &["--db-format"])?;
        (code == 0 && !out.is_empty()).then(|| format!("hla-wgs Format {out}"))
    }

    /// Diese Teile verwaltet ihr eigenes Programm mit eigenem Manifest.
    fn ask_tool(self, dir: &Path, s: &mut PartStatus) {
        let name = self.tool().unwrap_or_default();
        let folder = dir.join(self.id());
        if s.bytes_present > 0 {
            s.state = PartState::Partial;
        }
        let Some(program) = tools::find(name) else {
            s.note = Some(format!("Das Programm {name} fehlt"));
            return;
        };
        // Auch ohne Ordner fragen: so steht die Größe schon vor dem Laden fest.
        let folder = folder.to_string_lossy();
        let answer = match self {
            Part::Anno => tools::ask(
                &program,
                &["paket", "pruefen", &folder, "--schnell", "--json"],
            ),
            _ => tools::ask(&program, &["setup", &folder, "--check"]),
        };
        if let Some((code, text)) = answer {
            if code == 0 {
                s.state = PartState::Ready;
            }
            if self == Part::Loci {
                s.bytes_needed = Some(s.bytes_present + missing_bytes(&text));
            } else if let Ok(v) = serde_json::from_str::<serde_json::Value>(&text) {
                s.bytes_needed = v["bytes_needed"].as_u64();
                if let Some(x) = v["pack_version"].as_str() {
                    s.version = x.to_string();
                }
            }
        }
    }

    pub(crate) fn get(self, dir: &Path, state: &mut State, o: &GetOptions<'_>) -> Result<()> {
        // Bis der Teil wieder fertig ist, gilt er nicht als geprüft.
        if state.parts.remove(self.id()).is_some() {
            state::save(dir, state)?;
        }
        let entry = match self {
            Part::Ref => {
                make_folder(&dir.join("ref"))?;
                get_reference(
                    dir,
                    &pins::REFERENCE,
                    pins::REF_SOURCES,
                    o.from.as_deref().filter(|p| !p.is_dir()),
                    &|| http::Client::new(),
                )?
            }
            Part::Index => {
                if self_missing(Part::Ref, dir, state) {
                    return Err(DataError::new(
                        "DATEN.REFERENZ_FEHLT",
                        "Der Index braucht die Referenz, sie ist noch nicht fertig",
                        json!({ "datei": dir.join(REF).display().to_string() }),
                        "Die Referenz wurde nicht geladen oder der Download ist gescheitert",
                        "Erst genome data get ref, dann genome data get index",
                    ));
                }
                get_index(dir, o.build_index)?
            }
            Part::Hla => get_hla(dir)?,
            Part::Kir => get_kir(dir)?,
            Part::Anno | Part::Loci => {
                let name = self.tool().unwrap_or_default();
                let program = tools::need(name)?;
                let folder = dir.join(self.id());
                make_folder(&folder)?;
                let log = dir.join(format!("{name}.ausgabe.txt"));
                if self == Part::Loci {
                    let args = ["setup".as_ref(), folder.as_os_str()];
                    return tools::run(self.id(), &program, &args, &log, None);
                }
                // anno-wgs schreibt seinen Fortschritt nach `PREFIX.log.jsonl`.
                let prefix = dir.join(name);
                let own_log = dir.join(format!("{name}.log.jsonl"));
                remove(&own_log)?;
                let mut args: Vec<&OsStr> = vec![
                    "paket".as_ref(),
                    "laden".as_ref(),
                    folder.as_os_str(),
                    "--log".as_ref(),
                    prefix.as_os_str(),
                ];
                if let Some(source) = o.from.as_deref().filter(|p| p.is_dir()) {
                    args.extend(["--quelle".as_ref(), source.as_os_str()]);
                }
                return tools::run(self.id(), &program, &args, &log, Some(&own_log));
            }
        };
        state.parts.insert(self.id().to_string(), entry);
        state::save(dir, state)
    }

    pub(crate) fn verify(self, dir: &Path, state: &mut State) -> Result<()> {
        if matches!(self, Part::Anno | Part::Loci) {
            let folder = dir.join(self.id());
            let name = self.tool().unwrap_or_default();
            if !folder.is_dir() {
                return Ok(());
            }
            let program = tools::need(name)?;
            let log = dir.join(format!("{name}.ausgabe.txt"));
            let args: Vec<&OsStr> = match self {
                Part::Anno => vec!["paket".as_ref(), "pruefen".as_ref(), folder.as_os_str()],
                _ => vec!["setup".as_ref(), folder.as_os_str(), "--check".as_ref()],
            };
            return tools::run(self.id(), &program, &args, &log, None).map_err(|e| DataError {
                action: format!("genome data get {} stellt den Teil wieder her", self.id()),
                ..e
            });
        }
        let Some(entry) = state.parts.get(self.id()).cloned() else {
            return Ok(());
        };
        for f in &entry.files {
            let path = dir.join(&f.path);
            let mut progress = Progress::new(self.id(), format!("{} prüfen", f.path), f.bytes);
            let found = hash::file(&path, |n| progress.tick(n));
            if !matches!(&found, Ok((b, s)) if *b == f.bytes && *s == f.sha256) {
                state.parts.remove(self.id());
                state::save(dir, state)?;
                return Err(DataError::new(
                    "DATEN.BESCHAEDIGT",
                    match found {
                        Ok(_) => format!("{} hat sich seit dem Fertigstellen verändert", f.path),
                        Err(e) => format!("{} ist nicht lesbar: {e}", f.path),
                    },
                    json!({ "teil": self.id(), "datei": path.display().to_string() }),
                    "Datei überschrieben oder gelöscht, oder Fehler des Datenträgers",
                    format!("genome data get {} stellt den Teil wieder her", self.id()),
                ));
            }
        }
        gc_log::info(
            "DATEN.GEPRUEFT",
            "Prüfsummen stimmen",
            json!({ "teil": self.id(), "dateien": entry.files.len() }),
        );
        Ok(())
    }
}

/// Zeilen `pfad<TAB>bytes<TAB>adresse` aus `loci-wgs setup DIR --check`: was noch zu laden ist.
fn missing_bytes(text: &str) -> u64 {
    text.lines()
        .filter_map(|l| l.split('\t').nth(1)?.parse::<u64>().ok())
        .sum()
}

fn self_missing(part: Part, dir: &Path, state: &State) -> bool {
    part.status(dir, state).state != PartState::Ready
}

fn folder_bytes(folder: &Path, wanted: impl Fn(&str) -> bool) -> u64 {
    fn walk(folder: &Path, wanted: &dyn Fn(&str) -> bool) -> u64 {
        let Ok(list) = std::fs::read_dir(folder) else {
            return 0;
        };
        list.flatten()
            .filter(|e| wanted(&e.file_name().to_string_lossy()))
            .map(|e| match e.path().metadata() {
                Ok(m) if m.is_dir() => walk(&e.path(), &|_| true),
                Ok(m) => m.len(),
                Err(_) => 0,
            })
            .sum()
    }
    walk(folder, &wanted)
}

fn make_folder(p: &Path) -> Result<()> {
    std::fs::create_dir_all(p).map_err(|e| error::io(p, &e))
}

fn rename(from: &Path, to: &Path) -> Result<()> {
    std::fs::rename(from, to).map_err(|e| error::io(to, &e))
}

fn remove(p: &Path) -> Result<()> {
    match std::fs::remove_file(p) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => Err(error::io(p, &e)),
        _ => Ok(()),
    }
}

fn remove_folder(p: &Path) -> Result<()> {
    match std::fs::remove_dir_all(p) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => Err(error::io(p, &e)),
        _ => Ok(()),
    }
}

fn hashed(part: &'static str, path: &Path) -> Result<(u64, String)> {
    let total = std::fs::metadata(path)
        .map_err(|e| error::io(path, &e))?
        .len();
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    let mut progress = Progress::new(part, format!("{name} prüfen"), total);
    hash::file(path, |n| progress.tick(n)).map_err(|e| error::io(path, &e))
}

fn entry(version: &str, source: &str, files: Vec<FileEntry>) -> PartEntry {
    PartEntry {
        version: version.to_string(),
        source: source.to_string(),
        built_with: String::new(),
        files,
    }
}

type ClientMaker<'a> = &'a dyn Fn() -> Result<http::Client>;

fn get_reference(
    dir: &Path,
    spec: &Spec,
    sources: &[RefSource],
    from: Option<&Path>,
    client: ClientMaker<'_>,
) -> Result<PartEntry> {
    let (fa, fai) = (dir.join(REF), dir.join(FAI));
    let part = dir.join("ref/GRCh38.fa.part");
    let done = |source: &str| -> Result<PartEntry> {
        let text = spec.fai();
        std::fs::write(&fai, &text).map_err(|e| error::io(&fai, &e))?;
        let (bytes, sha256) = hash::file(&fai, |_| {}).map_err(|e| error::io(&fai, &e))?;
        for i in 0..sources.len() {
            remove(&dir.join(format!("ref/quelle{i}.part")))?;
        }
        Ok(entry(
            pins::REF_VERSION,
            source,
            vec![
                FileEntry {
                    path: REF.into(),
                    bytes: spec.bytes,
                    sha256: spec.sha256.into(),
                },
                FileEntry {
                    path: FAI.into(),
                    bytes,
                    sha256,
                },
            ],
        ))
    };
    // Eine schon vorhandene Datei gilt, wenn ihre Prüfsumme stimmt.
    if std::fs::metadata(&fa).is_ok_and(|m| m.len() == spec.bytes)
        && hashed("ref", &fa)?.1 == spec.sha256
    {
        return done("vorhandene Datei");
    }
    if let Some(source) = from {
        gc_log::input_file("referenz", source);
        reference::normalize(source, &part, spec)?;
        rename(&part, &fa)?;
        return done(&source.display().to_string());
    }
    let client = client()?;
    let mut last = None;
    // Angefangenes zuerst: Was ein früherer Lauf geladen hat, soll nicht umsonst gewesen sein.
    let raw_path = |i: usize| dir.join(format!("ref/quelle{i}.part"));
    let begun = |i: usize| std::fs::metadata(raw_path(i)).map_or(0, |m| m.len());
    let mut order: Vec<usize> = (0..sources.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(begun(i)));
    for (n, i) in order.into_iter().enumerate() {
        let source = &sources[i];
        let raw = raw_path(i);
        let mut progress = None;
        let outcome = client
            .fetch(source.url, &raw, source.bytes, |have, total| {
                progress
                    .get_or_insert_with(|| {
                        Progress::new("ref", "Referenz laden", total.unwrap_or(0))
                    })
                    .tick(have);
            })
            .and_then(|_| {
                reference::normalize(&raw, &part, spec).inspect_err(|_| {
                    // Der Inhalt ist falsch, Fortsetzen hilft hier nicht.
                    let _ = std::fs::remove_file(&raw);
                })
            });
        match outcome {
            Ok(()) => {
                rename(&part, &fa)?;
                return done(source.url);
            }
            Err(e) if e.code == "DATEN.DATEI" => return Err(e),
            Err(e) => {
                gc_log::warn(
                    "DATEN.QUELLE_AUSGEFALLEN",
                    "Quelle nicht brauchbar",
                    json!({ "url": source.url, "ursache": e.what, "weitere_quellen": sources.len() - n - 1 }),
                );
                last = Some(e);
            }
        }
    }
    Err(last.expect("mindestens eine Quelle"))
}

fn get_index(dir: &Path, build: IndexBuilder<'_>) -> Result<PartEntry> {
    let to = dir.join(INDEX);
    let part = dir.join("ref/GRCh38.gcfm.part");
    let ready = |sha256: String| {
        entry(
            pins::INDEX_VERSION,
            "hier gebaut",
            vec![FileEntry {
                path: INDEX.into(),
                bytes: pins::INDEX_BYTES,
                sha256,
            }],
        )
    };
    let right = |p: &Path| -> Result<Option<String>> {
        if !std::fs::metadata(p).is_ok_and(|m| m.len() == pins::INDEX_BYTES) {
            return Ok(None);
        }
        let (_, sha) = hashed("index", p)?;
        Ok((sha == pins::INDEX_SHA256).then_some(sha))
    };
    if let Some(sha) = right(&to)? {
        return Ok(ready(sha));
    }
    // Gemessen: Spitze 5,3 GB beim ganzen Genom (Linux, 4 Kerne).
    const COMFORTABLE: u64 = 8 << 30;
    if let Some(ram) = gc_sys::physical_memory_bytes().filter(|&r| r < COMFORTABLE) {
        gc_log::warn(
            "DATEN.WENIG_SPEICHER",
            "Der Index-Bau braucht bis zu 5,3 GB Arbeitsspeicher und kann hier lange dauern",
            json!({ "arbeitsspeicher_bytes": ram }),
        );
    }
    let failed = |what: String| {
        DataError::new(
            "DATEN.INDEX",
            what,
            json!({ "datei": part.display().to_string() }),
            "Zu wenig Arbeitsspeicher oder Platz, oder beschädigter Speicher",
            "Andere Programme schließen, Platz prüfen und genome data get index noch einmal starten",
        )
    };
    build(&dir.join(REF), &part).map_err(|e| failed(format!("Index-Bau gescheitert: {e}")))?;
    let Some(sha) = right(&part)? else {
        return Err(failed(
            "Der gebaute Index stimmt nicht mit dem Sollwert überein".into(),
        ));
    };
    rename(&part, &to)?;
    Ok(ready(sha))
}

/// Lädt eine Datei mit fester Prüfsumme nach `folder`. Ist sie dort schon richtig, geschieht nichts.
fn fetch_pinned(
    client: &http::Client,
    part: &'static str,
    pin: &FilePin,
    folder: &Path,
) -> Result<PathBuf> {
    let to = folder.join(pin.name);
    let is_right = |p: &Path| {
        std::fs::metadata(p).is_ok_and(|m| m.len() == pin.bytes)
            && hash::file(p, |_| {}).is_ok_and(|(_, s)| s == pin.sha256)
    };
    if is_right(&to) {
        return Ok(to);
    }
    let raw = folder.join(format!("{}.part", pin.name));
    // Zweiter Anlauf von vorn: Ein alter Rest kann den Inhalt verdorben haben.
    for _ in 0..2 {
        let mut progress = Progress::new(part, format!("{} laden", pin.name), pin.bytes);
        client.fetch(pin.url, &raw, Some(pin.bytes), |n, _| progress.tick(n))?;
        if is_right(&raw) {
            rename(&raw, &to)?;
            return Ok(to);
        }
        remove(&raw)?;
    }
    Err(DataError::new(
        "DATEN.PRUEFSUMME",
        format!("{} hat zweimal eine falsche Prüfsumme", pin.name),
        json!({ "url": pin.url, "sha256_soll": pin.sha256 }),
        "Die Quelle liefert einen anderen Inhalt, oder ein Proxy verändert ihn",
        "Später oder aus einem anderen Netz noch einmal versuchen; bleibt es dabei, melden",
    ))
}

/// Tauscht den fertigen Ordner `part` gegen den bisherigen und liefert seine Dateien.
fn install(dir: &Path, id: &'static str, part: &Path) -> Result<Vec<FileEntry>> {
    let to = dir.join(id);
    let old = dir.join(format!("{id}.alt"));
    remove_folder(&old)?;
    if to.exists() {
        rename(&to, &old)?;
    }
    rename(part, &to)?;
    remove_folder(&old)?;
    let mut names: Vec<_> = std::fs::read_dir(&to)
        .map_err(|e| error::io(&to, &e))?
        .flatten()
        .map(|e| e.file_name().to_string_lossy().to_string())
        .collect();
    names.sort();
    names
        .into_iter()
        .map(|n| {
            let (bytes, sha256) = hashed(id, &to.join(&n))?;
            Ok(FileEntry {
                path: format!("{id}/{n}"),
                bytes,
                sha256,
            })
        })
        .collect()
}

fn get_hla(dir: &Path) -> Result<PartEntry> {
    let program = tools::need("hla-wgs")?;
    let client = http::Client::new()?;
    // Geladenes überlebt einen gescheiterten Bau, der Bau selbst beginnt immer in einem leeren Ordner.
    let (loads, part) = (dir.join("hla.laden"), dir.join("hla.part"));
    make_folder(&loads)?;
    remove_folder(&part)?;
    make_folder(&part)?;
    let archive = fetch_pinned(&client, "hla", &pins::HLA_DAT_ZIP, &loads)?;
    let freq = fetch_pinned(&client, "hla", &pins::HLA_FREQ, &loads)?;
    for pin in pins::HLA_BESIDE {
        fetch_pinned(&client, "hla", pin, &loads)?;
    }
    let dat = loads.join("hla.dat");
    let unpack = || -> std::io::Result<()> {
        let mut out = std::fs::File::create(&dat)?;
        zip::extract(&std::fs::read(&archive)?, "hla.dat", &mut out)?;
        Ok(())
    };
    unpack().map_err(|e| error::io(&dat, &e))?;
    tools::run(
        "hla",
        &program,
        &[
            "build-db".as_ref(),
            dat.as_os_str(),
            freq.as_os_str(),
            part.as_os_str(),
        ],
        &dir.join("hla-wgs.ausgabe.txt"),
        None,
    )?;
    expect_files(
        "hla-wgs",
        &part,
        &["hladb.json.gz", "panel.fa", "panel.fa.mask.bed", "format"],
    )?;
    for pin in pins::HLA_BESIDE {
        rename(&loads.join(pin.name), &part.join(pin.name))?;
    }
    let format = std::fs::read_to_string(part.join("format")).unwrap_or_default();
    let mut e = entry(
        pins::HLA_VERSION,
        pins::HLA_DAT_ZIP.url,
        install(dir, "hla", &part)?,
    );
    e.built_with = format!("hla-wgs Format {}", format.trim());
    remove_folder(&loads)?;
    Ok(e)
}

fn get_kir(dir: &Path) -> Result<PartEntry> {
    let program = tools::need("kir-wgs")?;
    let client = http::Client::new()?;
    let (loads, part) = (dir.join("kir.laden"), dir.join("kir.part"));
    make_folder(&loads)?;
    remove_folder(&part)?;
    make_folder(&part)?;
    let dat = fetch_pinned(&client, "kir", &pins::KIR_DAT, &loads)?;
    let log = dir.join("kir-wgs.ausgabe.txt");
    tools::run(
        "kir",
        &program,
        &["build-db".as_ref(), dat.as_os_str(), part.as_os_str()],
        &log,
        None,
    )?;
    expect_files("kir-wgs", &part, &["kirdb.json.gz"])?;
    // das Programm muss seine eigene Datenbank lesen können
    tools::run(
        "kir",
        &program,
        &["--check-db".as_ref(), part.as_os_str()],
        &log,
        None,
    )?;
    let mut e = entry(
        pins::KIR_VERSION,
        pins::KIR_DAT.url,
        install(dir, "kir", &part)?,
    );
    e.built_with = pins::KIR_FORMAT.into();
    remove_folder(&loads)?;
    Ok(e)
}

fn expect_files(program: &str, folder: &Path, names: &[&str]) -> Result<()> {
    for n in names {
        let p = folder.join(n);
        if !std::fs::metadata(&p).is_ok_and(|m| m.len() > 0) {
            return Err(DataError::new(
                "DATEN.KINDPROZESS",
                format!("{program} hat {n} nicht geschrieben"),
                json!({ "datei": p.display().to_string() }),
                "Die Version des Programms passt nicht zu dieser Version von genome",
                "Das vollständige Genome-Paket verwenden",
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::tests::{SMALL, small_source};

    fn folder(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("gc-data-teile-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("ref")).unwrap();
        d
    }

    fn no_client() -> Result<http::Client> {
        panic!("darf nichts laden")
    }

    #[test]
    fn a_given_reference_needs_no_download_and_is_recognized_again() {
        let d = folder("von");
        let src = d.join("eigene.fa");
        std::fs::write(&src, small_source()).unwrap();
        let first = get_reference(&d, &SMALL, &[], Some(&src), &no_client).unwrap();
        assert!(first.complete(&d));
        assert!(!d.join("ref/GRCh38.fa.part").exists());
        // ohne Zustandsdatei: die fertige Datei wird an der Prüfsumme erkannt
        let again = get_reference(&d, &SMALL, &[], None, &no_client).unwrap();
        assert_eq!(first.files, again.files);
        std::fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn verify_finds_a_changed_file_and_drops_the_part() {
        let d = folder("pruefen");
        let src = d.join("eigene.fa");
        std::fs::write(&src, small_source()).unwrap();
        let mut state = state::load(&d);
        let e = get_reference(&d, &SMALL, &[], Some(&src), &no_client).unwrap();
        state.parts.insert("ref".into(), e);
        state::save(&d, &state).unwrap();
        Part::Ref.verify(&d, &mut state).unwrap();
        assert_eq!(Part::Ref.status(&d, &state).state, PartState::Ready);
        // gleiche Größe, eine andere Base: nur die Prüfsumme sieht es
        let text = std::fs::read_to_string(d.join(REF)).unwrap();
        std::fs::write(d.join(REF), text.replacen("ACG", "ACC", 1)).unwrap();
        assert_eq!(Part::Ref.status(&d, &state).state, PartState::Ready);
        let e = Part::Ref.verify(&d, &mut state).unwrap_err();
        assert_eq!(e.code, "DATEN.BESCHAEDIGT");
        assert_eq!(
            Part::Ref.status(&d, &state::load(&d)).state,
            PartState::Partial
        );
        std::fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn a_new_folder_replaces_the_old_one_completely() {
        let d = folder("tausch");
        std::fs::create_dir_all(d.join("kir")).unwrap();
        std::fs::write(d.join("kir/alt.txt"), "alt").unwrap();
        std::fs::create_dir_all(d.join("kir.part")).unwrap();
        std::fs::write(d.join("kir.part/neu.txt"), "neu").unwrap();
        let files = install(&d, "kir", &d.join("kir.part")).unwrap();
        assert_eq!(files.len(), 1);
        assert_eq!(files[0].path, "kir/neu.txt");
        assert!(!d.join("kir/alt.txt").exists() && !d.join("kir.alt").exists());
        std::fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn an_index_that_differs_from_the_pin_is_never_installed() {
        let d = folder("index");
        let build =
            |_: &Path, out: &Path| std::fs::write(out, b"falsch").map_err(|e| e.to_string());
        assert_eq!(get_index(&d, &build).unwrap_err().code, "DATEN.INDEX");
        assert!(!d.join(INDEX).exists());
        std::fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn missing_files_of_loci_are_summed_up() {
        let text = "[setup] 2 of 44 files missing in x, 3 MB to download\n\
                    mt/tree.xml\t1949319\thttps://a/b\ny/pos.txt\t681\thttps://a/c";
        assert_eq!(missing_bytes(text), 1_950_000);
        assert_eq!(missing_bytes(""), 0);
    }

    #[test]
    fn a_newer_pin_makes_the_part_outdated() {
        let d = folder("alt");
        std::fs::create_dir_all(d.join("kir")).unwrap();
        std::fs::write(d.join("kir/kirdb.json.gz"), "x").unwrap();
        let mut state = state::load(&d);
        let file = FileEntry {
            path: "kir/kirdb.json.gz".into(),
            bytes: 1,
            sha256: String::new(),
        };
        state.parts.insert(
            "kir".into(),
            entry("IPD-KIR 2.14.0", "", vec![file.clone()]),
        );
        let s = Part::Kir.status(&d, &state);
        assert_eq!(s.state, PartState::Outdated);
        assert_eq!(s.version_present.as_deref(), Some("IPD-KIR 2.14.0"));
        // gleiche Fassung, aber mit einem älteren kir-wgs gebaut
        let mut e = entry(pins::KIR_VERSION, "", vec![file]);
        state.parts.insert("kir".into(), e.clone());
        assert_eq!(Part::Kir.status(&d, &state).state, PartState::Outdated);
        e.built_with = pins::KIR_FORMAT.into();
        state.parts.insert("kir".into(), e);
        assert_eq!(Part::Kir.status(&d, &state).state, PartState::Ready);
        std::fs::remove_dir_all(d).unwrap();
    }
}
