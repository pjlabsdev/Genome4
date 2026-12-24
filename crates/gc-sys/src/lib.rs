//! Systemnahes je Prozessor und Betriebssystem. Fachcode ruft nur diese Funktionen auf und
//! enthält selbst keine Befehle für einen bestimmten Prozessor.

pub mod simd;

/// Bittet den Prozessor, die Speicherzeile mit `value` schon in den Cache zu holen, weil sie
/// gleich gelesen wird. Ändert nichts am Ergebnis eines Programms: Auf x86_64 und aarch64 ist es
/// ein Hinweis-Befehl, der nie einen Fehler auslöst, auf anderen Prozessoren geschieht nichts.
#[inline(always)]
pub fn prefetch<T>(value: &T) {
    let p = value as *const T;
    #[cfg(target_arch = "x86_64")]
    // SAFETY: `prefetch` liest nichts und schreibt nichts; ein Hinweis auf eine gültige Adresse
    // aus einer Referenz.
    unsafe {
        use std::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
        _mm_prefetch(p.cast::<i8>(), _MM_HINT_T0);
    }
    #[cfg(target_arch = "aarch64")]
    // SAFETY: `prfm` ist ein reiner Hinweis, er greift nicht auf den Speicher zu und löst keinen
    // Fehler aus.
    unsafe {
        std::arch::asm!("prfm pldl1keep, [{0}]", in(reg) p, options(nostack, readonly, preserves_flags));
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    let _ = p;
}

/// Führt `f` mit AVX2 übersetzt aus, wenn der Prozessor AVX2 kann, sonst wie übersetzt. Für
/// Schleifen, die der Übersetzer erst mit AVX2 in Vektorbefehle mit 32-Bit-Maximum verwandelt
/// (x86_64 setzt sonst nur SSE2 voraus). Das Ergebnis ist in beiden Fällen dasselbe, weil derselbe
/// Code läuft; `f` sollte nur `#[inline(always)]`-Funktionen aufrufen, damit sie mit AVX2 übersetzt
/// werden. Auf anderen Prozessoren läuft `f` unverändert.
#[inline(always)]
pub fn with_avx2<R>(f: impl FnOnce() -> R) -> R {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        #[target_feature(enable = "avx2")]
        unsafe fn run<R>(f: impl FnOnce() -> R) -> R {
            f()
        }
        // SAFETY: der Prozessor kann AVX2, das hat die Abfrage eben gezeigt.
        return unsafe { run(f) };
    }
    f()
}

#[cfg(test)]
mod tests {
    use super::{prefetch, with_avx2};

    #[test]
    fn with_avx2_same_result() {
        let v: Vec<i32> = (0..10_000).map(|i| (i * 7919) % 1013 - 500).collect();
        let plain = v.iter().copied().max();
        assert_eq!(with_avx2(|| v.iter().copied().max()), plain);
    }

    #[test]
    fn prefetch_changes_nothing() {
        let data: Vec<u64> = (0..1024).collect();
        for x in &data {
            prefetch(x);
        }
        assert_eq!(data.iter().sum::<u64>(), 1023 * 1024 / 2);
    }
}

/// Arbeitsspeicher des Rechners in Bytes, wenn das Betriebssystem ihn verrät (Linux, macOS und
/// andere Unix-Systeme). Sonst `None`.
pub fn physical_memory_bytes() -> Option<u64> {
    #[cfg(unix)]
    {
        // SAFETY: `sysconf` liest nur zwei Systemwerte, ohne Zeiger.
        let (pages, size) = unsafe {
            (
                libc::sysconf(libc::_SC_PHYS_PAGES),
                libc::sysconf(libc::_SC_PAGESIZE),
            )
        };
        if pages > 0 && size > 0 {
            return Some(pages as u64 * size as u64);
        }
        None
    }
    #[cfg(not(unix))]
    {
        None
    }
}

/// Größter bisher belegter Arbeitsspeicher dieses Prozesses in Bytes (Spitze der residenten
/// Seiten, `getrusage`), wenn das Betriebssystem ihn verrät. Sonst `None`.
pub fn peak_memory_bytes() -> Option<u64> {
    #[cfg(unix)]
    {
        // SAFETY: `getrusage` füllt nur die übergebene, vollständig angelegte Struktur.
        let mut ru: libc::rusage = unsafe { std::mem::zeroed() };
        if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut ru) } != 0 || ru.ru_maxrss <= 0 {
            return None;
        }
        // macOS zählt in Bytes, Linux und die übrigen Unix-Systeme in KiB
        let unit = if cfg!(target_vendor = "apple") {
            1
        } else {
            1024
        };
        Some(ru.ru_maxrss as u64 * unit)
    }
    #[cfg(not(unix))]
    {
        None
    }
}

#[cfg(test)]
mod memory_tests {
    #[test]
    fn peak_memory_grows_with_a_touched_buffer_where_known() {
        let Some(before) = super::peak_memory_bytes() else {
            return;
        };
        let v = vec![1u8; 64 << 20];
        let after = super::peak_memory_bytes().expect("Spitze");
        assert!(std::hint::black_box(&v).iter().all(|&b| b == 1));
        assert!(after >= before && after >= 64 << 20, "{before} {after}");
    }

    #[test]
    fn physical_memory_is_plausible_where_known() {
        if let Some(bytes) = super::physical_memory_bytes() {
            assert!(bytes >= 64 << 20, "{bytes}");
        }
    }
}

/// Ordner von Genome 4 für Referenz, Datenbanken und die App, nach der Regel des
/// Betriebssystems. Er heißt nicht `Genome`, damit Genome 3.x auf demselben Rechner unberührt
/// bleibt. Windows: `LOCALAPPDATA`, weil die Daten zu groß für ein wanderndes Profil sind.
pub fn data_dir() -> Option<std::path::PathBuf> {
    let var = |k: &str| {
        let v = std::env::var_os(k).filter(|v| !v.is_empty());
        v.map(std::path::PathBuf::from)
    };
    if cfg!(target_os = "macos") {
        let support = |h: std::path::PathBuf| h.join("Library").join("Application Support");
        var("HOME").map(|h| support(h).join("Genome4"))
    } else if cfg!(windows) {
        var("LOCALAPPDATA").map(|d| d.join("Genome4"))
    } else {
        var("XDG_DATA_HOME")
            .or_else(|| var("HOME").map(|h| h.join(".local").join("share")))
            .map(|d| d.join("genome4"))
    }
}

/// Wo die App vor dem 24.12.2026 lag: neben [`data_dir`] statt darin.
pub fn former_app_dir() -> Option<std::path::PathBuf> {
    if cfg!(windows) {
        let roaming = std::env::var_os("APPDATA").filter(|v| !v.is_empty())?;
        return Some(std::path::PathBuf::from(roaming).join("Genome 4"));
    }
    let name = if cfg!(target_os = "macos") {
        "Genome 4"
    } else {
        "genome-4"
    };
    Some(data_dir()?.with_file_name(name))
}

/// Freier Platz in Bytes auf dem Datenträger von `path`, soweit ihn dieser Benutzer nutzen darf.
/// Gibt es den Pfad noch nicht, zählt der nächste vorhandene Ordner darüber.
pub fn free_disk_bytes(path: &std::path::Path) -> Option<u64> {
    let dir = path.ancestors().find(|p| p.is_dir())?;
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        let c = std::ffi::CString::new(dir.as_os_str().as_bytes()).ok()?;
        // SAFETY: `statvfs` füllt nur die übergebene, vollständig angelegte Struktur; der Pfad ist
        // eine gültige, mit Null beendete Zeichenkette.
        let mut s: libc::statvfs = unsafe { std::mem::zeroed() };
        if unsafe { libc::statvfs(c.as_ptr(), &mut s) } != 0 {
            return None;
        }
        #[allow(clippy::unnecessary_cast)] // Breite der Felder ist je System verschieden
        Some(s.f_bavail as u64 * s.f_frsize as u64)
    }
    #[cfg(windows)]
    {
        use std::os::windows::ffi::OsStrExt;
        #[link(name = "kernel32")]
        unsafe extern "system" {
            fn GetDiskFreeSpaceExW(
                dir: *const u16,
                available: *mut u64,
                total: *mut u64,
                free: *mut u64,
            ) -> i32;
        }
        let wide: Vec<u16> = dir.as_os_str().encode_wide().chain([0]).collect();
        let mut available = 0u64;
        // SAFETY: gültiger, mit Null beendeter Pfad; die beiden letzten Zeiger dürfen null sein.
        let ok = unsafe {
            GetDiskFreeSpaceExW(
                wide.as_ptr(),
                &mut available,
                std::ptr::null_mut(),
                std::ptr::null_mut(),
            )
        };
        (ok != 0).then_some(available)
    }
    #[cfg(not(any(unix, windows)))]
    {
        let _ = dir;
        None
    }
}

#[cfg(test)]
mod app_tests {
    #[test]
    fn free_space_also_for_a_path_that_does_not_exist_yet() {
        let dir = std::env::temp_dir();
        let bytes = super::free_disk_bytes(&dir.join("gibt es nicht").join("tief"));
        assert!(bytes.is_some_and(|b| b > 0), "{bytes:?}");
    }

    #[test]
    fn data_folder_is_not_the_one_of_genome_3() {
        for dir in [super::data_dir(), super::former_app_dir()] {
            let Some(dir) = dir else { continue };
            assert_ne!(dir.file_name().unwrap().to_ascii_lowercase(), "genome");
        }
    }
}

/// Schrift, die Menüs und Fenster dieses Systems benutzen.
pub struct UiFont {
    pub regular: Vec<u8>,
    /// Halbfett; `None`: `regular` ist eine variable Schrift mit Gewichtsachse.
    pub bold: Option<Vec<u8>>,
}

/// San Francisco (macOS) oder Segoe UI (Windows), vom System gelesen und nie mitgeliefert. Sonst
/// `None`: Linux kennt keine gemeinsame Systemschrift.
pub fn ui_font() -> Option<UiFont> {
    // Nur vollständige TrueType-Dateien; alles andere bliebe erst beim Zeichnen hängen.
    let read = |p: std::path::PathBuf| {
        let b = std::fs::read(p).ok()?;
        (b.len() > 10_000 && (b.starts_with(&[0, 1, 0, 0]) || b.starts_with(b"true"))).then_some(b)
    };
    if cfg!(target_os = "macos") {
        let regular = read("/System/Library/Fonts/SFNS.ttf".into())?;
        // Ohne Achsentabelle ließe sich das Gewicht nicht einstellen.
        let variable = regular[..regular.len().min(1024)]
            .windows(4)
            .any(|w| w == b"fvar");
        variable.then_some(UiFont {
            regular,
            bold: None,
        })
    } else if cfg!(windows) {
        let dir = std::env::var_os("WINDIR").unwrap_or_else(|| "C:\\Windows".into());
        let dir = std::path::PathBuf::from(dir).join("Fonts");
        let regular = read(dir.join("segoeui.ttf"))?;
        let bold = Some(read(dir.join("seguisb.ttf")).or_else(|| read(dir.join("segoeuib.ttf")))?);
        Some(UiFont { regular, bold })
    } else {
        None
    }
}

#[cfg(target_os = "macos")]
mod window_buttons;

/// Setzt die drei Fensterknöpfe von macOS auf die Mitte einer eigenen, `height` Punkte hohen
/// Titelleiste. In jedem Bild aufrufen, weil das System sie bei neuer Größe zurücksetzt. Auf
/// anderen Systemen geschieht nichts.
pub fn center_window_buttons(height: f64) {
    #[cfg(target_os = "macos")]
    window_buttons::center(height);
    #[cfg(not(target_os = "macos"))]
    let _ = height;
}

/// Hat der Prozessor die Befehle, die die Verschlüsselung in `gc-data` (graviola) voraussetzt?
pub fn has_crypto_extensions() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::is_x86_feature_detected as has;
        has!("aes")
            && has!("pclmulqdq")
            && has!("bmi1")
            && has!("bmi2")
            && has!("adx")
            && has!("avx")
            && has!("avx2")
    }
    #[cfg(target_arch = "aarch64")]
    {
        use std::arch::is_aarch64_feature_detected as has;
        has!("neon") && has!("aes") && has!("pmull") && has!("sha2")
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        false
    }
}

/// Wurde das Programm von außen gebeten aufzuhören (SIGTERM, SIGINT, SIGHUP)?
static STOP: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// SIGTERM, SIGINT und SIGHUP beenden das Programm nicht mehr sofort, sondern setzen nur ein
/// Zeichen, das [`stop_requested`] liest. So kann ein Ablauf erst sein laufendes Kindprogramm
/// beenden. Unter Windows ohne Wirkung.
pub fn catch_stop_signals() {
    #[cfg(unix)]
    {
        extern "C" fn note(_: libc::c_int) {
            STOP.store(true, std::sync::atomic::Ordering::SeqCst);
        }
        // SAFETY: Der Handler schreibt nur ein atomares Zeichen, das ist in Signalen erlaubt.
        unsafe {
            let handler = note as extern "C" fn(libc::c_int) as libc::sighandler_t;
            libc::signal(libc::SIGTERM, handler);
            libc::signal(libc::SIGINT, handler);
            libc::signal(libc::SIGHUP, handler);
        }
    }
}

pub fn stop_requested() -> bool {
    STOP.load(std::sync::atomic::Ordering::SeqCst)
}

/// Hält den Rechner wach, solange dieser Wert lebt (macOS und Windows). Der Bildschirm darf
/// ausgehen. Unter Linux ohne Wirkung.
pub struct Awake {
    #[cfg(target_os = "macos")]
    helper: Option<std::process::Child>,
}

pub fn keep_awake() -> Awake {
    #[cfg(target_os = "macos")]
    {
        // `caffeinate` gehört zu macOS und endet mit -w von selbst, auch nach einem Absturz.
        let helper = std::process::Command::new("/usr/bin/caffeinate")
            .args(["-i", "-w", &std::process::id().to_string()])
            .stdin(std::process::Stdio::null())
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::null())
            .spawn()
            .ok();
        Awake { helper }
    }
    #[cfg(windows)]
    {
        windows_awake(true);
        Awake {}
    }
    #[cfg(not(any(target_os = "macos", windows)))]
    {
        Awake {}
    }
}

impl Drop for Awake {
    fn drop(&mut self) {
        #[cfg(target_os = "macos")]
        if let Some(mut h) = self.helper.take() {
            let _ = h.kill();
            let _ = h.wait();
        }
        #[cfg(windows)]
        windows_awake(false);
    }
}

#[cfg(windows)]
fn windows_awake(on: bool) {
    const ES_CONTINUOUS: u32 = 0x8000_0000;
    const ES_SYSTEM_REQUIRED: u32 = 0x0000_0001;
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn SetThreadExecutionState(flags: u32) -> u32;
    }
    let flags = if on {
        ES_CONTINUOUS | ES_SYSTEM_REQUIRED
    } else {
        ES_CONTINUOUS
    };
    // SAFETY: Der Aufruf nimmt nur einen Zahlenwert und gibt den vorigen zurück.
    unsafe {
        SetThreadExecutionState(flags);
    }
}

/// Bittet ein anderes Programm, aufzuhören (SIGTERM). Unter Windows ohne Wirkung, dort beendet
/// der Aufrufer es hart.
pub fn terminate(pid: u32) {
    #[cfg(unix)]
    if let Ok(pid) = libc::pid_t::try_from(pid)
        && pid > 1
    {
        // SAFETY: `kill` mit einer festen Prozessnummer und einem gültigen Signal.
        unsafe {
            libc::kill(pid, libc::SIGTERM);
        }
    }
    #[cfg(not(unix))]
    let _ = pid;
}

#[cfg(test)]
mod disk_tests {
    #[test]
    fn free_space_is_known_for_an_existing_folder_only() {
        let free = super::free_disk_bytes(&std::env::temp_dir()).expect("freier Platz");
        assert!(free > 0);
        assert!(super::free_disk_bytes(std::path::Path::new("gibt/es/nicht")).is_none());
    }
}
