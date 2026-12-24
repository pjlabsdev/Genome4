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

/// Freier Platz in Bytes auf dem Datenträger, auf dem `path` liegt (für den angemeldeten Nutzer).
/// `path` muss vorhanden sein. `None`, wenn das Betriebssystem keine Auskunft gibt.
pub fn free_disk_bytes(path: &std::path::Path) -> Option<u64> {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        let c = std::ffi::CString::new(path.as_os_str().as_bytes()).ok()?;
        // SAFETY: `statvfs` füllt nur die übergebene, vollständig angelegte Struktur; der Pfad
        // endet mit Null.
        let mut s: libc::statvfs = unsafe { std::mem::zeroed() };
        if unsafe { libc::statvfs(c.as_ptr(), &mut s) } != 0 {
            return None;
        }
        // Die Feldbreiten unterscheiden sich je System.
        #[allow(clippy::unnecessary_cast)]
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
        let wide: Vec<u16> = path.as_os_str().encode_wide().chain([0]).collect();
        let mut available = 0u64;
        // SAFETY: der Pfad endet mit Null, `available` ist gültig, die übrigen Zeiger dürfen
        // laut Schnittstelle Null sein.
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
        let _ = path;
        None
    }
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

#[cfg(test)]
mod disk_tests {
    #[test]
    fn free_space_is_known_for_an_existing_folder_only() {
        let free = super::free_disk_bytes(&std::env::temp_dir()).expect("freier Platz");
        assert!(free > 0);
        assert!(super::free_disk_bytes(std::path::Path::new("gibt/es/nicht")).is_none());
    }
}
