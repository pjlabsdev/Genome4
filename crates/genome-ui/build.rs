//! Unter Windows das Programmsymbol in `genome-app.exe` einsetzen. macOS bekommt es über
//! `Genome.app` (genome-paket), Linux hat keines im Programm.

fn main() {
    println!("cargo:rerun-if-changed=symbol/genome-256.png");
    #[cfg(windows)]
    windows();
}

/// Eine .ico darf ein PNG enthalten: 6 Bytes Kopf, 16 Bytes Verzeichnis, dann das Bild.
/// Breite und Höhe 0 stehen für 256.
#[cfg(windows)]
fn windows() {
    let png = std::fs::read("symbol/genome-256.png").expect("Symbol");
    let mut ico = vec![0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 32, 0];
    ico.extend_from_slice(&(png.len() as u32).to_le_bytes());
    ico.extend_from_slice(&22u32.to_le_bytes());
    ico.extend_from_slice(&png);
    let path =
        std::path::Path::new(&std::env::var_os("OUT_DIR").expect("OUT_DIR")).join("genome.ico");
    std::fs::write(&path, ico).expect("genome.ico");
    winresource::WindowsResource::new()
        .set_icon(path.to_str().expect("Pfad"))
        .compile()
        .expect("Programmsymbol");
}
