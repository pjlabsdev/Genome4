// Unter Windows kein zweites Fenster mit Konsole.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use eframe::egui;
use genome_engine::library::{self, Library};
use genome_engine::text::Lang;

/// Ohne Fenster sähe niemand, warum die App nicht startet: unter Windows und aus dem Finder gibt es
/// keine Konsole.
fn main() -> Result<(), Box<dyn std::error::Error>> {
    start().inspect_err(|e| {
        rfd::MessageDialog::new()
            .set_level(rfd::MessageLevel::Error)
            .set_title("Genome 4")
            .set_description(e.to_string())
            .show();
    })
}

fn start() -> Result<(), Box<dyn std::error::Error>> {
    let home = gc_sys::data_dir()
        .ok_or("no folder for application data")?
        .join("app");
    let home = match gc_sys::former_app_dir() {
        Some(old) => library::move_home(&old, home),
        None => home,
    };
    let library = Library::open(home);
    let lang = Lang::from_locale(&sys_locale::get_locale().unwrap_or_default());
    // Ordner als Argument: diese Probe gleich öffnen.
    let folder = std::env::args_os().nth(1).map(std::path::PathBuf::from);
    let icon = eframe::icon_data::from_png_bytes(include_bytes!("../symbol/genome-256.png"))?;
    let options = eframe::NativeOptions {
        viewport: genome_ui::viewport(
            egui::ViewportBuilder::default()
                .with_title("Genome 4")
                .with_app_id("dev.pjlabs.genome4")
                .with_icon(icon)
                .with_inner_size([1360.0, 860.0])
                .with_min_inner_size([760.0, 500.0]),
        ),
        ..Default::default()
    };
    eframe::run_native(
        "genome-4",
        options,
        Box::new(move |cc| {
            let mut app = genome_ui::App::new(
                &cc.egui_ctx,
                library,
                lang,
                Box::new(genome_ui::work::System),
            );
            if let Some(f) = folder {
                app.open_folder(f);
            }
            Ok(Box::new(app))
        }),
    )?;
    Ok(())
}
