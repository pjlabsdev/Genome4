//! Fensterknöpfe von macOS in einer eigenen Titelleiste, übernommen aus Mindfrei
//! (`chrome/lights.rs`, MIT OR Apache-2.0).

use objc2::MainThreadMarker;
use objc2_app_kit::{NSApplication, NSWindow, NSWindowButton, NSWindowStyleMask};
use objc2_foundation::NSPoint;

/// Mitte des ersten Knopfs vom linken Rand.
const FIRST_X: f64 = 19.0;

pub fn center(height: f64) {
    let Some(mtm) = MainThreadMarker::new() else {
        return;
    };
    for window in NSApplication::sharedApplication(mtm).windows() {
        let mask = window.styleMask();
        // Nur das eigene Fenster, nicht die Dateidialoge; im Vollbild gibt es keine Leiste.
        if mask.contains(NSWindowStyleMask::FullSizeContentView)
            && !mask.contains(NSWindowStyleMask::FullScreen)
            && window.titlebarAppearsTransparent()
        {
            place(&window, height / 2.0);
        }
    }
}

fn place(window: &NSWindow, middle: f64) {
    let kinds = [
        NSWindowButton::CloseButton,
        NSWindowButton::MiniaturizeButton,
        NSWindowButton::ZoomButton,
    ];
    let mut shift = None;
    for button in kinds
        .into_iter()
        .filter_map(|k| window.standardWindowButton(k))
    {
        // SAFETY: gelesen wird nur, solange der Knopf im Fenster hängt (Hauptfaden, kein Umbau
        // dazwischen).
        let Some(bar) = (unsafe { button.superview() }) else {
            continue;
        };
        let f = button.frame();
        // Alle drei um denselben Weg, damit der Abstand des Systems bleibt.
        let first = FIRST_X - f.origin.x - f.size.width / 2.0;
        let dx = *shift.get_or_insert(first.max(0.0));
        let y = if bar.isFlipped() {
            middle
        } else {
            bar.bounds().size.height - middle
        } - f.size.height / 2.0;
        if dx > 0.5 || (f.origin.y - y).abs() > 0.5 {
            button.setFrameOrigin(NSPoint::new(f.origin.x + dx, y));
        }
    }
}
