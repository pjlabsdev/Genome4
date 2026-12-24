//! Fortschritt als Ereignis `DATEN.FORTSCHRITT`, höchstens alle zwei Sekunden. Die Oberfläche
//! liest daraus done, total, unit und eta_s.

use std::time::{Duration, Instant};

use serde_json::json;

pub struct Progress {
    part: &'static str,
    stage: String,
    total: u64,
    started: Instant,
    /// Stand beim Start: beim Fortsetzen zählt für die Restzeit nur, was dieser Lauf schafft.
    first: Option<u64>,
    last: Instant,
}

impl Progress {
    pub fn new(part: &'static str, stage: impl Into<String>, total: u64) -> Self {
        let now = Instant::now();
        Self {
            part,
            stage: stage.into(),
            total,
            started: now,
            first: None,
            last: now,
        }
    }

    pub fn tick(&mut self, done: u64) {
        let first = *self.first.get_or_insert(done);
        if self.last.elapsed() < Duration::from_secs(2) {
            return;
        }
        self.last = Instant::now();
        let eta = eta_seconds(done - first.min(done), self.total.saturating_sub(done), {
            self.started.elapsed().as_secs_f64()
        });
        gc_log::info(
            "DATEN.FORTSCHRITT",
            &self.stage,
            json!({
                "teil": self.part, "stufe": self.stage,
                "done": done, "total": self.total, "unit": "bytes", "eta_s": eta,
            }),
        );
    }
}

fn eta_seconds(done: u64, left: u64, elapsed: f64) -> Option<u64> {
    (done > 0).then(|| (left as f64 * elapsed / done as f64).round() as u64)
}

#[cfg(test)]
mod tests {
    use super::eta_seconds;

    #[test]
    fn eta_counts_only_this_run() {
        assert_eq!(eta_seconds(0, 100, 5.0), None);
        assert_eq!(eta_seconds(50, 100, 5.0), Some(10));
    }
}
