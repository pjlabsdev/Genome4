//! Dateien über HTTPS laden, fortsetzbar.
//!
//! Geschrieben wird in eine `.part`-Datei. Reißt die Verbindung ab, geht es mit einer
//! Bereichsanfrage (`Range`) an der erreichten Stelle weiter, auch in einem späteren Lauf. Eine
//! einzelne Anfrage darf höchstens `BODY_TIMEOUT` dauern: So fällt auch eine Verbindung auf, die
//! steht, ohne abzureißen, und bei einer langsamen Leitung geht nichts verloren, weil das Geladene
//! bleibt. Ob der Inhalt stimmt, entscheidet nicht die Verbindung, sondern die SHA-256 danach.

use std::fs::{File, OpenOptions};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::Arc;
use std::time::Duration;

use serde_json::json;
use ureq::tls::{RootCerts, TlsConfig, TlsProvider};

use crate::error::{self, DataError, Result};

const BODY_TIMEOUT: Duration = Duration::from_secs(180);
/// So viele Versuche ohne ein einziges neues Byte, dann gilt die Quelle als nicht erreichbar.
const TRIES: u32 = 6;

pub struct Client {
    agent: ureq::Agent,
    /// erste Wartezeit nach einem Fehler, verdoppelt sich je Versuch
    pause: Duration,
}

impl Client {
    /// Proxy aus den üblichen Umgebungsvariablen, Zertifikate aus dem Speicher des Systems.
    pub fn new() -> Result<Self> {
        if !gc_sys::has_crypto_extensions() {
            return Err(DataError::new(
                "DATEN.PROZESSOR",
                "Dieser Prozessor kann die Verschlüsselung für den Download nicht rechnen",
                json!({ "architektur": std::env::consts::ARCH }),
                "Es fehlen Befehle, die Prozessoren seit etwa 2015 haben (AES, AVX2, ADX)",
                "Referenz auf einem anderen Rechner laden und mit --from übergeben",
            ));
        }
        let tls = TlsConfig::builder()
            .provider(TlsProvider::Rustls)
            .root_certs(RootCerts::PlatformVerifier)
            .unversioned_rustls_crypto_provider(Arc::new(rustls_graviola::default_provider()))
            .build();
        Ok(Self {
            agent: config().tls_config(tls).build().into(),
            pause: Duration::from_secs(1),
        })
    }

    /// Ohne TLS und ohne Proxy, für einen Server auf dem eigenen Rechner.
    #[cfg(test)]
    fn plain() -> Self {
        Self {
            agent: config().proxy(None).build().into(),
            pause: Duration::from_millis(1),
        }
    }

    /// Lädt `url` nach `part`, setzt vorhandene Bytes fort und liefert die Größe.
    pub fn fetch(
        &self,
        url: &str,
        part: &Path,
        bytes: Option<u64>,
        mut progress: impl FnMut(u64, Option<u64>),
    ) -> Result<u64> {
        let mut file = OpenOptions::new()
            .create(true)
            // nicht `append`: damit ließe sich die Datei unter Windows nicht kürzen
            .write(true)
            .truncate(false)
            .open(part)
            .map_err(|e| error::io(part, &e))?;
        let mut have = file
            .seek(SeekFrom::End(0))
            .map_err(|e| error::io(part, &e))?;
        if bytes.is_some_and(|b| have > b) {
            restart(&mut file, part, &mut have)?;
        }
        if have > 0 {
            gc_log::info(
                "DATEN.FORTGESETZT",
                "Download wird fortgesetzt",
                json!({ "url": url, "vorhanden_bytes": have, "gesamt_bytes": bytes }),
            );
        }
        let mut failed = 0u32;
        let mut buf = vec![0u8; 1 << 18];
        loop {
            if bytes == Some(have) {
                break;
            }
            let before = have;
            let outcome = self.once(
                url,
                &mut file,
                part,
                &mut have,
                bytes,
                &mut buf,
                &mut progress,
            )?;
            let reason = match outcome {
                Step::Done => break,
                Step::Retry(reason) => reason,
            };
            // Ein neu begonnener Download (have < before) ist kein Fortschritt.
            failed = if have > before { 1 } else { failed + 1 };
            if failed >= TRIES {
                return Err(network(url, &reason));
            }
            let wait = self.pause * (1 << (failed - 1).min(5));
            gc_log::warn(
                "DATEN.NEUER_VERSUCH",
                "Verbindung unterbrochen, neuer Versuch",
                json!({ "url": url, "ursache": reason, "geladen_bytes": have, "wartezeit_s": wait.as_secs_f64() }),
            );
            std::thread::sleep(wait);
        }
        file.sync_all().map_err(|e| error::io(part, &e))?;
        Ok(have)
    }

    #[allow(clippy::too_many_arguments)]
    fn once(
        &self,
        url: &str,
        file: &mut File,
        part: &Path,
        have: &mut u64,
        bytes: Option<u64>,
        buf: &mut [u8],
        progress: &mut impl FnMut(u64, Option<u64>),
    ) -> Result<Step> {
        let mut request = self.agent.get(url);
        if *have > 0 {
            request = request.header("Range", format!("bytes={have}-"));
        }
        let mut response = match request.call() {
            Ok(r) => r,
            Err(e) => return Ok(Step::Retry(e.to_string())),
        };
        let status = response.status().as_u16();
        let header = |name: &str| {
            response
                .headers()
                .get(name)
                .and_then(|v| v.to_str().ok())
                .map(str::to_string)
        };
        let total = match status {
            206 => {
                let range = header("content-range").unwrap_or_default();
                match parse_content_range(&range) {
                    Some((from, total)) if from == *have => total,
                    _ => {
                        restart(file, part, have)?;
                        return Ok(Step::Retry(format!("unerwarteter Bereich {range:?}")));
                    }
                }
            }
            200 => {
                // Der Server kennt keine Bereiche und schickt alles von vorn.
                if *have > 0 {
                    restart(file, part, have)?;
                }
                header("content-length").and_then(|v| v.parse().ok())
            }
            416 => {
                restart(file, part, have)?;
                return Ok(Step::Retry("Bereich nicht vorhanden (HTTP 416)".into()));
            }
            408 | 425 | 429 | 500..=599 => return Ok(Step::Retry(format!("HTTP {status}"))),
            _ => return Err(network(url, &format!("HTTP {status}"))),
        };
        if let (Some(want), Some(total)) = (bytes, total)
            && want != total
        {
            return Err(network(
                url,
                &format!("Quelle hat {total} statt {want} Bytes"),
            ));
        }
        let mut body = response.body_mut().with_config().limit(u64::MAX).reader();
        loop {
            match body.read(buf) {
                Ok(0) => break,
                Ok(n) => {
                    file.write_all(&buf[..n]).map_err(|e| error::io(part, &e))?;
                    *have += n as u64;
                    progress(*have, total);
                }
                Err(e) => return Ok(Step::Retry(e.to_string())),
            }
        }
        match total {
            Some(t) if *have < t => Ok(Step::Retry(format!("nach {have} von {t} Bytes beendet"))),
            _ => Ok(Step::Done),
        }
    }
}

enum Step {
    Done,
    Retry(String),
}

fn config() -> ureq::config::ConfigBuilder<ureq::typestate::AgentScope> {
    ureq::Agent::config_builder()
        .http_status_as_error(false)
        .timeout_connect(Some(Duration::from_secs(20)))
        .timeout_recv_response(Some(Duration::from_secs(60)))
        .timeout_recv_body(Some(BODY_TIMEOUT))
        .user_agent(concat!("genome-data/", env!("CARGO_PKG_VERSION")))
}

fn restart(file: &mut File, part: &Path, have: &mut u64) -> Result<()> {
    file.set_len(0)
        .and_then(|()| file.rewind())
        .map_err(|e| error::io(part, &e))?;
    *have = 0;
    Ok(())
}

fn network(url: &str, reason: &str) -> DataError {
    DataError::new(
        "DATEN.NETZ",
        format!("{url} nicht ladbar: {reason}"),
        json!({ "url": url }),
        "Keine Verbindung, ein Proxy oder eine Firewall sperrt die Adresse, oder die Quelle ist gerade nicht erreichbar",
        "Verbindung prüfen und denselben Befehl noch einmal starten. Geladenes bleibt erhalten",
    )
}

/// `bytes 100-199/1234` → (100, Some(1234))
fn parse_content_range(v: &str) -> Option<(u64, Option<u64>)> {
    let rest = v.trim().strip_prefix("bytes ")?;
    let (range, total) = rest.split_once('/')?;
    let (from, _) = range.split_once('-')?;
    Some((from.trim().parse().ok()?, total.trim().parse().ok()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufRead, BufReader};
    use std::net::TcpListener;
    use std::sync::Mutex;

    /// Server auf dem eigenen Rechner: bricht jede Antwort nach `cut` Bytes ab und merkt sich die
    /// Startstellen. Ohne `ranges` schickt er immer alles.
    fn server(data: Vec<u8>, cut: usize, ranges: bool) -> (String, Arc<Mutex<Vec<usize>>>) {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let url = format!("http://{}/datei", listener.local_addr().unwrap());
        let seen = Arc::new(Mutex::new(Vec::new()));
        let log = seen.clone();
        std::thread::spawn(move || {
            for stream in listener.incoming() {
                let mut stream = stream.unwrap();
                let mut from = 0usize;
                for line in BufReader::new(stream.try_clone().unwrap()).lines() {
                    let line = line.unwrap_or_default().to_ascii_lowercase();
                    if let Some(r) = line.strip_prefix("range: bytes=") {
                        from = r.trim_end_matches('-').parse().unwrap();
                    }
                    if line.is_empty() {
                        break;
                    }
                }
                log.lock().unwrap().push(from);
                let head = if from > 0 && ranges {
                    format!(
                        "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {from}-{}/{}\r\nContent-Length: {}\r\n",
                        data.len() - 1,
                        data.len(),
                        data.len() - from
                    )
                } else {
                    from = 0;
                    format!("HTTP/1.1 200 OK\r\nContent-Length: {}\r\n", data.len())
                };
                let end = (from + cut).min(data.len());
                let _ = stream.write_all(format!("{head}Connection: close\r\n\r\n").as_bytes());
                let _ = stream.write_all(&data[from..end]);
            }
        });
        (url, seen)
    }

    fn data(n: usize) -> Vec<u8> {
        (0..n).map(|i| (i * 31 % 251) as u8).collect()
    }

    fn temp(name: &str) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("gc-data-http-{}-{name}", std::process::id()));
        let _ = std::fs::remove_file(&p);
        p
    }

    #[test]
    fn cut_connections_are_resumed_where_they_stopped() {
        let want = data(100_000);
        let (url, seen) = server(want.clone(), 30_000, true);
        let part = temp("fortsetzen");
        let n = Client::plain()
            .fetch(&url, &part, Some(100_000), |_, _| {})
            .unwrap();
        assert_eq!(n, 100_000);
        assert_eq!(std::fs::read(&part).unwrap(), want);
        assert_eq!(*seen.lock().unwrap(), [0, 30_000, 60_000, 90_000]);
        std::fs::remove_file(part).unwrap();
    }

    #[test]
    fn a_later_run_continues_the_part_file() {
        let want = data(50_000);
        let (url, seen) = server(want.clone(), usize::MAX >> 1, true);
        let part = temp("spaeter");
        std::fs::write(&part, &want[..20_000]).unwrap();
        Client::plain()
            .fetch(&url, &part, Some(50_000), |_, _| {})
            .unwrap();
        assert_eq!(std::fs::read(&part).unwrap(), want);
        assert_eq!(*seen.lock().unwrap(), [20_000]);
        std::fs::remove_file(part).unwrap();
    }

    #[test]
    fn a_server_without_ranges_starts_over() {
        let want = data(5_000);
        let (url, _) = server(want.clone(), usize::MAX >> 1, false);
        let part = temp("ohne-bereich");
        std::fs::write(&part, b"alter Rest").unwrap();
        Client::plain()
            .fetch(&url, &part, Some(5_000), |_, _| {})
            .unwrap();
        assert_eq!(std::fs::read(&part).unwrap(), want);
        std::fs::remove_file(part).unwrap();
    }

    #[test]
    fn a_source_of_another_size_is_refused() {
        let (url, _) = server(data(5_000), usize::MAX >> 1, true);
        let part = temp("groesse");
        let e = Client::plain()
            .fetch(&url, &part, Some(6_000), |_, _| {})
            .unwrap_err();
        assert_eq!(e.code, "DATEN.NETZ");
        std::fs::remove_file(part).unwrap();
    }

    #[test]
    fn a_dead_source_ends_after_a_few_tries() {
        let (url, seen) = server(data(1_000), 0, true);
        let part = temp("tot");
        assert!(
            Client::plain()
                .fetch(&url, &part, Some(1_000), |_, _| {})
                .is_err()
        );
        assert_eq!(seen.lock().unwrap().len(), TRIES as usize);
        std::fs::remove_file(part).unwrap();
    }

    #[test]
    fn content_range_is_read() {
        assert_eq!(
            parse_content_range("bytes 100-199/1234"),
            Some((100, Some(1234)))
        );
        assert_eq!(parse_content_range("bytes 5-9/*"), Some((5, None)));
        assert_eq!(parse_content_range("items 1-2/3"), None);
    }
}
