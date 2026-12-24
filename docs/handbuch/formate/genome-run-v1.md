# Stand eines Laufs: `genome.run.v1`

Stand: gebaut (Crate `gc-run`, `model.rs`).

`run.json` im Ordner eines Laufs von [`genome run`](../werkzeuge/run.md). Die Datei wird bei jeder
Änderung und während eines Schritts etwa alle zwei Sekunden neu geschrieben: erst unter
vorläufigem Namen, dann umbenannt. Wer sie liest, sieht also immer einen vollständigen Stand.

| Feld | Bedeutung |
|---|---|
| `schema` | `genome.run.v1` |
| `version` | Fassung von Genome |
| `run` | Kennung des Laufs, gleich wie im [Protokoll](genome-log-v1.md) |
| `sample` | Name der Probe |
| `input.kind`, `input.files[]` | `fastq`, `bam` oder `cram`; je Datei `role`, `path`, `bytes` |
| `assembly` | `GRCh38` oder `GRCh37`; fehlt, wenn der Kopf es nicht hergibt |
| `data_dir`, `threads` | Datenordner und Kerne |
| `started`, `finished` | Zeiten nach RFC 3339, UTC |
| `state` | `running`, `done`, `failed` oder `cancelled` |
| `error` | Fehler des ganzen Laufs, sonst fehlt das Feld |
| `overall.html`, `overall.report` | Gesamtbericht, relativ zum Ordner |
| `steps[]` | die Schritte in fester Reihenfolge |

Je Schritt:

| Feld | Bedeutung |
|---|---|
| `id`, `name`, `tool`, `version` | Kennung, Name in `en` und `de`, Programm und seine Fassung |
| `state` | `waiting`, `running`, `done`, `failed`, `skipped` oder `cancelled` |
| `needs[]` | Schritte, die davor fertig sein müssen |
| `started`, `finished`, `seconds` | Zeiten und Dauer |
| `reason` | warum ausgelassen, unvollständig oder abgebrochen (`en`, `de`) |
| `error` | `code`, `message`, `cause`, `action`, die Texte in `en` und `de` |
| `progress` | `stage`, `done`, `total`, `unit`, `eta_s`; Zahlen nur, wenn das Werkzeug sie meldet |
| `files` | `bam`, `vcf`, `result`, `bamqc`, `report`, `html`, `log`, relativ zum Ordner |
| `fingerprint` | Kennung zum [Fortsetzen](../werkzeuge/run.md) |

Unbekannte Felder sind zu übergehen; neue kommen hinzu, ohne dass sich die Nummer ändert.

Daneben liegen `run.lock` (gesperrt, solange der Lauf rechnet) und, wenn abgebrochen werden soll,
`run.cancel`.
