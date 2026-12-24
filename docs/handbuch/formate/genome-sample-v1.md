# Probe der App `genome.sample.v1`

Stand: gebaut (`genome-engine`).

Eine Probe ist ein Ordner. Darin liegt `sample.json`; `genome run` schreibt seine Ergebnisse in
denselben Ordner. Eine Datenbank daneben gibt es nicht: wer den Ordner kopiert, hat alles. Ein Ordner
mit `run.json`, aber ohne `sample.json` (Lauf von der Befehlszeile) wird ebenso erkannt.

| Feld | Inhalt |
|---|---|
| `schema` | `genome.sample.v1` |
| `name` | Name der Probe, zugleich Name des Ordners: Buchstaben ohne Umlaute, Ziffern, `.`, `-`, `_`, höchstens 64 Zeichen, keine unter Windows gesperrten Namen |
| `created` | Zeitpunkt des Anlegens in Sekunden seit 1970 (UTC) |
| `input` | Eingabe mit `kind`: `fastq` (dazu `r1`, `r2`), `bam` oder `cram` (dazu `path`); die Dateien bleiben, wo sie sind |
| `reference` | Referenzgenom, falls eines gewählt ist |
| `tools` | gewählte Werkzeuge; leer heißt alle verfügbaren |

Die Einstellungen der App stehen in `settings.json` im Datenordner der App („Genome 4“, unter Linux
`genome-4`). Der Ordner von Genome 3.x bleibt unberührt. Eine unlesbare Einstellungsdatei wird in
`settings.broken.json` umbenannt und nie überschrieben.
