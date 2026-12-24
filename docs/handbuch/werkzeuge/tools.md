# `genome tools`

Stand: gebaut.

## Zweck
Zeigt, welche Werkzeuge [`genome run`](run.md) benutzen kann: Fassung, ob das Programm da ist und
welche Daten ihm fehlen.

## Aufruf
```bash
genome tools [--data-dir ORDNER] [--json]
```

## Ausgaben
Eine Zeile je Werkzeug: Kennung, Programm, Fassung, `ready` oder was fehlt, mit dem Befehl, der die
Daten holt. Mit `--json` das Schema `genome.tools-status.v1`:

| Feld | Bedeutung |
|---|---|
| `data_dir` | benutzter Datenordner |
| `tools[].id`, `name` | Kennung des Schritts, Name in `en` und `de` |
| `tools[].tool`, `program` | Name des Programms, gefundener Pfad oder `null` |
| `tools[].version` | Fassung, die das Programm selbst meldet |
| `tools[].pinned` | Fassung, Commit und Repo aus [`tools.json`](../../../tools.json); `null` für `genome` und noch nicht festgelegte Werkzeuge |
| `tools[].available` | Programm und Daten sind da |
| `tools[].inputs` | `fastq`, `bam`, `cram` oder `vcf` |
| `tools[].needs` | Schritte, die davor laufen müssen |
| `tools[].missing` | fehlende Daten: `part`, `name`, `path`, `command` |

## Grenzen
Geprüft wird, ob die Dateien da sind, nicht ihr Inhalt.
