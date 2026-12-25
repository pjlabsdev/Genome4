# `genome data`

Stand: gebaut. Alle Teile sind in echten Läufen geladen oder gebaut, `anno` aus einem Ordner mit den Stücken,
weil das Datenpaket noch nicht im Netz liegt (siehe Validierung).

## Zweck
Lädt, prüft und baut alles, was Genome 4.0 neben dem Programm braucht: Referenz, Index,
HLA- und KIR-Datenbank, Annotationspaket und die Daten von loci-wgs. Zeigt, was da ist und was fehlt.

## Aufruf

```bash
genome data status [--json] [--data-dir ORDNER]
genome data get <ref|index|hla|kir|anno|loci|all>... [--from PFAD] [--log DATEI]
genome data verify [--log DATEI]
```

| Befehl | Was er tut |
|---|---|
| `status` | zeigt je Teil den Zustand; lädt nichts und rechnet keine Prüfsummen |
| `get` | lädt und baut die genannten Teile, soweit sie nicht schon fertig sind; ein abgebrochener Lauf wird fortgesetzt |
| `verify` | rechnet alle Prüfsummen nach; ein beschädigter Teil gilt danach als unvollständig, `get` stellt ihn wieder her |

| Option | Standard | Bedeutung |
|---|---|---|
| `--data-dir ORDNER` | siehe unten | Datenordner |
| `--json` | aus | Zustand als JSON statt als Tabelle, bei allen drei Befehlen |
| `--from PFAD` | | Vorhandenes prüfen und übernehmen, statt zu laden: eine FASTA (auch gzip) für `ref`, ein Ordner mit den Stücken des Datenpakets für `anno` |
| `--log DATEI` | `genome-data.log.jsonl` im Datenordner | Lauf-Protokoll |

Rückgabewert: 0 fertig, 3 ein Teil von mehreren gescheitert, 1 gescheitert, 2 falscher Aufruf.

Beispiel für die Einrichtung auf einem neuen Rechner:

```bash
genome data get all
```

## Datenordner
`--data-dir`, sonst die Umgebungsvariable `GENOME_DATA`, sonst der Datenordner des Systems:

| System | Ordner |
|---|---|
| macOS | `~/Library/Application Support/Genome4` |
| Linux | `$XDG_DATA_HOME/genome4`, sonst `~/.local/share/genome4` |
| Windows | `%LOCALAPPDATA%\Genome4` |

| Teil | Inhalt | Platz | braucht der Schritt |
|---|---|---|---|
| `ref` | `ref/GRCh38.fa`, `ref/GRCh38.fa.fai` | 3,2 GB | call, anno, loci |
| `index` | `ref/GRCh38.gcfm` ([Format](../formate/gcfm.md)) | 7,8 GB | fq2bam |
| `hla` | `hla/`: Datenbank von hla-wgs, Wiederholungsmaske, WMDA-Tabellen | 30 MB | hla |
| `kir` | `kir/`: Datenbank von kir-wgs | 5,2 MB | kir |
| `anno` | `anno/`: Datenpaket von anno-wgs | 5,7 GB (nennt anno-wgs) | anno |
| `loci` | `loci/`: Daten von loci-wgs | 25 MB (nennt loci-wgs) | loci |

Im Teil `loci` sind ab 25.12.2026 `pgx/F2.json` und `pgx/F5.json` Pflicht (Prothrombin und Faktor V
Leiden). Ein älterer Ordner gilt als unvollständig; `genome data get loci` lädt nur die fehlenden Dateien.

Eine KIR-Datenbank, die mit einem kir-wgs vor dem 25.12.2026 gebaut wurde, gilt als veraltet: Seitdem
ergänzt kir-wgs 31 unvollständige Einträge. `genome data get kir` baut sie neu; die alte läuft weiter, nur ohne
diese Verbesserung.

Teile und einzelne Dateien dürfen Verweise (Symlinks) auf einen anderen Ort sein; sie gelten als
vorhanden, solange das Ziel da ist.

Beim Laden der Referenz sind zwischendurch bis zu 3,3 GB mehr belegt. Vor dem Laden wird der freie
Platz geprüft.

## Eingaben
Feste Stände, im Programm eingetragen (`crates/gc-data/src/pins.rs`), jeweils mit SHA-256:

| Teil | Stand | Quelle | Lizenz |
|---|---|---|---|
| `ref` | GCA_000001405.15, GRCh38 no_alt plus hs38d1 (2580 Contigs) | NCBI, ersatzweise 1000 Genomes Project | frei |
| `hla` | IPD-IMGT/HLA 3.66.0 | GitHub ANHIG/IMGTHLA, fester Commit | CC BY-ND |
| `hla` | Häufigkeiten | hla-wgs, Stand wie in `tools.json` | MIT |
| `kir` | IPD-KIR 2.16.0 | GitHub ANHIG/IPDKIR, fester Commit | CC BY-ND |

IPD-IMGT/HLA und IPD-KIR werden wegen ihrer Lizenz nie mitgeliefert, sondern beim Nutzer geladen und
gebaut. Eine neue Fassung kommt nur mit einer neuen Version von Genome.

`hla`, `kir`, `anno` und `loci` brauchen die Programme hla-wgs, kir-wgs, anno-wgs und loci-wgs. Gesucht
wird in `GENOME_TOOLS`, dann im Ordner `tools` neben `genome`, dann neben `genome`, nie im `PATH`.

## Ausgaben
- `genome-data.json` im Datenordner: je fertigem Teil Stand, Quelle, Dateien mit Größe und SHA-256.
- `genome-data.log.jsonl`: [Lauf-Protokoll](../protokollierung.md). Fortschritt steht in
  `DATEN.FORTSCHRITT` und beim Index in `STUFE.LEBT`, beide mit `done`, `total`, `unit` und `eta_s`.
  Die App liest dieses Protokoll. Namen und Felder daraus nur zusammen mit ihr ändern.
- `genome-data.lock`: Sperre des laufenden `get` oder `verify`. Ein zweiter Aufruf endet mit `DATEN.GESPERRT` (Wert 1,
  Meldung nur auf der Fehlerausgabe) und lässt das Protokoll des ersten stehen.
- `<programm>.ausgabe.txt`: Ausgabe des zuletzt gestarteten Programms; `anno-wgs.log.jsonl`: das eigene Protokoll von anno-wgs.
- Mit `--json` der Zustand, Schema `genome.data.v1`: `data_dir`, `free_bytes`, `ready` (alles
  bereit) und `parts`. Je Teil:

| Feld | Bedeutung |
|---|---|
| `id` | `ref`, `index`, `hla`, `kir`, `anno`, `loci` |
| `state` | `missing` (nichts da), `partial` (angefangen, unvollständig oder ungeprüft), `ready`, `outdated` (fertig, aber ein anderer Stand als vorgesehen) |
| `bytes_needed` | Platz des fertigen Teils; bei `anno` und `loci` nennt es das zuständige Programm (fehlt es: `null`); bei `loci` zählt für Fehlendes die Größe des Downloads |
| `bytes_present` | belegter Platz, auch von Angefangenem |
| `version`, `version_present` | vorgesehener und vorhandener Stand |
| `source`, `license` | Herkunft und Lizenz |
| `command` | der Befehl, der den Teil herstellt |
| `needed_by` | Schritte, die ihn brauchen |
| `note` | Hinweis, zum Beispiel ein fehlendes Programm |

## Verfahren
1. **Sperre.** Nur ein Lauf darf einen Datenordner ändern. Die Sperre endet mit dem Programm.
2. **Laden.** HTTPS in Rust (ureq, rustls, graviola). Geschrieben wird in eine `.part`-Datei. Reißt die
   Verbindung ab, geht es mit einer Bereichsanfrage an derselben Stelle weiter, auch im nächsten
   Lauf. Nach sechs Versuchen ohne ein neues Byte gilt die Quelle als ausgefallen.
3. **Prüfen.** Erst wenn die SHA-256 stimmt, bekommt eine Datei ihren endgültigen Namen. Ob die
   Quelle echt ist, entscheidet also die Prüfsumme, nicht die Verbindung.
4. **Referenz vereinheitlichen.** Aus der FASTA werden genau die 2580 Contigs der Liste in fester
   Reihenfolge geschrieben: im Kopf nur der Name, Basen in Großbuchstaben, 60 je Zeile. Dadurch ist
   die Datei byte-gleich, egal aus welcher Quelle sie kommt, und eine SHA-256 prüft alle Quellen.
   Kleinschreibung (Wiederholungen nach RepeatMasker) geht dabei verloren; kein Werkzeug von
   Genome 4.0 liest sie.
5. **Index bauen** wie [`genome index build`](index.md) mit der Variante `standard`. Der Bau ist auf jedem System
   byte-gleich, deshalb wird das Ergebnis mit einer festen SHA-256 verglichen.
6. **HLA und KIR bauen** mit `hla-wgs build-db` und `kir-wgs build-db` in einem leeren Ordner, der erst am Ende
   den alten ersetzt. Als Wiederholungsmaske dient die mit hla-wgs ausgelieferte, mit der hla-wgs validiert ist.

## Validierung

| Prüfung | Ergebnis |
|---|---|
| Referenz: eigener Weg gegen ein unabhängiges Skript aus derselben Quelle (1000 Genomes) | gleiche SHA-256 |
| Referenz aus NCBI (0,87 GB gzip) und aus 1000 Genomes (3,26 GB) | beide geladen, gleiche SHA-256 |
| Lauf nach 1,7 GB hart beendet, neu gestartet | setzt fort, SHA-256 stimmt |
| Index: Bau über `genome data` gegen `genome index build` | gleiche SHA-256 |
| HLA und KIR: Bau über `genome data` gegen den Aufruf der Programme von Hand | byte-gleich |
| Annotationspaket (5,7 GB) aus einem Ordner, bei 1,2 GB hart beendet, neu gestartet | setzt fort, alle Prüfsummen stimmen |
| loci-Daten aus dem Netz, danach ein Byte verändert | `status` und `verify` melden es, `get loci` stellt die Datei her |
| Abgerissene Verbindung, späterer Lauf, Server ohne Bereiche, falsche Größe, tote Quelle | Tests in `gc-data` gegen einen Server auf dem eigenen Rechner |
| Eine veränderte Base bei gleicher Dateigröße | `verify` findet sie (Test) |
| Andere Referenz (fehlendes Contig, andere Länge, andere Basen) | abgelehnt, mit Ort (Test) |

Gemessen am 24.12.2026 in einem Linux-Container (4 Kerne, 15 GB). HLA und KIR zusammen brauchten dort 2,5 Minuten,
der Index 26 Minuten.

## Grenzen
- Das Annotationspaket ist noch nicht veröffentlicht. Bis dahin geht `anno` nur mit `--from ORDNER`.
- Nur GRCh38. GRCh37 ist nicht vorgesehen.
- Der Index-Bau braucht bis zu 5,3 GB Arbeitsspeicher (gemessen, 4 Kerne); unter 8 GB warnt das Programm.
- Der Download braucht einen Prozessor mit AES, AVX2 und ADX (x86-64, etwa seit 2015) oder AES und SHA-2 (arm64).
  Ohne sie geht `ref` nur mit `--from`.
- Wird `genome data` hart beendet, während ein Programm die HLA- oder KIR-Datenbank baut, kann dieses
  Programm noch bis zu seinem Ende weiterlaufen.

## Fehler und was zu tun ist
Alle Kennungen mit `DATEN.` stehen unter [Ereignisse und Fehlercodes](../ereignisse-und-fehlercodes.md). Fast immer gilt:
Ursache beheben und denselben Befehl noch einmal starten, Geladenes bleibt erhalten.

## Bericht
Keiner. Die Stände stehen in `genome-data.json`.

## Literatur
Robinson & Marsh 2023 (IPD-IMGT/HLA), Robinson et al. 2005 (IPD-KIR), Schneider et al. 2017 (GRCh38), Byrska-Bishop et al. 2022
(1000 Genomes, Quelle der Ersatzdatei). Siehe [Literatur](../literatur.md).
