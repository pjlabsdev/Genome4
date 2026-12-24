# `genome run`

Stand: gebaut. Ablauf, Fortsetzen, Abbruch und Fehler sind durch Tests geprüft
(`crates/genome/tests/ablauf.rs`).

## Zweck
Ein Aufruf von den Rohdaten bis zum Gesamtbericht. `genome run` startet die eigenen Werkzeuge der
Reihe nach, hält fest, was läuft, was fertig ist und was fehlt, und setzt am Ende den
[Gesamtbericht](../berichte.md). Es rechnet selbst nichts.

## Aufruf
```bash
genome run --sample NAME --out ORDNER --fastq1 A_1.fq.gz --fastq2 A_2.fq.gz
genome run --sample NAME --out ORDNER --bam probe.bam
genome run --sample NAME --out ORDNER --cram probe.cram --ref GRCh38.fa
```

| Option | Vorgabe | Bedeutung |
|---|---|---|
| `--sample` | | Name der Probe, zugleich Name der Ergebnisdateien; Buchstaben, Ziffern, `.`, `_`, `-` |
| `--out` | | Ordner für alle Ergebnisse |
| `--fastq1`, `--fastq2`, `--bam`, `--cram` | | genau eine Eingabe |
| `--ref` | Referenz im Datenordner | FASTA mit `.fai` |
| `--data-dir` | `GENOME_DATA`, sonst der Ordner des Systems | Referenz und Datenbanken |
| `--threads` | 0 (alle) | Kerne |
| `--tools` | alle | nur diese Schritte, z. B. `hla,kir`; was sie brauchen, läuft mit |
| `--temp` | im Ergebnisordner | Zwischendateien beim Ausrichten |

## Eingaben
- FASTQ, auch gzip. Ausgerichtet wird auf GRCh38.
- BAM, nach Ort sortiert, GRCh38 oder GRCh37. Fehlt der Index, baut ihn der Schritt `index`; die
  BAM selbst bleibt unverändert.
- CRAM mit Index.

Ordner des Systems für die Daten: macOS `~/Library/Application Support/Genome4`, Windows
`%LOCALAPPDATA%\Genome4`, Linux `$XDG_DATA_HOME/genome4` oder `~/.local/share/genome4`. Darin
`ref/`, `hla/`, `kir/`, `anno/` und `loci/`.

## Schritte

| Schritt | Werkzeug | braucht |
|---|---|---|
| `fq2bam` | [`genome fq2bam`](fq2bam.md) | FASTQ, Index |
| `index` | [`genome bam-index`](bam-index.md) | BAM ohne Index |
| `apoe`, `lpa`, `brca12` | `apoe-wgs`, `lpa-wgs`, `brca12-wgs` | BAM oder CRAM |
| `hla`, `kir` | `hla-wgs`, `kir-wgs` | BAM oder CRAM und die Datenbank |
| `loci` | `loci-wgs` | BAM oder CRAM, Datenbank, GRCh38 |
| `qc` | `qc-wgs` | BAM oder CRAM |
| `call` | `call-wgs` | BAM, Referenz, GRCh38 |
| `anno` | `anno-wgs` | Varianten aus `call`, Datenpaket |
| `cnv` | `call-wgs` | BAM, Referenz, GRCh38 |
| `sv` | `call-wgs` | BAM, Referenz, GRCh38 |
| `report` | Crate `gc-report` | alles davor |

Die Werkzeuge sind eigene Programme mit fester Fassung und festem Commit
([`tools.json`](../../../tools.json)). Gesucht werden sie der Reihe nach im Ordner `GENOME_TOOLS`, in
`tools/` neben `genome` und neben `genome` selbst, nie im `PATH`: Ein fremdes Programm gleichen
Namens soll nicht unbemerkt mitlaufen. Was da ist und was fehlt, zeigt [`genome tools`](tools.md).

Ein Schritt ohne Programm oder Daten wird ausgelassen, ein gescheiterter hält die anderen nicht
auf. Beides steht mit Grund im Gesamtbericht.

## Ausgaben
```
ORDNER/run.json                   Stand des Laufs
ORDNER/run.log.jsonl              Protokoll
ORDNER/NAME.genome.html           Gesamtbericht
ORDNER/NAME.genome.report.json    Gesamtbericht für Programme
ORDNER/<schritt>/NAME.*           Ergebnisse je Werkzeug, dazu seine Ausgaben als Text
ORDNER/history/<Zeit>/            frühere Berichte neu gerechneter Schritte
```

- `run.json`: Schema [`genome.run.v1`](../formate/genome-run-v1.md), wird während des Laufs laufend
  neu geschrieben.
- `run.log.jsonl`: Schema [`genome.log.v1`](../formate/genome-log-v1.md).
- Auf der Standardausgabe steht am Ende nur der Pfad des Gesamtberichts.

Rückgabewert: 0 alles fertig; 1 kein Ergebnis; 2 nicht begonnen (falscher Aufruf, Ordner von einem
anderen Lauf belegt); 3 Bericht fertig, aber Schritte fehlen; 4 abgebrochen.

## Fortsetzen
Ein zweiter Aufruf mit demselben Ordner übernimmt fertige Schritte. Verglichen wird eine Kennung aus
Eingabe (Pfad, Größe, Änderungszeit), Werkzeug, Fassung, Befehl und Daten; Kernzahl und `--temp`
zählen nicht dazu, weil sie das Ergebnis nicht ändern. Ob Pfade relativ, absolut oder über einen
Verweis angegeben sind, macht keinen Unterschied. Mit `--tools` bleiben auch die fertigen Schritte
im Bericht, die der neue Aufruf nicht nennt, solange die Eingabe dieselbe ist und kein Schritt, auf
dem sie beruhen, neu gerechnet wurde.

Bevor ein Schritt neu rechnet, zieht sein voriger Bericht nach `history/<Beginn des Laufs>/` um. Der
Ordner ist aufgebaut wie der des Laufs; sein `run.json` nennt nur die ersetzten Schritte. Ein
abgebrochener und der fortgesetzte Lauf teilen sich einen Ordner, damit darin das letzte vollständige
Ergebnis steht. Bei `anno` bleibt auch die VCF, aber nur die jüngste. BAM, andere VCF und HTML werden
nicht aufgehoben. Scheitert der neue Versuch, nennt der Fehler den Ort des vorigen Ergebnisses. Der Ordner darf gelöscht werden; dann fehlt der App der Vergleich mit früher.

Abbrechen: Strg-C, `SIGTERM` oder eine Datei `run.cancel` im Ordner des Laufs. Das laufende Werkzeug
wird beendet, fertige Schritte bleiben. Solange gerechnet wird, geht der Rechner nicht in den
Ruhezustand.

## Validierung
Tests mit Ersatzprogrammen: ein gescheitertes Werkzeug hält den Rest nicht auf; fertige Schritte
laufen nicht zweimal; Abbruch über Datei und Signal beendet das Werkzeug und gilt nicht als Fehler;
ein belegter Ordner wird abgelehnt; ein neues Ergebnis lässt den vorigen Bericht bestehen. Die Ergebnisse der Werkzeuge sind in deren eigenen Repos
validiert; `genome run` ändert sie nicht.

## Grenzen
- Die Schritte laufen nacheinander, jeder mit allen Kernen.
- `call`, `anno`, `cnv`, `sv` und `loci` laufen nur auf GRCh38.
- CRAM braucht einen vorhandenen Index.

## Fehler und was zu tun ist
Kennungen `ABLAUF.*`, `SCHRITT.*` und `LAUF.*` in
[Ereignisse und Fehlercodes](../ereignisse-und-fehlercodes.md). Fehlercodes der Werkzeuge stehen
unverändert in `run.json` und im jeweiligen Handbuch.

## Bericht
Siehe [Berichte](../berichte.md). Neu setzen ohne neu zu rechnen: [`genome report`](report.md).
