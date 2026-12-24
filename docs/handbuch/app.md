# Die App

Stand: gebaut (`genome-app`).

`genome-app` ist die Oberfläche von Genome 4 für macOS, Linux und Windows. Sie rechnet nichts
selbst: Analysen startet sie als eigenen Prozess mit `genome run`, Ergebnisse liest sie aus dessen
Dateien. Dadurch läuft eine Analyse weiter, wenn das Fenster geschlossen wird, und die App findet
sie beim nächsten Öffnen wieder.

## Starten

```
cargo build --release -p genome -p genome-ui
target/release/genome-app [PROBENORDNER]
```

Das Programm `genome` wird in dieser Reihenfolge gesucht: Einstellung, Ordner der App, Suchpfad.

## Ansichten

| Ansicht | Inhalt |
|---|---|
| Neue Probe | Dateien auswählen oder ins Fenster ziehen (FASTQ-Paar, BAM, CRAM); die zweite FASTQ-Datei wird gefunden. Name, Analysen, eigene Referenz, freier Speicherplatz. Analysen, denen Daten fehlen, stehen mit dem Grund da |
| Karte | alle Chromosomen mit den Befunden als Ringe, darunter stufenlos bis zur einzelnen Base: Gene mit Exons, Abdeckung, Reads mit Abweichungen in Farbe und Buchstaben, Phase aus dem Feld HP. Woher die Daten stammen: [Daten der Genom-Karte](verfahren/karte.md) |
| Analyse | ein Balken für den ganzen Lauf, darunter jeder Schritt mit Zustand und Dauer; Fehler mit Ursache und Abhilfe. Anhalten behält fertige Schritte |
| Befunde | Kernaussagen aller Werkzeuge mit Sicherheit; je Werkzeug Tabellen, Diagramme, Güte, Verfahren, Validierung, Grenzen und Literatur |
| Protokoll | das Laufprotokoll, live, mit Suche und Filter nach Wichtigkeit |
| Einstellungen | Sprache (Englisch, Deutsch), hell oder dunkel, Ordner, Programm, Prozessorkerne |

## Befehlszeile

Cmd+K (Windows und Linux: Strg+K) öffnet ein Feld für alles: Gen (`BRCA2`), Stelle
(`chr19:44.9M`, `6p21.3`), Befund (`rs429358`, `HLA-B`), Probe oder Handlung. Pfeiltasten wählen,
Eingabe springt hin.

## Karte bedienen

| Eingabe | Wirkung |
|---|---|
| Ziehen, zwei Finger zur Seite | verschieben |
| Rad über den Reads | durch die Reads blättern |
| Rad über Genen und Abdeckung, Strg oder Cmd mit Rad, Spreizen | zoomen |
| Doppelklick | hineinzoomen |
| nach einem Klick: Pfeiltasten, `+`, `-` | verschieben und zoomen |
| Zeiger auf einem Read | Lage, Strang, Mapping-Qualität, Duplikat, Phase; nah genug auch die Basenzahlen der Stelle |

Ein Ring auf der Karte steht für alle Befunde eines Werkzeugs an diesem Ort und zeigt die
schwächste Sicherheit darunter. Farbige Säulen in der Abdeckung stehen dort, wo mindestens 15 % der
Reads von der Referenz abweichen und mindestens 4 Reads liegen. Das ist eine Darstellung der rohen
Reads, kein Varianten-Befund.

## Woher die Angaben kommen

- Zustand und Fortschritt: `run.json`. Ob ein Lauf noch lebt, sagt die Sperre auf `run.lock`, nicht
  eine Prozessnummer.
- Befunde: die [Berichtsbausteine](berichte.md) der Werkzeuge. Die Prüfsumme jedes Bausteins wird
  nachgerechnet. Passt sie nicht, gehört der Baustein zu einer anderen Probe oder erfüllen die
  Daten eine Anforderung nicht, steht das über dem Befund.
- Der Balken gewichtet die Schritte nach grober Dauer (Ausrichten und Variantensuche schwer, der
  Rest leicht). Eine Restzeit steht nur da, wenn der laufende Schritt sie selbst meldet.

## Sicherheitsring

| Ring | Bedeutung |
|---|---|
| voll mit Punkt | sicher |
| halb | teilweise sicher |
| gestrichelt | unsicher |
| leer | das Werkzeug macht keine Angabe |

Der Ring beschreibt nur die Sicherheit der Aussage, nie ihre Bedeutung für die Gesundheit.

## Datenschutz

Die App öffnet keine Netzverbindung. Verweise auf Literatur öffnet der Browser des Systems.

## Nachweis

`crates/genome-ui/tests/app.rs` bedient die App ohne Bildschirm: Probe anlegen, Analyse starten und
anhalten (mit einem Ersatzprogramm), echte Berichte von GIAB HG002 ansehen, Fehler beim Start, Karte
und Befehlszeile, beide Sprachen. Der Testrahmen prüft dabei, dass jedes Bedienelement einen Namen für Bildschirmleser hat.
Mit `GENOME_APP_BILDER=ORDNER` entstehen Bilder aller Ansichten.
