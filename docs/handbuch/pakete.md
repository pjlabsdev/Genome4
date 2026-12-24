# Installationspakete

Stand: gebaut.

Ein Paket je System enthält `genome` und alle eigenen Werkzeuge. Es wird ausgepackt und läuft, ohne
Installation, ohne Rust und ohne fremde Programme. Gebaut wird es von `genome-paket`, einem
Hilfsprogramm in diesem Repository, das selbst nicht ausgeliefert wird.

## Systeme

| System | Datei | Voraussetzung |
|---|---|---|
| macOS, Apple-Prozessor | `genome-<version>-macos-arm64.tar.gz` | macOS 11 |
| Linux x86-64 und arm64 | `genome-<version>-linux-x86_64.tar.gz`, `genome-<version>-linux-arm64.tar.gz` | glibc 2.35 (Ubuntu 22.04) |
| Windows x86-64 | `genome-<version>-windows-x86_64.zip` | keine; die C-Laufzeit ist eingebaut |

## Aufbau

```text
Genome-4/
  genome[.exe]
  genome-app[.exe]           Oberfläche
  tools/<werkzeug>[.exe]
  tools/tools.lock.json      was im Paket liegt, mit Commit und Prüfsumme
  LICENSES/                  Lizenzen der Werkzeuge und aller eingebauten Crates
  README.txt, LIESMICH.txt
```

Unter macOS entsteht stattdessen `Genome.app`: Programme in
`Contents/MacOS`, Werkzeuge in `Contents/MacOS/tools`, die Liste in
`Contents/Resources/tools.lock.json`. Neben den Programmen darf sie dort nicht liegen, weil
`codesign` zwischen Programmen keine Datendateien erlaubt.

Referenzgenom, HLA- und KIR-Datenbanken und das Annotationspaket sind nie enthalten.

## Welche Fassung der Werkzeuge

Die Datei `tools.json` im Wurzelordner legt je Werkzeug Version und vollen Commit fest
([Format](formate/genome-tools.md)). Ein neues Werkzeug oder eine neue Fassung ist eine Änderung
dieser Datei. Der Bau bricht ab, wenn der Commit eine andere Version trägt als eingetragen.

## Bauen

```bash
cargo run -p genome-paket -- bauen                # nach target/paket
cargo run -p genome-paket -- pruefen target/paket/genome-0.1.0-linux-x86_64.tar.gz
```

Gebaut wird für das System, auf dem der Befehl läuft. Fertige Werkzeuge bleiben je Commit in
`target/paket-speicher`, ein neuer Eintrag in `tools.json` baut nur dieses Werkzeug neu.

In der CI baut der Workflow `paket` alle vier Pakete und legt sie 14 Tage als Artefakt am Lauf ab.
Er läuft nur auf Abruf: unter Actions von Hand, mit Auswahl des Systems, oder am Pull Request über
das Etikett `paket`. Er veröffentlicht nichts.

## Prüfung

`genome-paket pruefen` behandelt das Archiv wie ein Nutzer und bricht beim ersten Fehler ab:

1. Auspacken in einen Ordner mit Leerzeichen und Umlaut.
2. Prüfsumme jedes Programms gegen `tools.lock.json`.
3. Nur Bibliotheken, die jedes System mitbringt.
4. Jedes Programm startet mit leerem `PATH` und meldet die eingetragene Version.
5. `genome tools --json` findet jedes Werkzeug im Paket selbst und liest die eingetragene Version,
   sobald `genome` diesen Befehl hat. Fehlende Daten sind hier kein Fehler.
6. `genome run` startet jedes Werkzeug im Paket, einmal ab BAM und einmal ab FASTQ (siehe unten).
7. Unter macOS: gültige Signaturen, und die Oberfläche läuft fünf Sekunden nach dem Start noch.

### Verstehen sich `genome run` und die Werkzeuge?

Die Versionsnummer allein genügt nicht: Zwei Commits von `brca12-wgs` hießen beide 2.0.0, aber nur
der neuere lief ohne `--reference`. Deshalb rechnet der Bau vor dem Packen, und `pruefen` noch
einmal, eine erfundene Probe aus 2.000 Read-Paaren auf chr1. Referenz und Datenbanken sind
Attrappen, es wird nichts geladen. Dauer: etwa 25 Sekunden.

- `index`, `qc`, `call`, `cnv`, `sv` und ab FASTQ auch `fq2bam` müssen fertig werden.
- `apoe`, `lpa`, `brca12`, `hla`, `kir`, `loci` und `anno` dürfen am Fehlen ihrer Reads oder
  Daten scheitern, aber nur mit dem einen Fehlercode, der in `crates/genome-paket/src/calls.rs`
  steht. Jeder andere Fehler bricht den Bau ab und zeigt die Ausgabe des Werkzeugs.

Ändert ein Werkzeug diesen Fehlercode, wird er dort nachgezogen. Nicht erkannt wird ein
Widerspruch, der erst nach dem Lesen der echten Datenbank auffiele, und ein Lauf ab CRAM.

Das belegt, dass alles startet, nicht dass die Ergebnisse stimmen. Dafür gilt die
[Validierung](validierung.md) jedes Werkzeugs.

## Signatur unter macOS

Ohne Zertifikat werden die Programme nur ad hoc signiert. macOS blockiert ein aus dem Internet
geladenes Paket dann beim ersten Start; LIESMICH.txt beschreibt die einmalige Freigabe. Mit einer
Developer ID signiert und notarisiert der Workflow selbst, sobald diese Geheimnisse im Repository
liegen. Dieser Weg ist gebaut, aber noch nie gelaufen:

| Geheimnis | Inhalt |
|---|---|
| `APPLE_CERT_P12` | Zertifikat "Developer ID Application" mit Schlüssel, base64 |
| `APPLE_CERT_PASSWORD` | Kennwort der P12-Datei |
| `APPLE_NOTARY_KEY` | Inhalt der .p8-Datei des App-Store-Connect-Schlüssels |
| `APPLE_NOTARY_KEY_ID`, `APPLE_NOTARY_ISSUER` | Kennungen dazu |

Notarisiert wird `Genome.app`, also erst mit der Oberfläche.
