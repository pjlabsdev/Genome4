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

## Aufbau des Fensters

Aufbau, Farben, Symbole und Bedienmuster stammen aus Mindfrei, der Gedankenkarten-App von PJ Labs
(MIT oder Apache 2.0). Beide Apps verwenden dieselbe Zeichenbibliothek (egui).

Vorbild für das Aussehen ist Microsoft Word: Suche in der Titelleiste, Menüband mit Registern,
Meldungsleisten mit Zeichen und getönter Fläche. Senkrechte farbige Striche als Zierde
oder Kennzeichen gibt es nirgends; farbig sind in der Karte nur abweichende Basen der Reads.

### Von der Datei zum Bericht

Die Register stehen in der Reihenfolge der Arbeit. Jedes öffnet seine Ansicht und hält nur die
Werkzeuge dieses Schritts. Öffnet etwas anderes eine Ansicht (Suche, Verweis, Taste), folgt das Register.

| Schritt | Register | Frage dabei | Werkzeuge im Menüband |
|---|---|---|---|
| 1 | Analyse (Cmd+1) | Läuft alles, was fehlt? | neue Probe, Ordner öffnen, starten oder fortsetzen, anhalten, Schritte oder Protokoll, Referenzdaten |
| 2 | Befunde (Cmd+2) | Was kam heraus, und wie sicher ist es? | Werkzeuge, Sicherheitsstufen, auf der Karte, als Webseite |
| 3 | Varianten (Cmd+3) | Welche Veränderung steckt dahinter? | Filter nach ClinVar, Wirkung und Häufigkeit, auf der Karte |
| 4 | Karte (Cmd+4) | Stimmen die Reads an dieser Stelle? | ganzes Genom, voriger Ausschnitt, Breite, Zoom |
| 5 | Vergleich (Cmd+5) | Was ist anders als bei einer zweiten Probe, bei den Eltern oder früher? | Proben, Inhalt, Filter, auf der Karte |
| 6 | Bericht (Cmd+6) | Ist alles geprüft? | Bericht öffnen, Ordner zeigen |

Rechts in der Registerzeile steht ein gefüllter Knopf mit dem nächsten Schritt: Analyse starten oder
fortsetzen, dann Weiter: Befunde, Weiter: Varianten (wenn es sie gibt), Weiter: Bericht und Bericht
öffnen. Karte und Vergleich sind Abzweigungen, von dort geht es zum Bericht.

| Bereich | Inhalt |
|---|---|
| Titelleiste | Start, neue Probe, Ordner öffnen, vorige und nächste Probe; daneben der Name der Probe, in der Mitte die Suche über alles, rechts hell oder dunkel |
| Menüband | Datei, die sechs Register der Arbeit und Ansicht (Eigenschaften, Dunkelmodus, Proben wechseln, Hilfe). Ausgegraute Schaltflächen sagen am Zeiger, warum sie gerade nicht gehen. Der Pfeil ganz rechts oder ein Doppelklick auf ein Register klappt das Band ein und aus; die Register wechseln die Ansicht auch eingeklappt. In schmalen Fenstern bleiben von kleinen Schaltflächen die Symbole, der Rest lässt sich zur Seite rollen |
| Arbeitsfläche | die Ansicht des offenen Registers, zur Analyse auch das Protokoll |
| Eigenschaften | rechts: Einzelheiten zum gewählten Befund oder Kartenausschnitt, dazu Angaben zur Probe. In schmalen Fenstern ausgeblendet |
| Statusleiste | Fortschritt, Proben als Reiter, Zahl der Befunde, in der Karte der Zoomregler |
| Datei | ganze Seite mit Start, neue Probe, Öffnen, Informationen, Referenzdaten, Einstellungen. „Zurück“ oder Esc führt zur Probe |

Das Programmsymbol liegt als SVG und PNG in `crates/genome-ui/symbol`: drei Chromosomenpaare in den
Farben von PJ Labs. Die PNG-Dateien sind aus der SVG gerechnet.

## Ansichten

| Ansicht | Inhalt |
|---|---|
| Neue Probe | Dateien auswählen oder ins Fenster ziehen (FASTQ-Paar, BAM, CRAM); die zweite FASTQ-Datei wird gefunden. Name, Analysen, eigene Referenz, freier Speicherplatz. Analysen, denen Daten fehlen, stehen mit dem Grund da; von den Referenzdaten führt ein Knopf zurück zur angefangenen Probe |
| Analyse | ein Balken für den ganzen Lauf, darunter jeder Schritt mit Zustand und Dauer; Fehler mit Ursache und Abhilfe. Anhalten behält fertige Schritte |
| Protokoll | das Laufprotokoll, live, mit Suche und Filter nach Wichtigkeit |
| Befunde | Tafel mit den Kernaussagen, je Werkzeug ein Blatt, die Probenqualität zuerst, weil von ihr abhängt, wie weit den übrigen zu trauen ist. Ein Klick auf eine Zeile zeigt rechts Sicherheit, Alternativen, Quelle und Gen. Ein Klick auf den Gruppennamen öffnet das ganze Ergebnis: Tabellen, Diagramme, Güte, Verfahren, Validierung, Grenzen und Literatur. Nennt eine Tabellenzeile eine Stelle im Genom, führt sie per Klick zur Karte. Kopienzahlen stehen als Punkte über dem Genom, Werte über 6 am oberen Rand. Im Register Befunde lassen sich Sicherheitsstufen ausblenden; die Zahl der ausgeblendeten steht oben. Schritte ohne Ergebnis (gescheitert, angehalten, ausgelassen) stehen über der Tafel: was dort fehlt, ist nicht untersucht |
| Varianten | alle Varianten mit Wirkung auf ein Gen oder Eintrag in ClinVar als Tabelle. Auswahl nach ClinVar, Wirkung und Häufigkeit im Menüband (was gilt, steht neben der Suche), Suche nach Gen, rsID oder Stelle. Ein Klick zeigt rechts Folge, Genotyp, Reads und bekannte Angaben, ein Doppelklick die Stelle auf der Karte; Pfeiltasten wandern durch die Liste. Regeln: [Varianten in der App](verfahren/varianten-in-der-app.md) |
| Karte | alle Chromosomen mit den Befunden als Ringe, darunter stufenlos bis zur einzelnen Base: Gene mit Exons, die Varianten der Probe als Punkte ([Regeln](verfahren/varianten-in-der-app.md)), Abdeckung, Reads mit Abweichungen in Farbe und Buchstaben, Phase aus dem Feld HP. Woher die Daten stammen: [Daten der Genom-Karte](verfahren/karte.md) |
| Vergleich | eine zweite Probe neben der offenen. Befunde: jede Aussage beider Proben, Unterschiede farbig hinterlegt (auch eine andere Sicherheit ist ein Unterschied), dazu eigens genannt, wo nur Zahlen wie die Zahl der Reads abweichen. Varianten: nur in einer Probe, in beiden oder mit anderer Kopienzahl. Familie: von welchem Elternteil jede Variante des Kindes kommt ([Regeln](verfahren/varianten-in-der-app.md)). Öffnen auch mit Cmd+K und dem Namen der Probe. Statt einer zweiten Probe geht auch ein früheres Ergebnis derselben Probe (siehe unten), auch wenn es sonst keine Probe gibt |
| Bericht | zuerst, was vor dem Weitergeben zu prüfen ist: Schritte ohne Ergebnis, veränderte oder unlesbare Ergebnisse, nicht erfüllte Anforderungen an die Daten, Zahl der Befunde je Sicherheit (Unsicheres zuerst, „Zeigen“ führt zu genau diesen Befunden). Darunter der Gesamtbericht, die Seiten der einzelnen Werkzeuge und der Ordner |
| Referenzdaten | zeigt je Teil (Referenz, Index, HLA, KIR, Annotation, Zielregionen), ob er da ist, und lädt Fehlendes mit einem Knopf. Ein Balken für alles; das Laden läuft als eigener Prozess weiter, auch wenn die App geschlossen wird, und setzt nach einem Abbruch fort. Dahinter steht [`genome data`](werkzeuge/data.md) |
| Einstellungen | Sprache (Englisch, Deutsch), hell oder dunkel, Schriftgröße, Ordner, Programm, Prozessorkerne |

## Wenn etwas schiefgeht

| Fall | Was die App tut |
|---|---|
| Datei eines Ergebnisses fehlt, ist abgeschnitten oder verändert | nennt sie beim Werkzeug, alles andere bleibt lesbar |
| Lauf abgestürzt, Strom weg | „Unterbrochen“; Fortsetzen behält fertige Schritte |
| `genome` endet, bevor `run.json` entsteht | zeigt seine letzten Zeilen unter Analyse |
| eine andere Probe rechnet gerade | Starten ist gesperrt, weil `genome run` den Arbeitsspeicher für einen Lauf plant |
| Ordner auf einer abgezogenen Platte | steht als fehlend über den Proben; ein einzeln geöffneter lässt sich aus der Liste nehmen |
| Einstellungen nicht lesbar | es gelten die Vorgaben, die alte Datei bleibt als `settings.broken.json` |
| die App kann nicht starten | Fenster des Systems mit dem Grund |

Der Test `kaputt` verfälscht Dateien einer Probe zufällig (löschen, abschneiden, Bytes und Werte ändern)
und bedient die App danach wahllos. 24 Fälle laufen immer mit. Am 24.12.2026 liefen dazu 200 Fälle mit
den Dateien eines echten Ergebnisses (HG002, alle Schritte, Dateien bis 3 MB): kein Absturz.

## Woher ein Befund kommt
Ein Klick auf einen Befund zeigt rechts, worauf er beruht:

- **Befund:** Aussage und Sicherheit. Nennt das Werkzeug eine Stelle auf GRCh38, führt ein Knopf zu
  den Reads genau dort, sonst zum Gen.
- **Messwerte:** der Abschnitt der Ergebnisdatei, aus dem die Aussage stammt, mit den Feldnamen des
  Werkzeugs und höchstens drei Nachkommastellen. Größere Listen stehen nur mit ihrer Länge da. Zeigt
  die Quelle auf eine Tabelle statt auf JSON, stehen nur Datei und Stelle da.
- **Herkunft:** Programm mit Fassung und Commit, Ende des Schritts, Datenstände.
- **Validierung:** was der Bericht des Werkzeugs über seine Prüfung sagt, und der Weg zum Paper.

Die App rechnet hier nichts und ergänzt nichts.

## Was ist neu?
Rechnet ein Lauf einen Schritt neu, hebt [`genome run`](werkzeuge/run.md) dessen vorigen Bericht auf.
Lautet danach ein Befund anders, steht über den Befunden ein Hinweis mit der Zahl der geänderten
Befunde. „Änderungen zeigen“ öffnet den Vergleich mit dem früheren Ergebnis: je Werkzeug zuerst, was
sich an Programm oder Daten geändert hat, dann jetzt und vorher nebeneinander. Hat ein neuer Lauf
nichts geändert, steht auch das da. Werkzeuge, die nicht neu liefen, fehlen in der Liste.

Alle früheren Ergebnisse stehen in der Auswahl „Vergleichen mit“ im Register Vergleich, das jüngste zuerst, mit dem Ende
des Laufs in UTC. Bei den Varianten gelten die Regeln unter
[Varianten in der App](verfahren/varianten-in-der-app.md).

## Suche

Cmd+K oder Cmd+F (Windows und Linux: Strg) öffnet ein Feld für alles: Gen (`BRCA2`), Stelle
(`chr19:44.9M`, `6p21.3`), Befund (`rs429358`, `HLA-B`), Probe oder jede Handlung des Menübands.
Zu Genen und rsIDs führt ein Treffer auch in die Varianten.
Pfeiltasten wählen, Eingabe springt hin. Alle Tastenkürzel zeigt F1.
Cmd mit `+`, `-` und `0` ändert die Größe von Schrift und Bedienelementen; die App merkt sie sich.
Bild auf, Bild ab, Pos1 und Ende rollen die Ansicht. Alles Anklickbare ist mit Tab erreichbar und hat
einen Namen für Bildschirmleser (Test `everything_clickable_has_a_name_and_takes_the_focus`).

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
schwächste Sicherheit darunter. Daneben steht das Gen, bei mehreren das erste und die Zahl der übrigen
(`CYP2C19 +1`), bei HLA und KIR die Gruppe. Ist kein Platz für den Namen, nennt ihn der Zeiger auf dem
Ring. Farbige Säulen in der Abdeckung stehen dort, wo mindestens 15 % der
Reads von der Referenz abweichen und mindestens 4 Reads liegen. Das ist eine Darstellung der rohen
Reads, kein Varianten-Befund.

## Tempo

Gemessen am 24.12.2026 mit HG002 (ganzes Genom, 2,4x) auf 4 Kernen in der Cloud, Fenster 1920 mal 1080,
Zeit des Prozessors ohne Grafikkarte: Die Befunde stehen 0,04 s nach dem Öffnen der Probe, die Varianten
0,2 s nach dem Wechsel dorthin (aus der Zwischenablage). Ein Bild der Ansichten und des Zooms braucht
rund 1 ms, das längste 7 ms, ein Buchstabe in einem Suchfeld höchstens 6 ms. Nachmessen:
`GENOME_APP_PROBE=ORDNER cargo test --release -p genome-ui -- --ignored --nocapture how_fast`.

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

Die App öffnet selbst keine Netzverbindung. Nur auf Knopfdruck lädt `genome data` die Referenzdaten; gesendet werden
dabei keine eigenen Daten. Verweise auf Literatur öffnet der Browser des Systems.
Die Statusleiste zeigt „Lokal, offline“ und während des Ladens „Lädt Referenzdaten“, sofern das Fenster breit
genug ist. Die Anzeige folgt der Sperre von `genome data`; Nachfragen der Werkzeuge nach neuen Fassungen
schaltet `genome run` ab.

## Nachweis

`crates/genome-ui/tests/app.rs` bedient die App ohne Bildschirm: Probe anlegen, Analyse starten und
anhalten (mit einem Ersatzprogramm), echte Berichte von GIAB HG002 ansehen, Menüband, Datei-Bereich,
Fehler beim Start, Referenzdaten laden, Varianten, Karte, Vergleich, Familie und Suche, beide Sprachen. Der Testrahmen prüft dabei, dass jedes
Bedienelement einen Namen für Bildschirmleser hat.
Mit `GENOME_APP_BILDER=ORDNER` entstehen Bilder aller Ansichten.
Ein weiterer Test (`a_real_run_from_file_to_findings`, von Hand) führt mit dem echten `genome run` von der BAM bis zum
Befund.
