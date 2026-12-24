yes = ja
no = nein

### Dateien und Namen

input-nothing = Keine Dateien ausgewählt.
input-unknown = Diese Dateiart wird nicht unterstützt. Möglich sind FASTQ, BAM und CRAM.
input-mate-missing = Die zweite FASTQ-Datei des Paars wurde nicht gefunden. Wähle beide Dateien aus.
input-too-many = Wähle eine Probe nach der anderen: zwei FASTQ-Dateien, eine BAM oder eine CRAM.
input-not-a-pair = Diese zwei FASTQ-Dateien sehen nicht wie ein Paar aus. Die Namen sollten sich nur in 1 und 2 unterscheiden.
input-missing = Die Datei gibt es nicht mehr.
input-kind-fastq = Rohe Lesungen (FASTQ)
input-kind-bam = Ausgerichtete Lesungen (BAM)
input-kind-cram = Ausgerichtete Lesungen (CRAM)
name-empty = Gib einen Namen ein.
name-characters = Erlaubt sind Buchstaben ohne Umlaute, Ziffern, Punkt, Bindestrich und Unterstrich. Das erste Zeichen ist ein Buchstabe, eine Ziffer oder ein Unterstrich.
name-too-long = Der Name darf höchstens 64 Zeichen haben.
name-reserved = Windows verwendet diesen Namen selbst. Wähle einen anderen.
name-exists = Eine Probe mit diesem Namen gibt es schon.

### Seitenleiste und Start

new-sample = Neue Probe
samples = Proben
no-samples = Noch keine Proben.
settings = Einstellungen
open-folder = Probenordner öffnen
local-only = Alles wird auf diesem Rechner berechnet.
welcome-title = Beginne mit einer Probe
welcome-text = Genome 4 richtet deine Lesungen aus, sucht Varianten und typisiert die Gene, bei denen das schwierig ist. Deine Dateien bleiben, wo sie sind.
drop-title = Zieh deine Dateien hierher
drop-text = Zwei FASTQ-Dateien, eine BAM oder eine CRAM
drop-now = Loslassen zum Hinzufügen
choose-files = Dateien auswählen
dismiss = Ausblenden
program-missing = Das Analyseprogramm genome wurde nicht gefunden. Ohne es kannst du Ergebnisse lesen, aber keine Analyse starten.
choose-program = Programm genome auswählen
folder-no-sample = In { $path } liegt keine Probe.
sample-gone = Den Ordner dieser Probe gibt es nicht mehr.

### Zustand einer Probe

status-new = Noch nicht analysiert
status-starting = Startet
status-running = { $done } von { $all } Schritten fertig
status-done = Fertig
status-partial = Fertig, einzelne Schritte gescheitert
status-failed = Gescheitert
status-cancelled = Angehalten
status-interrupted = Unterbrochen
status-unreadable = Dateien nicht lesbar
state-waiting = wartet
state-running = läuft
state-done = fertig
state-failed = gescheitert
state-skipped = ausgelassen
state-cancelled = angehalten
state-unknown = Zustand unbekannt

### Neue Probe

change = Ändern
sample-name = Name der Probe
name-hint = Der Name wird zum Ordnernamen.
analyses = Analysen
analyses-text = Alles, was bereit ist, ist ausgewählt.
tools-asking = Prüft, welche Analysen bereit sind
tools-unknown = Die Liste der Analysen ließ sich nicht lesen. Es laufen alle verfügbaren Analysen.
tool-missing = Nicht bereit. Es fehlt: { $what }
tool-missing-size = Nicht bereit. Es fehlt: { $what } ({ $size })
reference = Referenzgenom
reference-none = Vorgabe des Programms
reference-text = Nur nötig, wenn du statt der Vorgabe eine eigene Datei verwenden willst.
reference-cram = Wähle die Datei, mit der diese CRAM entstanden ist. Ohne sie sind manche Analysen vielleicht nicht möglich.
choose-reference = Referenz auswählen
remove = Entfernen
disk-free = { $free } frei in { $path }. Gebraucht werden grob { $need }.
disk-low = In { $path } sind nur { $free } frei. Gebraucht werden grob { $need }. In den Einstellungen kannst du einen anderen Ordner wählen.
create-start = Anlegen und starten
create-only = Nur anlegen

### Probe

tab-findings = Befunde
tab-analysis = Analyse
tab-log = Protokoll
start = Analyse starten
continue = Analyse fortsetzen
stop = Analyse anhalten
stop-hint = Fertige Schritte bleiben erhalten. Du kannst später fortsetzen.
stopping = Hält an
open-report = Bericht öffnen
show-folder = Ordner zeigen
not-started = Die Analyse wurde noch nicht gestartet.
start-no-input = Die Eingabedateien dieser Probe sind nicht bekannt. Lege mit den Dateien eine neue Probe an.
file-gone = Diese Datei fehlt: { $path }
start-failed = Die Analyse ließ sich nicht starten: { $error }
sample-unreadable = Einzelne Dateien dieser Probe lassen sich nicht lesen:
interrupted-text = Die letzte Analyse endete vorzeitig, zum Beispiel durch einen Absturz oder Stromausfall. Setze die Analyse fort: fertige Schritte bleiben erhalten.
ended-early = Das Programm endete mit einem Fehler. Seine letzten Zeilen:
progress = Fortschritt
elapsed = Läuft seit { $time }.
step-left = Noch etwa { $time } für diesen Schritt.
can-close = Du kannst dieses Fenster schließen. Die Analyse läuft weiter.
view-result = Ergebnis ansehen
error-cause = Ursache
error-action = Was tun
error-code = Kennung
input = Eingabedateien
folder = Ordner

### Protokoll

log-search = Protokoll durchsuchen
log-all = Alles
log-info = Meldungen
log-warn = Warnungen
log-error = Fehler
log-empty = Es gibt noch kein Protokoll.
log-count = { $n ->
    [one] { $n } Zeile. Zeiten in UTC.
   *[other] { $n } Zeilen. Zeiten in UTC.
}
log-dropped = { $n ->
    [one] { $n } frühere Zeile steht nur in der Datei run.log.jsonl.
   *[other] { $n } frühere Zeilen stehen nur in der Datei run.log.jsonl.
}
log-broken = { $n ->
    [one] { $n } Zeile war nicht lesbar.
   *[other] { $n } Zeilen waren nicht lesbar.
}

### Befunde

all-findings = Alle Befunde
findings = Befunde
findings-soon = Befunde erscheinen hier, sobald die erste Analyse fertig ist.
findings-none = Es gibt noch keine Befunde.
findings-more = Die Analyse läuft noch. Weitere Befunde folgen.
full-result = Ganzes Ergebnis
more-findings = { $n ->
    [one] { $n } weiterer Befund im ganzen Ergebnis.
   *[other] { $n } weitere Befunde im ganzen Ergebnis.
}
no-findings = Diese Analyse meldet keine Befunde.
report-unreadable = Dieses Ergebnis lässt sich nicht lesen:
other-sample = Dieses Ergebnis gehört zur Probe { $found }, nicht zu { $expected }.
checksum-wrong = Dieses Ergebnis wurde nachträglich verändert oder ist beschädigt. Verlass dich nicht darauf.
quality-low = Die Daten erfüllen nicht jede Anforderung dieser Analyse. Siehe Güte.
certain = Sicher
partial = Teilweise sicher
uncertain = Unsicher
unstated = Keine Angabe zur Sicherheit
source = Quelle: { $file }, { $path }
open-page = Als Webseite öffnen
meaning = Bedeutung
quality = Güte
quality-measure = Messgröße
value = Wert
requirement = Anforderung
verdict = Ergebnis
met = erfüllt
not-met = nicht erfüllt
method = Verfahren
validation = Validierung
limits = Grenzen
limit-sample = In dieser Probe: { $text }
literature = Literatur
block-unknown = Diese Version der App kann diesen Teil nicht zeichnen ({ $kind }). Die Webseite zeigt ihn.
table-empty = Keine Einträge.
ruo = Nur für Forschungszwecke. Kein Medizinprodukt und kein Ersatz für ärztlichen Rat.

### Einstellungen

language = Sprache
as-system = Wie im System
appearance = Darstellung
light = Hell
dark = Dunkel
choose = Auswählen
use-default = Vorgabe verwenden
samples-folder = Ordner für neue Proben
data-folder = Referenzdaten
data-folder-none = Vorgabe des Programms
program = Analyseprogramm
program-none = Nicht gefunden
threads = Prozessorkerne
threads-all = Alle { $n } verwenden
threads-used = Kerne
version = Version
license = Schrift
license-text = IBM Plex, SIL Open Font License 1.1.
