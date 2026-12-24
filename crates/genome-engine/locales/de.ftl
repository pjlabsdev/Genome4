yes = ja
no = nein

### Dateien und Namen

input-nothing = Keine Dateien ausgewählt.
input-unknown = Diese Dateiart wird nicht unterstützt. Möglich sind FASTQ, BAM und CRAM.
input-mate-missing = Die zweite FASTQ-Datei des Paars wurde nicht gefunden. Wähle beide Dateien aus.
input-too-many = Wähle eine Probe nach der anderen: zwei FASTQ-Dateien, eine BAM oder eine CRAM.
input-not-a-pair = Diese zwei FASTQ-Dateien sehen nicht wie ein Paar aus. Die Namen sollten sich nur in 1 und 2 unterscheiden.
input-missing = Die Datei gibt es nicht mehr.
input-kind-fastq = Rohe Reads (FASTQ)
input-kind-bam = Ausgerichtete Reads (BAM)
input-kind-cram = Ausgerichtete Reads (CRAM)
name-empty = Gib einen Namen ein.
name-characters = Erlaubt sind Buchstaben ohne Umlaute, Ziffern, Punkt, Bindestrich und Unterstrich. Das erste Zeichen ist ein Buchstabe, eine Ziffer oder ein Unterstrich.
name-too-long = Der Name darf höchstens 64 Zeichen haben.
name-reserved = Windows verwendet diesen Namen selbst. Wähle einen anderen.
name-exists = Eine Probe mit diesem Namen gibt es schon.

### Start

new-sample = Neue Probe
samples = Proben
no-samples = Noch keine Proben.
folder-missing = Dieser Ordner ist gerade nicht da: { $path }. Liegt er auf einer externen Platte, schließe sie an.
folder-forget = Aus der Liste nehmen
settings = Einstellungen
open-folder = Probenordner öffnen
local-only = Alles wird auf diesem Rechner berechnet.
welcome-title = Beginne mit einer Probe
welcome-text = Genome 4 richtet deine Reads aus, sucht Varianten und typisiert die Gene, bei denen das schwierig ist. Deine Dateien bleiben, wo sie sind.
settings-broken = Die Einstellungen waren nicht lesbar, es gelten die Vorgaben. Die alte Datei liegt als settings.broken.json daneben. { $error }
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
status-skipped = Fertig, { $n } ausgelassen
status-partial = Fertig mit Fehlern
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
tool-no-program = Nicht bereit. Das Programm { $name } wurde nicht gefunden.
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
ended-silent = Keine Ausgabe, Rückgabewert { $code }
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
findings-without = Nicht untersucht, deshalb steht hier nichts zu: { $names }.
findings-why = Gründe zeigen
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
source-file = Quelle: { $file }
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
text-size = Schriftgröße
brightness = Helligkeit
folders = Ordner und Programm
about = Über Genome 4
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
license = Lizenzen
license-text = Schrift: Fira Sans und Fira Code, SIL Open Font License 1.1. Aufbau und Symbole stammen aus Mindfrei von PJ Labs (MIT oder Apache 2.0).

### Karte

tab-map = Karte
on-map = { $gene } auf der Karte zeigen
map-search = Gen oder Stelle
map-not-found = Nichts gefunden. Beispiele: APOE, chr19:44.9M oder 6p21.3.
map-whole = Alle Chromosomen
zoom-in = Vergrößern
zoom-out = Verkleinern
map-strip = Stelle auf { $name }
map-spoken = Karte von { $region }. Pfeiltasten verschieben, Plus und Minus zoomen.
map-hint = Ziehen verschiebt, das Rad blättert, mit Strg oder Cmd zoomt es. Nach einem Klick gelten Pfeiltasten, Plus und Minus.
map-hint-all = Ringe zeigen Befunde: voll heißt sicher, halb teilweise sicher, gestrichelt unsicher. Klick auf ein Chromosom oder einen Ring.
map-assembly = Die Karte gibt es nur für GRCh38. Diese Probe verwendet { $assembly }.
map-no-bam = Es gibt noch keine ausgerichteten Reads.
map-no-index = Die BAM hat keinen Index (.bai). Die Karte zeigt Gene und Befunde, aber keine Reads.
map-other = Die BAM ist nicht auf GRCh38 ausgerichtet. Die Karte zeigt keine Reads, weil sie an der falschen Stelle stünden.
map-read-error = Die BAM lässt sich nicht lesen: { $error }
map-loading = Lädt
map-amount = Datenmenge laut Index (keine Abdeckung)
map-depth = Abdeckung, bis { $max }
map-zoom-depth = Die Abdeckung erscheint ab 500.000 Basen Breite und darunter.
map-zoom-reads = Einzelne Reads erscheinen ab 60.000 Basen Breite und darunter.
map-no-md = Die Reads haben kein MD-Feld, Abweichungen von der Referenz sind deshalb unbekannt.
map-no-reads = Hier liegen keine Reads.
map-hidden = { $n ->
    [one] { $n } Read ist nicht gezeichnet.
   *[other] { $n } Reads sind nicht gezeichnet.
}
read-tip = { $start } bis { $end }, Mapping-Qualität { $mapq }
read-forward = Vorwärtsstrang
read-reverse = Rückwärtsstrang
read-duplicate = Duplikat
read-secondary = Neben- oder ergänzende Ausrichtung
read-phase = Phase { $n }

### Suche

cmd-open = Suchen
cmd-everything = Alles durchsuchen
cmd-hint = Gen, Stelle, Befund, Probe oder Handlung
cmd-none = Nichts gefunden.
cmd-gene = Gen
cmd-place = Stelle
cmd-finding = Befund
cmd-sample = Probe
cmd-action = Handlung

### Menüband und Fenster

ribbon-file = Datei
ribbon-home = Start
ribbon-view = Ansicht
ribbon-help = Hilfe
group-sample = Probe
group-analysis = Analyse
group-tools = Werkzeuge
group-certainty = Sicherheit
group-go = Gehe zu
group-width = Breite des Ausschnitts
group-zoom = Zoom
group-show = Anzeigen
ribbon-new = Neue|Probe
ribbon-open = Ordner|öffnen
ribbon-start = Analyse|starten
ribbon-continue = Analyse|fortsetzen
ribbon-report = Bericht|öffnen
ribbon-all = Alle|Befunde
ribbon-page = Als|Webseite
ribbon-zoom-in = Größer
ribbon-zoom-out = Kleiner
ribbon-dark = Dunkel-|modus
ribbon-keys = Tasten-|kürzel
ribbon-close = Menüband einklappen
ribbon-open-again = Menüband ausklappen
dark-mode = Dunkelmodus
keys = Tastenkürzel
quit = Beenden
next-sample = Nächste Probe
previous-sample = Vorige Probe
add-sample = Probe hinzufügen
now-running = Analyse läuft, { $n } %
ready = Bereit
window-minimize = Minimieren
window-maximize = Maximieren
window-restore = Wiederherstellen
window-close = Schließen
span-chromosome = Ganzes Chromosom
span-chromosome-hint = Zeigt das ganze Chromosom.
span-genes = Gene (1 Mb)
span-genes-hint = Zeigt eine Million Basen um die Mitte.
span-reads = Reads (50 kb)
span-reads-hint = Zeigt 50.000 Basen um die Mitte, mit einzelnen Reads.
span-bases = Basen (100 bp)
span-bases-hint = Zeigt 100 Basen um die Mitte, mit Buchstaben.
map-back = Voriger Ausschnitt
map-genome = GRCh38, alle Chromosomen
open-report-hint = Der Gesamtbericht öffnet sich im Browser.
open-folder-hint = Öffnet eine Probe, deren Ordner es schon gibt.

### Warum etwas gerade nicht geht

no-sample-open = Es ist keine Probe offen.
gate-running = Die Analyse läuft schon.
gate-other-runs = Gerade wird eine andere Probe analysiert. Starte diese, wenn die Analyse fertig ist: für zwei zugleich reicht der Arbeitsspeicher nicht.
gate-not-running = Es läuft keine Analyse.
gate-complete = Alle Schritte sind fertig.
gate-no-report = Den Gesamtbericht gibt es erst, wenn die Analyse fertig ist.
gate-no-tool = Öffne zuerst das Ergebnis eines Werkzeugs, das eine Webseite hat.
gate-map = Öffne zuerst die Karte.
gate-region = Wähle zuerst ein Chromosom oder eine Stelle.
gate-no-way-back = Es gibt keinen früheren Ausschnitt.
gate-one-sample = Es gibt keine andere Probe.

### Datei

back = Zurück
file-open = Öffnen
file-info = Informationen
file-single = Einzelne Werkzeuge

### Eigenschaften

properties = Eigenschaften
properties-hint = Zeigt rechts Einzelheiten zu dem, was gewählt ist.
properties-close = Eigenschaften schließen
nothing-picked = Nichts ausgewählt
nothing-picked-text = Klick auf einen Befund, um Sicherheit, Quelle und Gen zu sehen.
state = Zustand
assembly = Referenzversion
duration = Dauer
from = Von
to = Bis
copy-place = Stelle kopieren
count-findings = { $n ->
    [one] { $n } Befund
   *[other] { $n } Befunde
}
findings-hidden = { $n ->
    [one] { $n } ausgeblendet
   *[other] { $n } ausgeblendet
}
genes-here = { $n ->
    [one] { $n } Gen im Ausschnitt
   *[other] { $n } Gene im Ausschnitt
}
genes-more = { $n ->
    [one] { $n } weiteres Gen
   *[other] { $n } weitere Gene
}

### Referenzdaten

data-text = Mit diesen Dateien vergleicht Genome 4 deine Reads. Sie werden einmal geladen, geprüft und bleiben auf diesem Rechner. Deine eigenen Daten werden nirgendwohin gesendet.
data-open = Referenzdaten laden
data-asking = Prüft, was da ist
data-unknown = Der Zustand der Referenzdaten ließ sich nicht lesen.
data-ready = Alles ist da. Alle Analysen können laufen.
data-load-all = Fehlendes laden
data-load = Laden
data-size = Rund { $size } auf dem Datenträger
data-free = Freier Platz
data-loading = Referenzdaten werden geladen
data-loading-part = In Arbeit: { $part }
data-background = Du kannst weiterarbeiten. Das Laden geht weiter, auch wenn du die App schließt.
data-stop = Laden anhalten
data-state-ready = Bereit
data-state-missing = Fehlt
data-state-partial = Unvollständig
data-state-outdated = Veraltet
data-state-loading = In Arbeit
data-failed = Nicht fertig: { $part }
data-error-net = Die Quelle war nicht erreichbar. Prüf die Verbindung und versuch es noch einmal. Was schon geladen ist, bleibt erhalten.
data-error-space = Es ist zu wenig Platz frei. Schaff Platz oder wähl einen anderen Ordner.
data-error-checksum = Eine geladene Datei war zweimal beschädigt. Versuch es später oder aus einem anderen Netz.
data-error-program = Ein Programm, das diesen Teil baut, fehlt. Installier das vollständige Paket.
data-error-reference = Zuerst wird das Referenzgenom gebraucht.
data-error-processor = Dieser Prozessor kann die Verschlüsselung des Downloads nicht rechnen. Im Handbuch steht, wie du eine Datei von einem anderen Rechner verwendest.
data-ref = Referenzgenom
data-ref-text = GRCh38. Nötig für Varianten, Annotation und Zielregionen.
data-index = Index zum Ausrichten
data-index-text = Wird hier aus dem Referenzgenom gebaut. Dauert rund eine halbe Stunde und braucht bis zu 12,3 GB Arbeitsspeicher. Nur für FASTQ-Dateien nötig.
data-hla = HLA-Datenbank
data-hla-text = Bekannte HLA-Allele
data-kir = KIR-Datenbank
data-kir-text = Bekannte KIR-Allele
data-anno = Annotation
data-anno-text = Gene, Auswirkungen und bekannte Varianten
data-loci = Zielregionen
data-loci-text = Pharmakogene, Wiederholungen, mitochondriale und Y-Haplogruppen
tab-variants = Varianten
variants-reading = Varianten werden gelesen
variants-reading-text = Nur beim ersten Mal. Danach öffnet sich die Liste sofort.
variants-no-step = Für diese Probe gibt es noch keine annotierten Varianten. Sie entstehen im Schritt Annotation.
variants-no-csq = Diese Datei enthält keine Annotation. Lass den Schritt Annotation neu laufen.
variants-assembly = Diese Varianten sind nicht in GRCh38. Liste und Karte brauchen GRCh38.
variants-search = Gen, rsID oder Stelle
variants-pathogenic = ClinVar: pathogen
variants-high = Starke Wirkung
variants-protein = Ändert das Protein
variants-all = Alle mit Wirkung oder in ClinVar
variants-rare = Nur seltene (unter 1 %)
variants-pathogenic-hint = In ClinVar als pathogen oder wahrscheinlich pathogen geführt
variants-high-hint = Vorzeitiges Stoppcodon, Leserasterverschiebung, verlorene Spleißstelle und Ähnliches
variants-rare-hint = Höchstens 1 % in gnomAD oder dort nicht verzeichnet
variants-count = { $shown } von { $all } Varianten mit Wirkung oder ClinVar-Eintrag. Insgesamt hat die Probe { $total } Varianten.
variants-filtered = Vom Filter der Variantensuche verworfen und nicht aufgeführt: { $n }.
variants-unsure = Unsicher: von der Variantensuche so gekennzeichnet.
variants-weak = Grenzen, wenn die Variantensuche nichts angibt: weniger als { $depth } Reads, Genotypqualität unter { $quality } oder die Variante in weniger als { $share } % der Reads.
variants-empty = Keine Variante passt zu dieser Auswahl.
variants-col-gene = Gen
variants-col-place = Stelle
variants-col-change = Änderung
variant-effect = Wirkung
variant-consequence = Folge
variant-protein = Protein
variant-coding = Codierende Sequenz
variant-transcript = Transkript
variant-elsewhere = Stärkere Wirkung an einem anderen Transkript: { $effect } ({ $transcript })
variant-genotype = Genotyp
variant-reads = Reads
variant-reads-of = { $alt } von { $all } mit dieser Variante
variant-quality = Genotypqualität
variant-real = Wahrscheinlichkeit, dass es die Variante gibt
variant-right = Wahrscheinlichkeit, dass der Genotyp stimmt
variant-unsure = Die Variantensuche kennzeichnet diesen Fund als unsicher. Vor jeder Verwendung prüfen.
doubt-share = Der Anteil der Reads mit der Variante passt nicht zu einer von zwei Kopien.
doubt-few = Zu wenige Reads, um ein zweites Allel auszuschließen.
doubt-length = Viele Reads zeigen eine andere Länge als dieser Genotyp.
doubt-near = Direkt neben einer unsicheren Insertion oder Deletion.
doubt-overlap = Austausch einer Base unter einer möglichen Deletion.
doubt-copies = Zwei Allele, wo die Probe eine Kopie hat, oder ein Fund, wo sie keine hat.
doubt-quality = Die Reads allein geben eine Genotypqualität unter 20.
doubt-depth = Lesetiefe weit über dem Mittel der Probe.
doubt-misfit = Mindestens ein Viertel der Reads zeigt nahebei weitere Abweichungen, die keine Variante erklärt.
doubt-other = Grund laut Variantensuche: { $name }.
variant-support = Sicherheit des Genotyps
variant-supported = Durch die Reads gut belegt
variant-known = Bekannt darüber
variant-frequency = Häufigkeit
variant-no-frequency = Nicht verzeichnet
variant-no-clinvar = Nicht verzeichnet
variant-review = Prüfstand
variant-disease = Erkrankung
variant-clinvar-id = ClinVar-ID
variant-clinvar-note = Einstufung von ClinVar, nicht von Genome. Nur für die Forschung.
variant-none-picked = Klicke eine Variante an, dann stehen hier die Einzelheiten.
zygosity-both = Beide Kopien
zygosity-one = Eine Kopie
zygosity-single = Einzige Kopie
zygosity-unknown = Unbekannt
clinvar-pathogenic = Pathogen
clinvar-likely-pathogenic = Wahrscheinlich pathogen
clinvar-conflicting = Widersprüchlich
clinvar-uncertain = Unklar
clinvar-benign = Gutartig
clinvar-other = Anderes
effect-transcript-ablation = Gen entfernt
effect-splice-acceptor = Spleißakzeptor
effect-splice-donor = Spleißdonor
effect-stop-gained = Vorzeitiges Stoppcodon
effect-frameshift = Leserasterverschiebung
effect-stop-lost = Stoppcodon verloren
effect-start-lost = Startcodon verloren
effect-inframe-insertion = Einfügung im Leseraster
effect-inframe-deletion = Verlust im Leseraster
effect-missense = Aminosäuretausch
effect-protein-altering = Proteinänderung
effect-splice-region = Nahe der Spleißstelle
effect-splice-donor-5th-base = Spleißdonor, 5. Base
effect-splice-donor-region = Spleißdonor-Bereich
effect-splice-polypyrimidine-tract = Vor dem Spleißakzeptor
effect-synonymous = Synonym
effect-stop-retained = Stoppcodon erhalten
effect-start-retained = Startcodon erhalten
effect-5-prime-utr = 5'-UTR
effect-3-prime-utr = 3'-UTR
effect-intron = Intron
effect-upstream-gene = Vor dem Gen
effect-downstream-gene = Hinter dem Gen
effect-intergenic = Zwischen Genen
effect-non-coding-transcript-exon = Nicht codierendes Exon
variants-of = Varianten zu { $what }
tab-compare = Vergleich
compare-with = Mit { $name } vergleichen
compare-other = Vergleichen mit
compare-choose = Probe auswählen
compare-text = Wähle eine zweite Probe. Ihre Befunde und Varianten stehen dann neben denen dieser Probe.
compare-differences = Nur Unterschiede
compare-count = Verschieden: { $different }. Nur Zahlen: { $numbers }. Gleich: { $same }.
compare-numbers = Nur die Zahlen sind anders
compare-missing = Keine Aussage
compare-same = Keine Unterschiede.
compare-nothing = Es gibt noch keine Ergebnisse beider Proben.
compare-any = Alle Unterschiede
compare-only = Nur { $name }
compare-both = In beiden
compare-variants = { $both } in beiden, { $a } nur in { $first }, { $b } nur in { $second }.
compare-caution = Nicht gefunden kann auch heißen, dass dort zu wenige Reads liegen. Die Karte zeigt sie.
compare-not-found = Nicht gefunden
compare-versions = Die beiden Proben sind mit verschiedenen Versionen von anno-wgs annotiert. Lass die ältere neu laufen, bevor du dich auf kleine Unterschiede verlässt.
compare-family = Familie
family-parent = Anderes Elternteil
family-text = Wähle das andere Elternteil. { $name } gilt als das eine, { $child } als das Kind. Dann steht bei jeder Variante, von wem sie kommt.
family-all = Alle
family-neither = Bei keinem Elternteil
family-neither-hint = Kann neu entstanden sein. Häufiger wurde die Variante bei den Eltern übersehen oder ist beim Kind ein Fehler. Prüfe die Reads in der Karte.
family-from = Nur von { $name }
family-both = Beide Kopien betroffen
family-both-hint = Dieselbe Variante von beiden Eltern, oder zwei verschiedene im selben Gen, je eine von jedem Elternteil. Es zählen nur gefilterte Varianten.
family-conflict = Passt nicht zur Vererbung
family-conflict-hint = Beide Kopien beim Kind, aber nur ein Elternteil hat sie. Oder eine Kopie beim Kind, obwohl beide Eltern sie auf beiden haben. Der Grund kann ein Fehler oder ein fehlendes Stück sein. Gilt für Chromosom 1 bis 22.
family-count = { $shown } Varianten.
family-stranger = { $share } % der Varianten stehen bei keinem Elternteil. Das ist mehr, als bei Kind und Eltern zu erwarten ist. Prüfe, ob die Proben stimmen.
table-map = Auf der Karte zeigen
map-variants = Varianten mit Wirkung oder Eintrag in ClinVar
map-variants-wide = In ClinVar als pathogen eingestufte Varianten. Näher heran sind alle zu sehen.
map-variants-more = Weitere gleich daneben: { $n }

moment = { $day }.{ $month }.{ $year }, { $time } UTC
history-state = Ergebnis vom { $time }
history-now = Jetzt
history-before = Vorher
history-version = { $name }: vorher { $from }, jetzt { $to }.
history-build = { $name }: gleiche Version, neu gebaut (vorher { $from }, jetzt { $to }).
history-input = Programm und Daten sind gleich. Anders war die Eingabe oder eine Einstellung.
history-new = Neu
history-gone = Nicht mehr gefunden
history-unchanged = Unverändert
history-no-clinvar = Nicht in ClinVar
history-no-variants = Es gibt keine früheren Varianten zum Vergleichen. Entweder ist die Annotation seither nicht neu gelaufen, oder es wurde nur die Liste eines späteren Laufs aufgehoben.
history-variants = { $changed } geändert, { $a } neu, { $b } nicht mehr gefunden, { $listed } nur vorher oder nur jetzt in ClinVar, { $both } in beiden.
history-news = { $n ->
    [one] Ein Befund ist anders als im Lauf davor.
   *[other] { $n } Befunde sind anders als im Lauf davor.
}
history-show = Änderungen zeigen
evidence-values = Messwerte
evidence-source = So hat { $tool } sie in { $file } geschrieben, { $path }.
evidence-entries = { $n ->
    [one] ein Eintrag
   *[other] { $n } Einträge
}
evidence-yes = Ja
evidence-no = Nein
evidence-reads = Reads bei { $place } zeigen
evidence-origin = Herkunft
evidence-program = Programm
evidence-finished = Fertig
evidence-paper = Verfahren und Paper
evidence-no-validation = Der Bericht dieses Werkzeugs nennt keine Validierung.
net-offline = Lokal, offline
net-loading = Lädt Referenzdaten
net-hint = Gerechnet wird nur auf diesem Rechner. Aus dem Netz kommen nur Referenzdaten, und nur auf Knopfdruck.
scroll-hint = Bild auf, Bild ab, Pos1 und Ende rollen. Tab wechselt zwischen den Bedienelementen, Leertaste oder Eingabe drückt sie.

### Arbeitsablauf

tab-report = Bericht
next-step = Weiter: { $name }
show-on-map = Auf der Karte zeigen
gate-no-place = Wähle zuerst eine Variante oder einen Befund, der zu einem Gen gehört.
group-needs = Einmal nötig
group-deeper = Genauer ansehen
group-filter = Filter
group-content = Inhalt
ribbon-stop = Analyse|anhalten
ribbon-steps = Schritte
ribbon-data = Referenz-|daten
ribbon-on-map = Auf der|Karte
ribbon-folder = Ordner|zeigen
variants-now = Gezeigt: { $what }
compare-none = Es gibt noch nichts zum Vergleichen. Dafür braucht es eine zweite Probe oder nach einem neuen Lauf ein früheres Ergebnis dieser Probe.
report-check = Vor dem Weitergeben prüfen
report-show = Zeigen
report-overall = Gesamtbericht
data-back = Weiter mit der neuen Probe
ribbon-whole = Ganzes|Genom
ribbon-section = Voriger|Ausschnitt
