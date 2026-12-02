# Paralog-Karte (Versuch, 2026-12-01)

`grch38_viele_kopien.tsv`: Bereiche von GRCh38 (Hauptchromosomen) mit mehr als fünf fast gleichen
Kopien oder naher Kopie ohne Liste, 93.578 Bereiche, 95,7 Mb. Entstanden aus einem Selbstvergleich:
`fenster.py` zerlegt die Referenz in Paare aus 150er-Stücken alle 300 Basen (Abstand 500),
`genome fq2bam` richtet sie aus (Vorgabe H), dann gelten Stücke mit `AS - XS <= 30` und ohne `XA`
als "viele Kopien"; benachbarte Stücke (Abstand bis 150) werden zusammengelegt.

Nutzung: `GC_STROBE_NAH_NEHMEN=2 GC_STROBE_NAH_VORSICHT=0 GC_PARALOG_KARTE=<Datei>`.

`grch38_nahe_kopien.tsv`: alle Stücke mit `AS - XS <= 30` (mit oder ohne `XA`), 125.869 Bereiche,
205,3 Mb (6,6 % des Genoms). Nutzung: `GC_NACHSUCHE_AB=4 GC_NACHSUCHE_KARTE=<Datei>`.
