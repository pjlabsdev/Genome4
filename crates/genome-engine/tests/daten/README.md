# Testdaten der Crate genome-engine

Alle Berichte und Reads stammen von der öffentlichen GIAB-Probe HG002 (NIST, 60x, GRCh38, novoalign).

| Datei | Herkunft |
|---|---|
| `apoe_hg002.bam`, `.bai` | Lesungen aus chr19:44,908,501-44,909,000 |
| `apoe.report.json` | apoe-wgs 1.0.0 auf dem Ausschnitt chr19:44.8-45.0 Mb |
| `kir.report.json` | kir-wgs 1.0.0 mit IPD-KIR 2.15.0 auf chr19:53.8-55.3 Mb |
| `hla.report.json` | `hla-wgs report` (1.4.0) aus einem älteren HLA-Ergebnis derselben Probe |

Sie prüfen das Lesen der Formate, nicht die Genauigkeit der Werkzeuge.
| `varianten.vcf` | von Hand geschrieben: bekannte Varianten (rs1800562, rs1799945, rs7412) und zwei erfundene, erfundene Genotypen; Felder wie von anno-wgs |
