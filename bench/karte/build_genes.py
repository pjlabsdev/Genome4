#!/usr/bin/env python3
"""Baut crates/genome-engine/data/gene_grch38.tsv.gz und banden_grch38.tsv.gz.

Aufruf: build_genes.py GENCODE.gtf[.gz] CYTOBAND.txt.gz AUSGABEORDNER

Je Gen ein Transkript: MANE Select, sonst Ensembl canonical. Aufgenommen sind proteinkodierende
Gene, die Gene der eigenen Werkzeuge (KIR, HLA) auch als Pseudogen und die Gene des
Mitochondriums. Spalten: Name, Contig, Strang, Start, Ende, CDS-Start, CDS-Ende (1-basiert,
einschließlich; 0 = nicht kodierend), Transkript, Exons als Start-Ende mit Komma getrennt.
"""
import gzip, re, sys

gtf, bands, out = sys.argv[1:4]
CHROMS = {f"chr{c}" for c in [*range(1, 23), "X", "Y", "M"]}
op = lambda p: gzip.open(p, "rt") if p.endswith("gz") else open(p)
attr = lambda s, k: (re.search(k + r' "([^"]*)"', s) or [None, ""])[1]

best, exons, cds = {}, {}, {}
with op(gtf) as f:
    for line in f:
        if line[0] == "#":
            continue
        c, _, kind, s, e, _, strand, _, a = line.rstrip("\n").split("\t")
        if c not in CHROMS:
            continue
        tid = attr(a, "transcript_id")
        s, e = int(s), int(e)
        if kind == "exon":
            exons.setdefault(tid, []).append((s, e))
        elif kind == "CDS":
            lo, hi = cds.get(tid, (s, e))
            cds[tid] = (min(lo, s), max(hi, e))
        elif kind == "transcript":
            name, typ = attr(a, "gene_name"), attr(a, "transcript_type")
            rank = 0 if '"MANE_Select"' in a else 1 if '"Ensembl_canonical"' in a else 9
            keep = typ == "protein_coding" or c == "chrM" or re.match(r"(KIR[23]D|HLA-)", name)
            if rank < 9 and keep and name and not name.startswith("ENSG"):
                key = (name, c)
                if key not in best or rank < best[key][0]:
                    best[key] = (rank, c, strand, s, e, tid)

order = {c: i for i, c in enumerate([f"chr{x}" for x in [*range(1, 23), "X", "Y", "M"]])}
rows = sorted(best.items(), key=lambda kv: (order[kv[1][1]], kv[1][3], kv[0][0]))


def write(path, lines):
    # feste Zeit im gzip-Kopf: gleiche Eingabe ergibt die gleiche Datei
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as z:
        z.write(("\n".join(lines) + "\n").encode())


write(f"{out}/gene_grch38.tsv.gz", [
    "\t".join(map(str, [name, c, strand, s, e, *cds.get(tid, (0, 0)), tid,
                        ",".join(f"{a}-{b}" for a, b in sorted(exons[tid]))]))
    for (name, _), (_, c, strand, s, e, tid) in rows
])
lines = []
with op(bands) as f:
    for line in f:
        c, s, e, n, g = line.rstrip("\n").split("\t")
        if c in CHROMS:
            lines.append((order[c], int(s), f"{c}\t{s}\t{e}\t{n}\t{g}"))
write(f"{out}/banden_grch38.tsv.gz", [x[2] for x in sorted(lines)])
print(len(rows), "Gene,", len(lines), "Banden")
