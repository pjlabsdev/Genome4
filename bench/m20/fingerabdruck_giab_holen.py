# Holt Reads an Fingerabdruck-Stellen aus zwei entfernten GIAB-BAMs (HG002 60x, HG001 300x)
# und schreibt je Probe eine BAM (nur Reads an den Stellen, ohne Unterauswahl).
import pysam, sys, os
panel, n, out, part, parts, only = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
B = "https://giab.s3.amazonaws.com/data/"
src = {
 "hg002": B+"AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam",
 "hg001": B+"NA12878/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam",
}
sites = [l.split("\t")[:2] for l in open(panel) if not l.startswith("#")]
step = max(1, len(sites)//n); sites = sites[::step][:n][part::parts]
os.makedirs(out, exist_ok=True); os.chdir(out)
for name, url in src.items():
    if name != only: continue
    bam = pysam.AlignmentFile(url, "rb")
    w = pysam.AlignmentFile(f"{name}.{part}.unsorted.bam", "wb", template=bam)
    seen = set(); k = 0
    for i, (c, p) in enumerate(sites):
        p = int(p) - 1
        for r in bam.fetch(c, p, p+1):
            key = (r.query_name, r.flag)
            if key in seen: continue
            seen.add(key); w.write(r); k += 1
        if i % 200 == 0: print(name, i, k, flush=True)
    w.close()
    pysam.sort("-o", f"{name}.{part}.bam", f"{name}.{part}.unsorted.bam"); os.remove(f"{name}.{part}.unsorted.bam")
    print(name, "fertig", k, flush=True)
