# Mischt HG002 (60x, auf 30x verdünnt) mit Anteil a von HG001 (300x, auf a*30x verdünnt).
# Auswahl je Readname über einen festen Hash, damit beide Reads eines Paars mitgehen.
import pysam, sys, hashlib
d, a, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
def u(name, salt):
    return int.from_bytes(hashlib.blake2b((salt+name).encode(), digest_size=8).digest(), "big") / 2**64
import glob
h2s = [pysam.AlignmentFile(f) for f in sorted([g for g in glob.glob(d+"/hg002.*.bam") if "unsorted" not in g])]; h1s = [pysam.AlignmentFile(f) for f in sorted([g for g in glob.glob(d+"/hg001.*.bam") if "unsorted" not in g])]; h2 = h2s[0]
w = pysam.AlignmentFile(out+".unsorted.bam", "wb", template=h2)
tid = {n: i for i, n in enumerate(h2.references)}
n2 = n1 = 0
for r in (x for b in h2s for x in b.fetch(until_eof=True)):
    if u(r.query_name, "a") < (1 - a) * 0.5: w.write(r); n2 += 1
for r in (x for b in h1s for x in b.fetch(until_eof=True)):
    if u(r.query_name, "b") < a * 0.1:
        s = pysam.AlignedSegment.from_dict(r.to_dict(), w.header)
        w.write(s); n1 += 1
w.close()
pysam.sort("-o", out, out+".unsorted.bam"); import os; os.remove(out+".unsorted.bam")
print(out, n2, n1)
