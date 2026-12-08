import pysam, glob, sys
sites=[l.split('\t') for l in open('panel_1_4.tsv') if not l.startswith('#')]
h1=set()
for f in glob.glob('s4k/hg001.*.bam'):
    if 'unsorted' in f: continue
    for r in pysam.AlignmentFile(f).fetch(until_eof=True): h1.add(r.query_name)
for a in sys.argv[1:]:
    fn='m%s.bam'%a; pysam.index(fn); b=pysam.AlignmentFile(fn); n1=n=0
    for c,p,ref,alt,*_ in sites:
        p=int(p)-1
        for col in b.pileup(c,p,p+1,truncate=True,min_mapping_quality=20,min_base_quality=20,stepper='nofilter',ignore_orphans=False,max_depth=100000):
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip: continue
                r=pr.alignment
                if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail: continue
                n+=1; n1+= r.query_name in h1
    print(a, round(n1/n,5), flush=True)
