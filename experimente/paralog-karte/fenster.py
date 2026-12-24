import re
import gzip,sys
comp=str.maketrans('ACGTN','TGCAN'); L=150;ins=500;step=int(sys.argv[3]);q='I'*L
a=gzip.open(sys.argv[1],'wt',compresslevel=3); b=gzip.open(sys.argv[2],'wt',compresslevel=3)
def emit(name,seq):
    for x in range(0,len(seq)-ins,step):
        r1=seq[x:x+L]; r2=seq[x+ins-L:x+ins]
        if r1.count('N')>5 or r2.count('N')>5: continue
        r2=r2.translate(comp)[::-1]
        a.write(f'@{name}:{x}\n{r1}\n+\n{q}\n'); b.write(f'@{name}:{x}\n{r2}\n+\n{q}\n')
name=None;buf=[]
for l in gzip.open('/home/user/tools/ref/grch38.fa.gz','rt'):
    if l[0]=='>':
        if name and keep: emit(name,re.sub('[^ACGT]','N',''.join(buf).upper()))
        name=l[1:].split()[0]; buf=[]
        keep=('_' not in name) and name not in ('chrM','chrEBV')
    elif keep: buf.append(l.strip())
if name and keep: emit(name,re.sub('[^ACGT]','N',''.join(buf).upper()))
a.close(); b.close()
