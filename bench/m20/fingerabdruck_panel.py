# Baut die Fingerabdruck-Stellen aus gnomAD v4.1 Genomen (CC0): je Fenster von 10 kb alle
# 500 kb bis zu 3 häufige SNVs. Fortsetzbar: fertige Chromosomen werden übersprungen.
import pysam, sys, os, time
URL='https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.{c}.vcf.bgz'
POPS=['afr','amr','eas','nfe','sas']
OUT=sys.argv[1]
os.makedirs(OUT, exist_ok=True)
fai=[l.split('\t') for l in open('/home/user/tools/ref38/GRCh38.fa.fai')] if os.path.exists('/home/user/tools/ref38/GRCh38.fa.fai') else None
LEN={'chr1':248956422,'chr2':242193529,'chr3':198295559,'chr4':190214555,'chr5':181538259,'chr6':170805979,'chr7':159345973,'chr8':145138636,'chr9':138394717,'chr10':133797422,'chr11':135086622,'chr12':133275309,'chr13':114364328,'chr14':107043718,'chr15':101991189,'chr16':90338345,'chr17':83257441,'chr18':80373285,'chr19':58617616,'chr20':64444167,'chr21':46709983,'chr22':50818468,'chrX':156040895}
def f(x):
    try: return float(x[0] if isinstance(x,tuple) else x)
    except Exception: return None
for c in LEN:
    done=os.path.join(OUT,c+'.tsv')
    if os.path.exists(done): continue
    t=time.time(); rows=[]
    for attempt in range(5):
        try:
            v=pysam.VariantFile(URL.format(c=c)); break
        except Exception as e:
            time.sleep(10*(attempt+1))
    for start in range(1_000_000, LEN[c]-1_000_000, 500_000):
        recs=None
        for attempt in range(5):
            try:
                recs=list(v.fetch(c,start,start+10_000)); break
            except Exception as e:
                time.sleep(5*(attempt+1))
                try: v=pysam.VariantFile(URL.format(c=c))
                except Exception: pass
        if recs is None: continue
        indel=[r.pos for r in recs if (len(r.ref)!=1 or any(len(a)!=1 for a in r.alts)) and (f(r.info.get('AF',0)) or 0)>0.01]
        cand=[]
        for r in recs:
            if len(r.alts)!=1 or len(r.ref)!=1 or len(r.alts[0])!=1: continue
            if list(r.filter.keys()) not in ([], ['PASS']): continue
            info=r.info
            if info.get('lcr') or info.get('segdup'): continue
            af=f(info.get('AF'))
            if af is None or not 0.25<=af<=0.75: continue
            pops=[f(info.get('AF_'+p)) for p in POPS]
            if any(p is None or not 0.1<=p<=0.9 for p in pops): continue
            if any(abs(r.pos-i)<=20 for i in indel): continue
            if c=='chrX' and not info.get('non_par'): continue
            cand.append((abs(af-0.5), r.pos, r.ref, r.alts[0], af, pops))
        cand.sort(); took=[]
        for x in cand:
            if all(abs(x[1]-y[1])>=1000 for y in took): took.append(x)
            if len(took)==3: break
        for x in sorted(took, key=lambda y:y[1]):
            rows.append('\t'.join([c,str(x[1]),x[2],x[3],'%.4f'%x[4]]+['%.4f'%p for p in x[5]]))
    with open(done+'.tmp','w') as o: o.write('\n'.join(rows)+'\n')
    os.rename(done+'.tmp',done)
    print(c,len(rows),'%.0f s'%(time.time()-t),flush=True)
