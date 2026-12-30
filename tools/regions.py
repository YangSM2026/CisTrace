"""Reproduce the four included NCBI reference examples from local copies of the pinned data."""
from pathlib import Path
import base64,gzip,struct,json,sys,hashlib
from ncbi_region import GIAB,ref_read,url,vcf_subset,sha,BY_CHR
ROOT=Path(__file__).resolve().parents[1]
REGIONS=dict(MC4R=('18',60100000,60450000),MEN1=('11',64650000,64950000),AIP=('11',67350000,67650000),GH1=('17',63750000,64050000))

def decode(d,c):
    seq=gzip.decompress(base64.b64decode(d['elements'][c]))
    x=0;out=[]
    for dx,width,code in struct.iter_unpack('<IHI',seq):
        x+=dx
        out.append((x,x+width,'EH38E%07d'%(code&0xffffff),d['classes'][code>>24]))
    genes=gzip.decompress(base64.b64decode(d['genes'][c])).decode().splitlines()
    return out,[g.split('\t') for g in genes]
def windows(d,c,s,e,dna):
    sites,spans=decode(d,c)
    mask=bytearray(e-s)
    def mark(a,b,state):
        lo=max(a,s)-s;hi=min(b,e)-s
        if lo<hi:mask[lo:hi]=bytes([state])*(hi-lo)
    bed=[];queries=[]
    for x,y,id,cls in sites:
        if x>=e or y<=s:continue
        mark(x,y,1)
        if cls=='dELS':
            a=(x+y)//2-50
            if a>=s and a+101<=e:
                queries.append(a)
                bed.append(f'chr{c}\t{a}\t{a+101}\t{id}')
                mark(a,a+101,1)
    unsafe=bytearray(e-s)
    def avoid(a,b,_state=1):
        lo=max(a,s)-s;hi=min(b,e)-s
        if lo<hi:unsafe[lo:hi]=bytes([1])*(hi-lo)
    for a,b,_,cls in sites:
        if cls=='PLS':avoid(a,b)
    for _,x,y,name,_,st in spans:
        x,y=int(x),int(y);t=x if st=='+' else y-1
        avoid(min(x,t-(2000 if st=='+' else 500)),max(y,t+1+(500 if st=='+' else 2000)),1)
        mark(min(x,t-(2000 if st=='+' else 500)),max(y,t+1+(500 if st=='+' else 2000)),1)
    def dna_at(a):return dna[a-s:a-s+101]
    def gc(a):
        seq=dna_at(a)
        return seq.count('G')+seq.count('C')
    available=[a for a in range(s,e-100,101) if not any(mask[a-s:a-s+101]) and 'N' not in dna_at(a)]
    controls=[];used=set()
    for a in queries:
        if any(unsafe[a-s:a-s+101]): continue
        if not available:break
        x=min(available,key=lambda x:(abs(gc(x)-gc(a)),abs(x-a)))
        available.remove(x);controls.append(x)
    def as_fasta(items):return ''.join(f'>{BY_CHR[c]}:{a+1}-{a+101}\n{dna_at(a)}\n' for a in items)
    return {'sequences.fa':as_fasta(queries),'background.fa':as_fasta(controls),'regions.bed':'\n'.join(bed)+'\n'}
def make(raw,giab,local_slices=None):
    out=ROOT/'examples'
    d=json.loads((ROOT/'reference/GRCh38.json').read_text())
    data={key:[] for key in REGIONS}
    if local_slices is None:
        with gzip.open(giab,'rt') as vcf:
            for row in vcf:
                if not row.startswith(('chr11\t','chr17\t','chr18\t')):continue
                chrom,pos,_=row.split('\t',2)
                for k,(c,s,e) in REGIONS.items():
                    if chrom=='chr'+c and s<int(pos)<=e:data[k].append(row)
    else:
        for k in data:data[k]=(local_slices/(k+'.tsv')).read_text().splitlines()
    manifest={'assembly':'GRCh38.p14','hg002_sites_only':GIAB,'vcf_source_sha256':sha(giab),'loci':{}}
    for key,(c,s,e) in REGIONS.items():
        path=raw/(key+'.fa')
        ref=ref_read(path,c,s,e)
        files={'reference.fa':path.read_text(),'calls.vcf':vcf_subset(data[key],c,s,e,ref,s),**windows(d,c,s,e,ref)}
        folder=out/key
        folder.mkdir(exist_ok=True,parents=True)
        for f,v in files.items():(folder/f).write_text(v)
        manifest['loci'][key]=dict(chrom=c,start1=s+1,end1=e,accession=BY_CHR[c],url=url(c,s,e),sha256=sha(path),
           sites=len(data[key]),verified=len(data[key]),queries=files['sequences.fa'].count('>'),controls=files['background.fa'].count('>'))
        print(key,len(data[key]),files['sequences.fa'].count('>'),files['background.fa'].count('>'))
    (out/'sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
if __name__=='__main__':
    make(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]) if len(sys.argv)>3 else None)
