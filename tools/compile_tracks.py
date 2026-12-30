#!/usr/bin/env python3
"""Compact NCBI AR110 gene / RNA spans and GRCh38 SCREEN V4 into local chromosome shards."""
import gzip, base64, re, json, struct, sys, hashlib
from urllib.parse import unquote
from pathlib import Path
from collections import defaultdict
ROOT=Path(__file__).resolve().parents[1]
REF="https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gff.gz"
BED="https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed"
CLASSES=['PLS','pELS','dELS','CA-CTCF','CA-H3K4me3','CA-TF','CA','TF']
ACCESSIONS={f"NC_{i:06d}.{v}":(str(i) if i<23 else "X" if i==23 else "Y") for i,v in enumerate([11,12,12,12,10,12,14,11,12,11,10,12,11,9,10,10,11,10,10,11,9,11,11,10],1)}
def sha(path):
    digest=hashlib.sha256()
    with open(path,"rb") as stream:
        for b in iter(lambda: stream.read(1<<20), b""):
            digest.update(b)
    return digest.hexdigest()
def enc(data):
    return base64.b64encode(gzip.compress(data,compresslevel=6,mtime=0)).decode()
def genes(gff):
    out=defaultdict(set)
    with gzip.open(gff,"rt") as stream:
        for row in stream:
            if not row.startswith('NC_') or not ('ID=gene-' in row or 'ID=rna-' in row):continue
            code,_,kind,start,end,_,strand,_,attr=row.rstrip().split('\t')
            if code not in ACCESSIONS or not attr.startswith(('ID=gene-','ID=rna-')):continue
            assert strand in '+-'
            label=re.search(r'(?:^|;)gene=([^;]+)',attr) or re.search(r'(?:^|;)Name=([^;]+)',attr)
            name=unquote(label[1]) if label else attr.split(';')[0][3:]
            out[ACCESSIONS[code]].add((int(start)-1,int(end),name,strand))
    return out
def regions(bed):
    # 10 bytes per record before gzip. The upper byte of the last integer is the class.
    last=defaultdict(int)
    out=defaultdict(bytearray)
    with open(bed) as stream:
        for row in stream:
            code,x,y,anchor,ccre,kind=row.rstrip().split('\t')
            x,y=int(x),int(y)
            c=code[3:]
            assert ccre.startswith('EH38E') and len(ccre)==12 and y>x>=last[c]
            out[c]+=struct.pack('<IHI',x-last[c],y-x,(CLASSES.index(kind)<<24)|int(ccre[5:]))
            last[c]=x
    return out
def build(gff,bed):
    gene=genes(gff)
    reg=regions(bed)
    assert set(gene)==set(reg)==set(ACCESSIONS.values())
    result={'accessions':ACCESSIONS,'classes':CLASSES,'genes':{},'elements':{},'manifest':{}}
    for c in gene:
        block=''.join(f'chr{c}\t{a}\t{b}\t{label}\t0\t{strand}\n' for a,b,label,strand in sorted(gene[c]))
        result['genes'][c]=enc(block.encode())
        result['elements'][c]=enc(reg[c])
    result['manifest']={'assembly':'GRCh38.p14','genes':{'url':REF,'sha256':sha(gff),'spans':sum(map(len,gene.values()))},'elements':{'url':BED,'sha256':sha(bed),'records':sum(map(len,reg.values()))//10}}
    assert result['manifest']['elements']['records']==2348854
    (ROOT/'reference').mkdir(exist_ok=True)
    (ROOT/'reference/GRCh38.json').write_text(json.dumps(result,separators=(',',':')))
    (ROOT/'reference/sources.json').write_text(json.dumps(result['manifest'],indent=2))
    print(result['manifest'])
if __name__=='__main__':build(Path(sys.argv[1]),Path(sys.argv[2]))
