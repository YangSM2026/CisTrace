#!/usr/bin/env python3
"""Retrieve a public human RefSeq interval and optionally its published HG002 VCF slice."""
import argparse, gzip, json, re, urllib.parse, urllib.request, shutil, tempfile
from pathlib import Path
from compile_tracks import ACCESSIONS,sha
from prepare_region import span
GIAB='https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz'
BY_CHR={v:k for k,v in ACCESSIONS.items()}
def url(c,s,e):
    q=urllib.parse.urlencode(dict(id=BY_CHR[c],db="nuccore",report="fasta",**{"from":s+1},to=e,retmode="text"))
    return 'https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?'+q

def ref_read(path,c,s,e):
    f=path.read_text(encoding='utf8').splitlines()
    assert f[0].split()[0]==f'>{BY_CHR[c]}:{s+1}-{e}',"Unexpected RefSeq accession or position"
    seq="".join(f[1:]).upper()
    if len(seq)!=e-s or not re.fullmatch('[ACGTN]+',seq):
        raise ValueError("Invalid RefSeq FASTA response.")
    return seq

def vcf_subset(lines,c,s,e,seq,offset):
    # Preserve actual site fields. Remove INFO and individual genotype fields.
    out=['##fileformat=VCFv4.2','##source=GIAB_HG002_GRCh38_v4.2.1_sites_only','##reference=GRCh38',
         '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
    for line in lines:
        if not line.startswith('chr'+c+'\t'):continue
        row=line.rstrip().split('\t')
        pos=int(row[1])-1
        if pos<s or pos>=e:continue
        if seq[pos-offset:pos-offset+len(row[3])]!=row[3]:
            raise ValueError('REF mismatch or insufficient flanking bases.')
        out.append('\t'.join(row[:7]+['.']))
    if len(out)==4:raise ValueError("No HG002 benchmark calls in requested interval.")
    return '\n'.join(out)+'\n'

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--region",required=True,help="e.g. chr11:64650001-64950000, 1-based inclusive")
    a.add_argument("--out",required=True,type=Path,help="new local directory")
    a.add_argument("--hg002",action='store_true',help="also read the archived ~156 MB autosomal VCF from the NCBI GIAB release")
    a.add_argument("--local-giab",type=Path,help="use a previously downloaded HG002 v4.2.1 GRCh38 .vcf.gz")
    args=a.parse_args()
    c,s,e=span(args.region)
    if c not in BY_CHR or e-s>2000000:a.error("Choose a GRCh38 chromosome 1-22, X or Y and at most 2 Mb.")
    if (args.hg002 or args.local_giab) and c in ['X','Y']:a.error("The VCF is autosomal.")
    if args.out.exists():a.error("Choose a new output directory.")
    ref_url=url(c,s,e)
    print("Sending this public interval to NCBI",ref_url)
    d=Path(tempfile.mkdtemp(dir=args.out.parent))
    try:
        ref=d/'reference.fa'
        with urllib.request.urlopen(ref_url,timeout=100) as r:ref.write_bytes(r.read())
        seq=ref_read(ref,c,s,e)
        meta={'source':ref_url,'accession':BY_CHR[c],'FASTA_sha256':sha(ref)}
        if args.hg002 or args.local_giab:
            src=args.local_giab or d/'HG002.vcf.gz'
            if not args.local_giab:
                with urllib.request.urlopen(GIAB,timeout=240) as r,open(src,'wb') as f:shutil.copyfileobj(r,f)
            with gzip.open(src,'rt') as lines:
                vcf=vcf_subset(lines,c,s,e,seq,s)
            (d/'calls.vcf').write_text(vcf)
            meta.update({'giab':GIAB,'vcf_source_sha256':sha(src)})
            if not args.local_giab:src.unlink()
        (d/'sources.json').write_text(json.dumps(meta,indent=2)+'\n')
        d.rename(args.out)
    except BaseException:
        shutil.rmtree(d,ignore_errors=True)
        raise
    print('Saved',args.out)
if __name__=='__main__':main()
