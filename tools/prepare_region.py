#!/usr/bin/env python3
"""Make a regional subset from larger local files. No web services."""
import argparse
import gzip
import re
import json
import shutil
import tempfile
from pathlib import Path
from compile_tracks import ACCESSIONS


def text_source(path):
    with open(path, "rb") as stream:
        gz = stream.read(2) == b"\x1f\x8b"
    return (gzip.open if gz else open)(path, "rt", encoding="utf-8-sig")


def normalize(chrom):
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    return "M" if chrom == "MT" else ACCESSIONS.get(chrom,chrom)


def span(label):
    m = re.fullmatch(r"([^:\s]+):([0-9,]+)-([0-9,]+)", label)
    if not m:
        raise ValueError("Region must follow chr11:64000000-65000000 (1-based inclusive).")
    start, end = [int(i.replace(",", "")) for i in m.groups()[1:]]
    if start < 1 or end < start:
        raise ValueError("Invalid region bounds.")
    return normalize(m[1]), start-1, end


def trim_vcf(src, out, c, start, end):
    n, samples, seen_header = 0, 0, False
    with text_source(src) as inp, out.open("w", encoding="utf8") as dest:
        dest.write("##fileformat=VCFv4.2\n")
        for line in inp:
            if line.startswith("##"):
                if line.startswith(("##reference=", "##assembly=")):
                    for build in ("GRCh37", "GRCh38", "hg19", "hg38"):
                        if build.lower() in line.lower():
                            dest.write("##reference="+build+"\n")
                            break
                continue
            f = line.rstrip("\r\n").split("\t")
            if line.startswith("#CHROM"):
                samples = max(0, len(f)-9)
                if samples:
                    dest.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                dest.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
                if samples:
                    dest.write("\tFORMAT" + "".join("\tS"+str(i+1) for i in range(samples)))
                dest.write("\n")
                seen_header = True
            elif line.strip() and not line.startswith("#"):
                if not seen_header or len(f)<8 or (samples and len(f)!=samples+9):
                    raise ValueError("Invalid VCF header or sample count")
                if normalize(f[0]) != c or not start <= int(f[1])-1 < end:
                    continue
                fields = f[:8]
                fields[2], fields[7] = ".", "."
                if samples:
                    fmt = f[8].split(":")
                    if "GT" not in fmt:
                        raise ValueError("No GT in a sample-bearing VCF record. Use a standard genotyped VCF or a sites-only VCF.")
                    k = fmt.index("GT")
                    fields.append("GT")
                    for token in f[9:]:
                        g = token.split(":")
                        fields.append(g[k] if len(g)>k and g[k] else ".")
                dest.write("\t".join(fields)+"\n")
                n += 1
    if not n:
        raise ValueError("No VCF positions in requested region.")
    return n


def gene_spans(src, out, c):
    """Retain full chromosome for complete promoters and nearest annotated TSS."""
    n = 0
    with text_source(src) as inp, out.open("w", encoding="utf8") as dest:
        for line in inp:
            if not line.strip() or line.startswith(("#","track ","browser ")):
                continue
            f = line.rstrip("\r\n").split("\t")
            if normalize(f[0])!=c:
                continue
            if len(f)==9 and not f[2].isdigit():
                if f[2] not in ("gene","transcript"):
                    continue
                name = re.search(r'\bgene_name "([^"]+)"', f[8]) or re.search(r'\bgene_id "([^"]+)"', f[8])
                vals=[f[0],str(int(f[3])-1),f[4],name[1] if name else "gene","0",f[6]]
            else:
                vals=f[:6]
            if len(vals)<6 or vals[5] not in ("+","-") or not 0<=int(vals[1])<int(vals[2]):
                raise ValueError("Need full gene spans in GTF or BED6.")
            dest.write("\t".join(vals)+"\n")
            n+=1
    if not n:
        raise ValueError("No gene spans for this chromosome.")
    return n


def trim_bed(src, out, c, start, end):
    n=0
    with text_source(src) as inp, out.open("w", encoding="utf8") as dest:
        for line in inp:
            if not line.strip() or line.startswith(("#","track ","browser ")):
                continue
            f=line.rstrip().split("\t")
            if normalize(f[0])==c and int(f[1])<end and int(f[2])>start:
                dest.write(line.rstrip("\r\n")+"\n")
                n+=1
    return n


def reference(src, out, c, start, end):
    pieces, matched, offset = [], False, 0
    with text_source(src) as inp:
        for line in inp:
            if line.startswith(">"):
                if matched:
                    break
                matched = normalize(line[1:].split()[0])==c
            elif matched:
                part = line.strip()
                if offset+len(part)>start:
                    pieces.append(part[max(0,start-offset):end-offset])
                offset += len(part)
                if offset >= end:
                    break
    seq = "".join(pieces)
    if not seq:
        raise ValueError("No reference DNA found. Select a chromosome FASTA, not regional tiles.")
    out.write_text(f">chr{c}:{start+1}-{start+len(seq)}\n" + "\n".join(seq[i:i+80] for i in range(0,len(seq),80))+"\n",encoding="utf8")
    return len(seq)


def prepare(args):
    c,start,end=span(args.region)
    if args.out.exists():
        raise ValueError("Output folder already exists. Use a fresh directory.")
    if end-start>79000000 and args.reference:
        raise ValueError("Choose a smaller region or use the full FASTA with .fai directly.")
    meta={"region":args.region,"coordinates":"1-based inclusive","counts":{}}
    # Fixed flank covers the maximum supported custom motif length of 64.
    tmp = Path(tempfile.mkdtemp(prefix=".region-",dir=args.out.parent))
    try:
        counts=meta["counts"]
        if args.vcf: counts["vcf_rows"]=trim_vcf(args.vcf,tmp/"calls.vcf",c,start,end)
        if args.genes: counts["chromosome_gene_spans"]=gene_spans(args.genes,tmp/"genes.bed",c)
        if args.elements:
            counts["nearby_elements"]=trim_bed(args.elements,tmp/"elements.bed",c,start-500000,end+500000)
            if not counts["nearby_elements"]: (tmp/"elements.bed").unlink()
        if args.reference: counts["reference_bases"]=reference(args.reference,tmp/"reference.fa",c,max(0,start-64),end+64)
        (tmp/"summary.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf8")
        tmp.rename(args.out)
    except BaseException:
        shutil.rmtree(tmp,ignore_errors=True)
        raise
    return meta


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--region",required=True,help="One 1-based inclusive interval. VCF filtering uses POS.")
    p.add_argument("--out",type=Path,required=True,help="New local directory. Parent must exist.")
    for f in ("vcf","genes","elements","reference"):
        p.add_argument("--"+f,type=Path,help="Local file, optionally gzip/BGZF compressed.")
    a=p.parse_args()
    if not any((a.vcf,a.genes,a.elements,a.reference)): p.error("Specify one or more input files.")
    try:
        print(json.dumps(prepare(a),indent=2))
    except (OSError,ValueError,IndexError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
