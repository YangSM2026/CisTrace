"""Collect four public reference screens using the same serializers as the app."""
import csv
import json
import shutil
import sys
import zipfile
from pathlib import Path

def read(path):
    with path.open(encoding='utf8') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def write(path,rows):
    with path.open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def collect(root,out):
    sources=json.loads(Path('examples/sources.json').read_text())
    out.mkdir(parents=True,exist_ok=False)
    best=[]
    summary=[]
    for region,source in sources['loci'].items():
        stats={'region_label':region,'assembly':'GRCh38','accession':source['accession'],'start1':source['start1'],
               'end1':source['end1'],'vcf_sites':source['sites']}
        for mode in ['VCF','FASTA','Regional_FASTA']:
            dest=out/region/mode
            dest.mkdir(parents=True)
            file=root/region/f'CisTrace_{region}_{mode}'
            with zipfile.ZipFile(f'{file}_screen.zip') as z:
                if set(z.namelist())!={'run.json','motifs.tsv','words.tsv','sites.tsv','exclusions.tsv','elements.tsv','records.tsv'}:
                    raise ValueError('Unexpected archive contents')
                for n in z.namelist():
                    (dest/n).write_bytes(z.read(n))
            if mode!='Regional_FASTA':shutil.copyfile(f'{file}_locus.pptx',dest/(file.name+'_locus.pptx'))
            shutil.copyfile(f'{file}_intervals.bed',dest/'intervals.bed')
            run=json.loads((dest/'run.json').read_text())
            assert run['source']==region and run['settings']['mode']==mode.lower().split('_')[-1]
            records=read(dest/'records.tsv')
            assert run['retained']==len(records) and not run['unverified']
            s=run['stats']
            if mode=='VCF':
                both=[r for r in records if r['evidence']=='Both']
                stats.update(alt_alleles=s['total'],gene_body=s['reasons'].get('Gene body',0),
                  promoter_or_PLS=s['reasons'].get('Promoter or PLS',0),outside_masks=len(records),
                  snv_scored=s['scanned'],element_overlap=sum(bool(r['element_ids']) for r in records),
                  motif_change=sum(int(r['n_sites'])>0 for r in records),both=len(both))
                assert stats['gene_body']+stats['promoter_or_PLS']+len(records)==s['total']
                for r in both:
                    assert r['element_ids'] and len(r['ref'])==len(r['alt'])==1 and abs(float(r['top_delta_bits']))>=2
                    best.append({'region_label':region,'source':'GIAB_HG002_v4.2.1',**r})
            elif mode=='Regional_FASTA':
                info=s['split']
                stats.update(total_refseq_bases=info['keptBases']+info['maskedBases'],intergenic_bases=info['keptBases'],
                  intergenic_stretches=len(records),full_region_motif_sites=s['nSites'])
            else:
                stats.update(fasta_input=s['total'],fasta_retained=len(records),
                  control_windows=s['nBackground'],motif_sites=s['nSites'],profiles_present=len(read(dest/'motifs.tsv')),
                  canonical_6mers_present=len(read(dest/'words.tsv')))
                assert stats['fasta_retained']==stats['control_windows']
        summary.append(stats)
    assert len(best)==55 and len(set((x['chrom'],x['start1'],x['ref'],x['alt']) for x in best))==55
    write(out/'CisTrace_NCBI_candidates.tsv',best)
    write(out/'screen_summary.tsv',summary)
    print(len(best),'distinct HG002 alleles with both signals')
if __name__=='__main__':
    collect(Path(sys.argv[1]),Path(sys.argv[2]))

