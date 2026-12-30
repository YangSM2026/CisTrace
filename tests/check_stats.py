"""Independent check on both families, including unobserved profiles/words as P=1."""
import sys, csv, zipfile,io
from pathlib import Path
from scipy.stats import fisher_exact, false_discovery_control
region=sys.argv[2] if len(sys.argv)>2 else 'MC4R'
with zipfile.ZipFile(Path(sys.argv[1])/f'CisTrace_{region}_FASTA_screen.zip') as z:
    for name,total in [('motifs',32),('words',2080)]:
        rows=list(csv.DictReader(io.StringIO(z.read(name+'.tsv').decode()),delimiter='\t'))
        p=[]
        for r in rows:
            names = ['records','eligible','background_present','background_eligible'] if name=='motifs' else ['query_present','query_callable','background_present','background_callable']
            a,b,c,d=[int(r[k]) for k in names]
            p.append(fisher_exact([[a,b-a],[c,d-c]],alternative='greater').pvalue)
        q=false_discovery_control(p+[1.]*(total-len(p)),method='bh')[:len(p)]
        err=max(abs(x-float(r['fisher_p'])) for r,x in zip(rows,p))
        adj=max(abs(x-float(r['bh_p'])) for r,x in zip(rows,q))
        assert err<1e-10 and adj<1e-10
        print(name, len(rows),'observed, max absolute P difference',err,'max BH difference',adj)

