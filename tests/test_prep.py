import gzip, unittest, tempfile, sys
from argparse import Namespace
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
from prepare_region import prepare,span


class RegionTests(unittest.TestCase):
    def test_extraction(self):
        with tempfile.TemporaryDirectory() as d:
            def put(name, body):
                p=Path(d)/name
                with gzip.open(p, "wt") as stream: stream.write(body)
                return p
            vcf=put('calls.vcf.gz','##reference=GRCh38.fa\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOriginalName\nchr1\t81\toriginal_id\tC\tG\t20\tPASS\tDP=10\tGT:DP\t0/1:10\n1\t105\t.\tT\tC\t30\tPASS\t.\tGT\t0/1\n')
            genes=put('genes.gtf.gz','1\ts\tgene\t1\t10\t.\t+\t.\tgene_name "AB";\nchr2\ts\tgene\t1\t10\t.\t+\t.\tgene_name "CD";\n')
            elements=put('ccre.bed.gz','chr1\t80\t90\tCRE1\tdELS\nchr2\t1\t10\tCRE2\tdELS\n')
            reference=put('ref.fa.gz','>chr1\n'+'A'*80+'\nC'+'T'*120+'\n>chr2\nCC\n')
            out=Path(d)/'region'
            cfg=Namespace(region='1:80-100',vcf=vcf,genes=genes,reference=reference,elements=elements,out=out)
            meta=prepare(cfg)
            self.assertEqual(meta['counts']['vcf_rows'],1)
            self.assertEqual((out/'genes.bed').read_text(),'1\t0\t10\tAB\t0\t+\n')
            self.assertEqual(meta['counts']['nearby_elements'],1)
            f=(out/'calls.vcf').read_text()
            self.assertIn('0/1',f)
            self.assertNotIn('OriginalName',f)
            self.assertNotIn('original_id',f)
            self.assertNotIn('DP',f)
            ref=(out/'reference.fa').read_text().splitlines()
            self.assertEqual(ref[0],'>chr1:16-164')
            self.assertEqual(''.join(ref[1:])[81-16],'C')
            with self.assertRaises(ValueError):prepare(cfg)

    def test_coordinate_validation(self):
        self.assertEqual(span("NC_000011.10:1,001-1,250"),("11",1000,1250))
        self.assertEqual(span("chr11:1,001-1,250"),('11',1000,1250))
        with self.assertRaises(ValueError):span("chr11:0-12")


if __name__=="__main__":
    unittest.main()
