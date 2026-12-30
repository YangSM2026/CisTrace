
'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs'),zlib=require('node:zlib');
const e=require('../src/engine')();
const profiles=fs.readFileSync('src/human.jaspar','utf8');
const ex=name=>fs.readFileSync('tests/fixtures/'+name,'utf8');
const files={profiles,genes:ex('genes.bed'),elements:ex('elements.bed')};
const demo=()=>e.run({...files,input:ex('calls.vcf'),reference:ex('reference.fa')},{mode:'vcf',build:'Custom'});
const fallback={mode:'fasta',unmasked:true};
const fake='>t test\nA [10 10 0 0]\nC [0 0 10 10]\nG [0 0 0 0]\nT [0 0 0 0]';
const vcf='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOne\tTwo\n';
const call=(pos,ref,alt,one='0/1',two='0/0',filter='PASS')=>['chr1',pos,'.',ref,alt,'99',filter,'.','GT',one,two].join('\t')+'\n';
const bedrun=(input,extra={},options={})=>e.run({profiles,input,genes:'chr1\t100\t200\tA\t0\t+\nchr1\t400\t500\tB\t0\t-',...extra},{mode:'bed',up:10,down:5,...options});
const approx=(x,y)=>assert.ok(Math.abs(x-y)<1e-9,`${x} differs from ${y}`);
test('32 distinct named human profiles, pinned counts',()=>{
 const panel=e.parsePFM(profiles);
 assert.equal(panel.length,32);assert.equal(new Set(panel.map(p=>p.id)).size,32);
 assert.deepEqual(panel.filter(p=>['POU1F1','NR5A1','CTCF'].includes(p.name)).map(p=>p.n),[19,11,14]);
 approx(panel.find(p=>p.name==='CTCF').pwm[0][0],Math.log2(4*87.5/915));
});
test('malformed and uninformative profiles fail closed',()=>{
 assert.throws(()=>e.parsePFM(fake+'\n'+fake),/duplicate/);assert.throws(()=>e.parsePFM(fake.replace('10 10','-1 10')),/Invalid/);
 assert.throws(()=>e.parsePFM(fake.replaceAll('10','0')),/Empty/);
});
test('both strands and analytic log odds',()=>{
 const x=e.scan('AACCNggtt'.toUpperCase(),e.parsePFM(fake),{threshold:.99});
 assert.deepEqual(x.map(y=>[y.i,y.strand]),[[0,'+'],[5,'-']]);approx(x[0].bits,4*Math.log2(3.5));approx(x[0].rel,1);
});
test('SNV score delta and same-window gain, loss and reverse strand',()=>{
 const scan=(s,at,alt)=>e.scan(s,e.parsePFM(fake),{threshold:.99,delta:2},{at,alt})[0];
 const a=scan('AACC',1,'G'),b=scan('AGCC',1,'A'),c=scan('GGTT',2,'C');
 assert.equal(a.direction,'Loss');assert.equal(b.direction,'Gain');assert.equal(c.strand,'-');
 approx(a.delta,-Math.log2(21));approx(a.delta,c.delta);approx(a.delta,-b.delta);
 assert.equal(e.scan('AACCNNNT',e.parsePFM(fake),{threshold:.99,delta:1},{at:7,alt:'C'}).length,0);
});
test('half-open boundaries and strand-aware TSS windows',async()=>{
 const coords=[89,90,99,100,199,200,399,400,499,500,509,510];
 const x=await bedrun(coords.map(i=>`1\t${i}\t${i+1}`).join('\n'));
 assert.deepEqual(x.rows.map(t=>t.s),[89,200,399,510]);
 assert.equal(x.info.reasons['Gene body'],4);assert.equal(x.info.reasons['Promoter or PLS'],4);
 assert.equal(x.rows[0].nearest.distance,11);assert.equal(x.rows[3].nearest.distance,11);
});
test('GENCODE GTF gene and transcript spans, intron, and exon-only rejection',async()=>{
 const genes=['1\ts\tgene\t101\t500\t.\t+\t.\tgene_id "A"; gene_name "TEST";','1\ts\ttranscript\t300\t450\t.\t+\t.\tgene_id "A";','1\ts\texon\t401\t450\t.\t+\t.\tgene_id "A";'].join('\n');
 const x=await bedrun('1\t99\t100\n1\t100\t101\n1\t235\t237\n1\t500\t501',{genes},{up:0,down:0});
 assert.deepEqual(x.rows.map(r=>r.s),[99,500]);assert.equal(x.rows[1].nearest.name,'TEST');assert.equal(x.info.nTx,1);
 await assert.rejects(()=>bedrun('1\t2\t3',{genes:genes.split('\n')[2]}),/no gene or transcript/);
});
test('exclude entire interval at mask edge and detect missing contigs',async()=>{
 const x=await bedrun('1\t11\t91\n1\t0\t90\nX\t20\t30');assert.equal(x.rows.length,1);assert.equal(x.info.reasons['No annotation for contig'],1);
 const z=await bedrun('X\t20\t30',{}, {unmasked:true});assert.equal(z.rows[0].verified,false);
});
test('nested interval queries agree with a brute force oracle',()=>{
 const a=Array.from({length:500},(_,i)=>({c:'1',s:i*11%351,e:i*11%351+i*19%30+1,id:i}));a.push({c:'1',s:0,e:600,id:500});
 const ix=e.index(a);
 for(let i=0;i<415;i++){const test=x=>x.map(t=>t.id).sort();assert.deepEqual(test(ix.query('1',i,i+4)),test(a.filter(r=>r.s<i+4&&r.e>i)))}
});
test('SCREEN BED, UCSC class, PLS exclusion and supplied gene link',async()=>{
 const x=await bedrun('1\t1\t2\n1\t3\t4\n1\t6\t7\n1\t8\t9',{elements:'chr1\t1\t2\tEH38E01\tEH38E02\tdELS,CTCF-bound\n1\t3\t4\tPLS\n1\t6\t7\tel\tSilencer\tTissue\tSYN\tABC\n1\t8\t9\tEH38E05\t0\t.\t8\t9\t0,0,0\tCA-CTCF\t1'});
 assert.equal(x.rows.length,3);
 assert.deepEqual(x.rows.map(t=>t.overlaps[0].type),['dELS','Silencer','CTCF']);assert.equal(x.rows[1].overlaps[0].link,'SYN');assert.equal(x.rows[0].overlaps[0].link,'');
});
test('genotypes, phased multiallelic splitting, duplicate/filter exclusions and symbolic alleles',async()=>{
 const input=vcf+call(1,'A','C,G','1|2','0/2')+call(1,'A','G')+call(2,'A','G','0/0','./.')+call(3,'A','<DEL>')+call(4,'G','A','0/1','0/0','LowQual')+call(5,'G','T','0/1','0/0','.');
 const x=await e.run({input,profiles},{unmasked:true});
 assert.deepEqual(x.rows.map(r=>[r.alt,r.carriers]),[['C',1],['G',2],['T',1]]);assert.equal(x.info.total,7);assert.equal(x.info.discarded.length,4);assert.ok(!JSON.stringify(x).includes('"One"'));
 const y=await e.run({input,profiles},{unmasked:true,requirePass:true});assert.equal(y.rows.length,2);
});
test('reference positions, REF mismatch, no tile, insertion masking, no unsupported scoring',async()=>{
 const input=vcf+call(33,'A','C')+call(35,'T','C')+call(90,'A','C')+call(36,'C','CG')+call(99,'A','AG');
 const x=await e.run({profiles:fake,input,genes:'1\t99\t150\tTEST\t0\t+',reference:'>chr1:33-36\nAACC'},{up:0,down:0});
 assert.deepEqual(x.rows.map(r=>r.status),['Partial','No coverage','Indel / MNV']);
 assert.equal(x.rows[0].hits[0].start,32);assert.equal(x.rows[0].hits[0].direction,'Loss');assert.equal(x.info.reasons['REF mismatch'],1);assert.equal(x.info.reasons['Gene body'],1);
});
test('SNV sequence context cannot cross an excluded boundary',async()=>{
 const x=await e.run({profiles:fake,input:vcf+call(1,'A','C'),genes:'chr1\t3\t10\tG\t0\t+',reference:'>1\nAACC'},{up:0,down:0});
 assert.equal(x.rows[0].seq,'AAC');assert.equal(x.rows[0].hits.length,0);
});
test('mapped FASTA exact span, co-location and unverified plain names',async()=>{
 const x=await e.run({profiles:fake,input:'>chr1:1-8\naaccNNNN\n>sample\nTTTT',genes:'1\t200\t300\tX\t0\t+',elements:'chr1\t5\t7\tCRE\tdELS'},{...fallback,up:10});
 assert.equal(x.rows[0].evidence,'Separate sites');assert.equal(x.rows[1].verified,false);
 await assert.rejects(()=>e.run({profiles,input:'>chr1:1-4\nAA'},fallback),/span/);
 await assert.rejects(()=>e.run({profiles,input:'>one\nACGZ'},fallback),/invalid DNA/);
 await assert.rejects(()=>e.run({profiles,input:'>one\nAACC'},{mode:'fasta'}),/annotation/);
});
test('build conflict and ambiguous FASTA tiles rejected',async()=>{
 await assert.rejects(()=>e.run({input:'##reference=GRCh37\n'+vcf+call(12,'C','T'),profiles},{unmasked:true}),/GRCh37/);
 await assert.rejects(()=>e.run({input:vcf+call(3,'A','T'),profiles,reference:'>1:1-4\nAAAT\n>1:2-5\nCAAT'},{unmasked:true}),/disagree/);
});
test('plain, gzip, and multiblock BGZF',async()=>{
 const bgzf=s=>{
  const block=zlib.gzipSync(s);block[3]=4;const header=Buffer.from([6,0,66,67,2,0,0,0]);header.writeUInt16LE(block.length+7,6);
  return Buffer.concat([block.subarray(0,10),header,block.subarray(10)]);
 };
 const a='CHROM\tPOS\tREF\tALT\n',b='chr1\t11\tA\tT\n';
 for(const blob of [new Blob([a,b]),new Blob([zlib.gzipSync(a+b)]),new Blob([bgzf(a),bgzf(b),bgzf('')])]){
   const x=await e.run({input:blob,profiles},{unmasked:true});assert.equal(x.rows[0].alt,'T');assert.equal(x.rows[0].s,10);
 }
});
test('indexed FASTA spans CRLF lines and chromosome boundaries',async()=>{
 const f=new Blob(['>1\r\nACGT\r\nCATG\r\n>2\r\nAAAG\r\n']);
 const read=await e.makeReference(f,'1\t8\t4\t4\t6\n2\t4\t20\t4\t6','GRCh38');
 assert.deepEqual(await read('1',3,5,1),{s:2,seq:'GTCA'});assert.equal((await read('2',0,2,3)).seq,'AAAG');assert.equal(await read('2',0,8,0),null);
});
test('canonical words counted once per record and exact Fisher correction family',async()=>{
 const x=await e.run({profiles:fake,input:'>one\nAACCNAACC\n>two\nGGTT',controls:'>a\nAAAA\n>b\nTATA\n>c\nTTTT'},{...fallback,k:4});
 const w=x.summary.words[0];assert.equal(w.query,2);assert.equal(w.word,'AACC');assert.equal(w.control,0);approx(w.p,.1);assert.equal(w.q,1);assert.equal(x.summary.nTests,136);assert.equal(x.summary.motifs[0].count,2);
 const a=e.adjust([{p:.01},{p:.025},{p:.9}],3).map(x=>x.q);[.03,.0375,.9].forEach((n,i)=>approx(a[i],n));
});
test('VCF word changes span the SNV and link back to each allele',async()=>{
 const x=await e.run({profiles:fake,input:vcf+call(2,'A','G'),reference:'>chr1\nAACC'},{unmasked:true,k:4});
 assert.equal(x.summary.words.length,2);assert.equal(x.summary.words.find(w=>w.word==='AACC').losses,1);assert.ok(x.summary.words.every(w=>e.wordMatches(x.rows[0],w.word)));
});
test('isolated VCF fixture and exclusion accounting',async()=>{
 const x=await demo();assert.equal(x.rows.length,22);assert.equal(x.info.total,32);assert.equal(x.rows.filter(r=>r.overlaps.length).length,16);assert.equal(x.rows.filter(r=>r.hits.length).length,19);
 assert.ok(x.rows.every(r=>r.verified));assert.equal(x.info.total,x.rows.length+x.info.discarded.length);
});
test('BED and mapped FASTA agree when given identical DNA',async()=>{
 const a=await e.run({...files,input:ex('regions.bed'),reference:ex('sequences.fa')},{mode:'bed'});
 const b=await e.run({...files,input:ex('sequences.fa')},{mode:'fasta'});
 assert.equal(a.rows.length,22);assert.deepEqual(a.rows.map(r=>r.hits),b.rows.map(r=>r.hits));
});


test('FASTA profile enrichment excludes short sequences, pools both strands and corrects across all profiles',async()=>{
 const x=await e.run({profiles:fake+'\n>y other\nA [10 10 10 10]\nC [0 0 0 0]\nG [0 0 0 0]\nT [0 0 0 0]',input:'>one\nAACCNAACC\n>two\nGGTT\n>short\nAA',controls:'>a\nAAAA\n>b\nTATA\n>c\nTTTT\n>d\nN'},{...fallback,k:4,threshold:.99});
 const hit=x.summary.motifs[0];
 assert.equal(hit.count,2);assert.equal(hit.eligible,2);assert.equal(hit.control,0);assert.equal(hit.nControl,3);approx(hit.p,.1);approx(hit.q,.2);
});
test('canonical k-mer count family for odd k and missing background',async()=>{
 const x=await e.run({profiles:fake,input:'>s\nAACCAGCCA'},{...fallback,k:5});
 assert.equal(x.summary.nTests,512);assert.equal(x.summary.words[0].p,undefined);assert.equal(x.summary.motifs[0].p,undefined);
});

