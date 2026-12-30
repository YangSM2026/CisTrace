
'use strict';
const test=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs');
const e=require('../src/engine')(),pack=require('../reference/GRCh38.json'),sources=require('../examples/sources.json');
const common={profiles:fs.readFileSync('src/human.jaspar','utf8'),genes:{builtin:true,shards:pack.genes},elements:{builtin:true,shards:pack.elements,classes:pack.classes}};
for(const [locus,d] of Object.entries(sources.loci)){
  test(locus+' HG002 VCF and RefSeq comparison',async()=>{
    const read=n=>fs.readFileSync('examples/'+locus+'/'+n,'utf8');
    const f={...common,input:read('calls.vcf'),reference:read('reference.fa')};
    const seq=f.reference.split('\n').slice(1).join('').toUpperCase();
    assert.equal(seq.length,d.end1-d.start1+1);
    const variants=f.input.split('\n').filter(l=>l&&!l.startsWith('#')).map(l=>l.split('\t'));
    assert.equal(variants.length,d.sites);
    for(const a of variants)assert.equal(seq.slice(+a[1]-d.start1,+a[1]-d.start1+a[3].length),a[3]);
    const r=await e.run(f,{mode:'vcf'});
    assert.equal(r.info.noDNA,0);assert.ok(r.info.nElement>0);assert.ok(r.info.nGene>0);assert.equal(r.info.reasons['REF mismatch']||0,0);
    assert.equal(r.info.total,r.rows.length+r.info.discarded.length);assert.ok(r.rows.every(row=>row.verified));assert.ok(r.rows.length>0);
    assert.ok(r.tracks.genes.some(g=>g.name===locus));
    console.log(locus,'VCF',JSON.stringify([variants.length,r.info.total,r.rows.length,r.info.scanned,r.rows.filter(x=>x.overlaps.length).length,r.rows.filter(x=>x.hits.length).length,r.rows.filter(x=>x.evidence==='Both').length,r.info.reasons]));
  });
  test(locus+' NCBI windows, matched controls and BED',async()=>{
    const read=n=>fs.readFileSync('examples/'+locus+'/'+n,'utf8');
    const f={...common,input:read('sequences.fa'),controls:read('background.fa')};
    const seq=read('reference.fa').split('\n').slice(1).join('').toUpperCase();
    for(const v of [f.input,f.controls]){
      for(const record of v.split('>').filter(Boolean)){
        const [name,dna]=record.trim().split('\n');
        const [x,y]=name.split(':')[1].split('-').map(Number);
        assert.equal(dna,seq.slice(x-d.start1,y-d.start1+1));
      }
    }
    const r=await e.run(f,{mode:'fasta'});
    const b=await e.run({...common,input:read('regions.bed'),reference:read('reference.fa')},{mode:'bed'});
    assert.ok(r.rows.length>0);assert.ok(r.rows.every(a=>a.overlaps.some(x=>x.type==='dELS'&&/^EH38E/.test(x.id))));
    assert.equal(r.rows.length,d.controls);
    assert.deepEqual(b.rows.map(a=>a.hits),r.rows.map(a=>a.hits));
    const ctrl=await e.run({...common,input:f.controls},{mode:'fasta'});
    assert.equal(ctrl.rows.length,d.controls);assert.ok(ctrl.rows.every(a=>a.overlaps.length===0));
    assert.equal(r.info.total,d.queries);assert.equal(r.summary.nControl,d.controls);
    console.log(locus,'FASTA',JSON.stringify([r.info.total,r.rows.length,r.info.nSites,r.summary.motifs.length,r.summary.words.length,r.summary.queryGC,r.summary.controlGC]));
  });
}
test('reject RefSeq/assembly mismatches',async()=>{
 await assert.rejects(()=>e.run({input:'>NC_000018.9:1-4\nAACT',profiles:common.profiles},{mode:'fasta',unmasked:true}),/accession version/);
 await assert.rejects(()=>e.run({input:'>NC_000018.10:1-4\nAACT',profiles:common.profiles},{mode:'fasta',unmasked:true,build:'GRCh37'}),/assembly disagree/);
});


for(const [locus,d] of Object.entries(sources.loci)){
  test(locus+' full RefSeq interval mask subtraction and basewise verification',async()=>{
    const input=fs.readFileSync('examples/'+locus+'/reference.fa','utf8');
    const seq=input.split('\n').slice(1).join('').toUpperCase();
    const r=await e.run({...common,input},{mode:'fasta',splitFasta:true});
    // Independent per-base union using raw packed BED spans and PLS records.
    const zlib=require('node:zlib'),decode=s=>zlib.gunzipSync(Buffer.from(s,'base64'));
    const genes=decode(pack.genes[d.chrom]).toString().trim().split('\n');
    const start=d.start1-1,free=new Uint8Array(seq.length).fill(1);
    const mask=(s,e)=>{if(s<d.end1&&e>start)free.fill(0,Math.max(0,s-start),Math.min(e-start,seq.length))};
    for(const line of genes){
      const [,a,b,,,strand]=line.split('\t');
      const x=+a,y=+b;
      mask(x,y);
      if(strand==='+')mask(x-2000,x+501);
      else mask(y-501,y+2000);
    }
    const elements=decode(pack.elements[d.chrom]);
    let x=0;
    for(let i=0;i<elements.length;i+=10){
      x+=elements.readUInt32LE(i);
      if(pack.classes[elements[i+9]]==='PLS')mask(x,x+elements.readUInt16LE(i+4));
    }
    const bases=free.reduce((a,b)=>a+b,0);
    assert.equal(r.info.split.keptBases,bases);assert.equal(r.info.split.maskedBases,seq.length-bases);
    assert.equal(r.info.split.retainedInputs,1);
    for(const a of r.rows){
      assert.equal(a.source,1);assert.equal(a.seq,seq.slice(a.s-start,a.e-start));
      assert.ok(a.hits.every(h=>h.start>=a.s&&h.end<=a.e));
      for(let k=a.s;k<a.e;k++){assert.equal(free[k-start],1);free[k-start]=0}
    }
    assert.ok(!free.some(b=>b));
    console.log(locus,'whole RefSeq',JSON.stringify([seq.length,r.info.split.maskedBases,bases,r.rows.length,r.info.nSites]));
  });
}

