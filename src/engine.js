/* CisTrace 1.1.0 • human noncoding sequence screening. See METHODS.md. */
function createEngine() {
  'use strict';
  const DNA = 'ACGT', base = {A:0,C:1,G:2,T:3}, complement = {A:'T',C:'G',G:'C',T:'A',N:'N'};
  const rc = s => [...s].reverse().map(x => complement[x] || 'N').join('');
  const ncbi38={"NC_000001.11":"1","NC_000002.12":"2","NC_000003.12":"3","NC_000004.12":"4","NC_000005.10":"5","NC_000006.12":"6","NC_000007.14":"7","NC_000008.11":"8","NC_000009.12":"9","NC_000010.11":"10","NC_000011.10":"11","NC_000012.12":"12","NC_000013.11":"13","NC_000014.9":"14","NC_000015.10":"15","NC_000016.10":"16","NC_000017.11":"17","NC_000018.10":"18","NC_000019.10":"19","NC_000020.11":"20","NC_000021.9":"21","NC_000022.11":"22","NC_000023.11":"X","NC_000024.10":"Y"};
  const chrom = s => {
    const c=String(s).trim().replace(/^chr/i,'').replace(/^MT$/i,'M').replace(/^[xym]$/i,s=>s.toUpperCase());
    if(Object.hasOwn(ncbi38,c))return ncbi38[c];
    return c;
  };
  const coord = s => /^\d+$/.test(String(s)) && Number.isSafeInteger(+s) && +s <= 1e10;
  const unique = a => Array.from(new Set(a));
  function fail(message){ throw new Error(message); }
  function demand(ok,message){ if (!ok) fail(message); }
  const defaultSettings = {mode:'vcf',build:'GRCh38',up:2000,down:500,threshold:0.85,delta:2,k:6,unmasked:false,requirePass:false};
  const MAXRECORDS = 100000, MAXSEQ = 8000000, MAXSITES = 250000;
  function checkAccession(name,build){
    if(build==='Custom')return;
    if(Object.hasOwn(ncbi38,name)&&build!=='GRCh38')fail('NCBI accession and assembly disagree. This accession belongs to GRCh38.');
    if(build==='GRCh38'&&/^NC_0000(?:0[1-9]|1[0-9]|2[0-4])\.\d+$/.test(name)&&!Object.hasOwn(ncbi38,name))fail('NCBI chromosome accession version does not match GRCh38.');
  }
  function checkBuild(line,build,what){
    let h = String(line).toLowerCase();
    const id = /(?:grch38|hg38|b38\b)/.test(h) ? 'GRCh38' : /(?:grch37|hg19|b37\b)/.test(h) ? 'GRCh37' : /(?:chm13|hs1\b)/.test(h) ? 'CHM13' : '';
    if(id && build!=='Custom' && id!==build) fail(what+' declares '+id+'. Select the same assembly for all inputs.');
  }

  // Stream both ordinary gzip and concatenated BGZF members without loading an entire VCF.
  async function* bytes(file) {
    const head=new Uint8Array(await file.slice(0,18).arrayBuffer());
    if(head[0]!==31||head[1]!==139){yield* file.stream();return}
    demand(typeof DecompressionStream!=='undefined','This browser needs uncompressed files. Unzip the input first.');
    if(head[12]===66&&head[13]===67&&(head[3]&4)){
      let offset=0;
      while(offset<file.size){
        const part=new Uint8Array(await file.slice(offset,offset+4*1024*1024).arrayBuffer());
        let j=0;
        while(j+18<=part.length){
          demand(part[j+12]===66&&part[j+13]===67,'Invalid BGZF block. Decompress the file first.');
          const n=1+part[j+16]+256*part[j+17];
          demand(n>=26 && offset+j+n<=file.size,'Truncated BGZF data.');
          if(j+n>part.length)break;
          const chunk=new Blob([part.subarray(j,j+n)]);
          yield* chunk.stream().pipeThrough(new DecompressionStream('gzip'));
          j+=n;
        }
        demand(j>0,'Unreadable BGZF block.');
        offset+=j;
      }
    }else yield* file.stream().pipeThrough(new DecompressionStream('gzip'));
  }
  async function* lines(file) {
    if(typeof file==='string'){
      for(const s of file.split(/\r?\n/))yield s;
      return;
    }
    const decoder=new TextDecoder('utf-8',{fatal:true});let tail='';
    for await(const chunk of bytes(file)){
      const a=(tail+decoder.decode(chunk,{stream:true})).split('\n');
      tail=a.pop();
      for(const s of a)yield s.endsWith('\r')?s.slice(0,-1):s;
      demand(tail.length<64000000,'A single line exceeds 64 MB. Use wrapped FASTA or a smaller VCF.');
    }
    if(tail)yield tail+decoder.decode();
  }
  async function small(file){
    const a=[];let n=0;
    for await(const l of lines(file)){n+=l.length;demand(n<20000000,'Profile or FASTA index file too large.');a.push(l)}
    return a.join('\n');
  }
  function parsePFM(source){
    const profiles=[], used=new Set();
    for(const block of source.trim().split(/^>/m).filter(x=>x.trim())){
      const rows=block.trim().split(/\r?\n/).map(x=>x.trim()).filter(Boolean);
      const [id,name]=rows.shift().split(/\s+/);
      const counts={};
      for(const l of rows){
        const hit=l.match(/^([ACGT])\s*\[?\s*([\d.eE+\-\s]+)\s*\]?\s*$/i);
        demand(hit,'Use JASPAR count profiles with labeled A, C, G and T rows.');
        const c=hit[1].toUpperCase();
        demand(!counts[c],'Repeated nucleotide row in '+id);
        counts[c]=hit[2].trim().split(/\s+/).map(Number);
      }
      const n=counts.A?.length;
      demand(!used.has(id)&&n>=4&&n<=64&&Object.values(counts).length===4&&
        Object.values(counts).every(x=>x.length===n&&x.every(y=>Number.isFinite(y)&&y>=0)),'Invalid or duplicate matrix '+id);
      used.add(id);
      let lo=0,hi=0;const pwm=[];
      for(let i=0;i<n;i++){
        const vals=[...DNA].map(x=>counts[x][i]),total=vals.reduce((a,b)=>a+b,0);
        demand(total>0&&Number.isFinite(total),'Empty column in '+id);
        const weights=vals.map(v=>Math.log2(4*(v+0.5)/(total+2)));
        lo+=Math.min(...weights);hi+=Math.max(...weights);pwm.push(weights);
      }
      demand(hi>lo+1e-8,'Uninformative matrix '+id);
      const reverse=pwm.map((_,i)=>pwm[n-i-1].slice().reverse());
      profiles.push({id,name:name||id,n,lo,hi,pwm,reverse});
    }
    demand(profiles.length>0 && profiles.length<=1500,'Choose 1–1,500 JASPAR profiles.');
    return profiles;
  }
  function scan(seq,profiles,settings,change=null) {
    const b=new Int8Array(seq.length);for(let i=0;i<seq.length;i++) b[i]=base[seq[i]]??-1;
    const hits=[];
    for(const p of profiles){
      const n=p.n,stop=change?Math.min(change.at,seq.length-n):seq.length-n;
      const start=change?Math.max(0,change.at-n+1):0;
      const minScore=p.lo+settings.threshold*(p.hi-p.lo)-1e-10;
      for(const strand of ['+','-']){
        const matrix=strand==='+'?p.pwm:p.reverse;
        for(let i=start;i<=stop;i++){
          let score=0,valid=true;
          for(let j=0;j<n;j++){
            const x=b[i+j]; if(x===-1){valid=false;break} score+=matrix[j][x];
          }
          if(!valid)continue;
          const delta=change?matrix[change.at-i][base[change.alt]]-matrix[change.at-i][b[change.at]]:0;
          const alt=score+delta;
          if(Math.max(score,alt)<minScore||(change&&Math.abs(delta)<settings.delta-1e-10))continue;
          const direction=!change?'Match':score<minScore&&alt>=minScore?'Gain':alt<minScore&&score>=minScore?'Loss':delta>0?'Stronger':'Weaker';
          hits.push({id:p.id,name:p.name,i,n,strand,bits:score,altBits:change?alt:null,
            rel:(score-p.lo)/(p.hi-p.lo),altRel:change?(alt-p.lo)/(p.hi-p.lo):null,delta:change?delta:null,direction});
          demand(hits.length<=MAXSITES,'Too many motif hits. Use a smaller region or raise the thresholds.');
        }
      }
    }
    hits.sort((a,b)=>Math.abs(b.delta)-Math.abs(a.delta)||Math.max(b.rel,b.altRel)-Math.max(a.rel,a.altRel));
    return hits;
  }
  // Sorted half-open intervals. Prefix maxima also find long enclosing features.
  function index(items){
    const groups=new Map();
    for(const v of items){if(!groups.has(v.c))groups.set(v.c,[]);groups.get(v.c).push(v)}
    for(const group of groups.values()){
      group.sort((a,b)=>a.s-b.s||a.e-b.e);let m=-1;
      for(const a of group)m=a.mx=Math.max(m,a.e);
    }
    function query(c,start,end){
      const group=groups.get(c)||[];let l=0,h=group.length;
      while(l<h){let mid=(l+h)>>1;if(group[mid].s<end)l=mid+1;else h=mid}
      const found=[];
      while(l>0&&group[l-1].mx>start){const a=group[--l];if(a.e>start)found.push(a)}
      return found.reverse();
    }
    return {query,groups};
  }
  function promoter(g,settings){
    const t=g.strand==='+'?g.s:g.e-1;
    const a=g.strand==='+'?settings.up:settings.down, b=g.strand==='+'?settings.down:settings.up;
    return {c:g.c,s:Math.max(0,t-a),e:t+b+1,name:g.name,strand:g.strand};
  }
  function region(s){
    const r=s.match(/^([^:\s]+):([\d,]+)-([\d,]+)$/);
    if(!r)return null;
    const x=r[2].replaceAll(',',''),y=r[3].replaceAll(',','');
    demand(coord(x)&&coord(y)&&+x>=1&&+x<=+y,'Invalid 1-based FASTA range.');
    return {c:chrom(r[1]),s:+x-1,e:+y};
  }
  async function fasta(file,role,limit,build){
    const output=[],seen=new Set();let name,parts=[],length=0;
    function finish(){
      if(!name)return;
      const seq=parts.join('').toUpperCase();
      demand(seq && /^[ACGTNRYSWKMBDHV]+$/.test(seq),`${role} contains invalid DNA or an empty record.`);
      const coords=region(name);
      if(role==='Query'&&!coords&&Object.hasOwn(ncbi38,name))fail('A RefSeq sequence fragment needs accession:start-end in its FASTA header for location checking. Use an arbitrary record name for an unplaced query.');
      if(coords)demand(seq.length===coords.e-coords.s,`${role} header span differs from its sequence length at record ${output.length+1}.`);
      const loc=coords || (role==='Reference'?{c:chrom(name),s:0,e:seq.length}:{c:'',s:0,e:seq.length});
      output.push({...loc,name,seq:seq.replace(/[^ACGT]/g,'N')});
    }
    for await(const l of lines(file)){
      if(!l.trim() || l.startsWith(';'))continue;
      if(l[0]==='>'){
        finish();name=l.slice(1).trim().split(/\s+/)[0];parts=[];
        if(/GRCh|hg19|hg38/i.test(l))checkBuild(l,build,role);
        checkAccession(name.split(':')[0],build);
        demand(name&&!seen.has(name),`${role} needs unique, non-empty FASTA headers.`);seen.add(name);
        demand(seen.size<=MAXRECORDS*2,`${role} has too many sequences. Split the input.`);
      }else{
        demand(name,`${role} needs FASTA headers beginning with >.`);
        const seq=l.replace(/\s/g,'');length+=seq.length;parts.push(seq);
        demand(length<=limit,`${role} exceeds ${limit/1e6} Mb. Supply an uncompressed reference with its .fai index, or use smaller regions.`);
      }
    }
    finish();demand(output.length,`No ${role.toLowerCase()} sequences found.`);return output;
  }
  async function makeReference(file,fai,build){
    if(!file)return null;
    if(fai){
      demand(typeof file.slice==='function'&&typeof file!=='string','Choose the uncompressed reference FASTA file.');
      const header=new Uint8Array(await file.slice(0,1).arrayBuffer());
      demand(header[0]===62,'An indexed FASTA must be uncompressed and start with >.');
      const map=new Map();
      for(const line of (await small(fai)).trim().split('\n')){
        const [name,len,offset,bases,bytes]=line.trim().split(/\t/),c=chrom(name);
        checkAccession(name,build);
        demand(!map.has(c)&&[len,offset,bases,bytes].every(coord)&&+bases>0&&+bytes>=+bases&&+bytes-+bases<=2&&+len>0,'Invalid or ambiguous .fai index.');
        map.set(c,{len:+len,offset:+offset,bases:+bases,bytes:+bytes});
      }
      let cached=null;
      return async(c,s,e,extra)=>{
        const f=map.get(c);if(!f||e>f.len)return null;
        const low=Math.max(0,s-extra),high=Math.min(f.len,e+extra);
        if(!cached||cached.c!==c||low<cached.s||high>cached.e){
          const end=Math.min(f.len,Math.max(high,low+65536));
          const addr=i=>f.offset+Math.floor(i/f.bases)*f.bytes+i%f.bases;
          let seq=(await file.slice(addr(low),addr(end-1)+1).text()).replace(/[\n\r]/g,'').toUpperCase();
          demand(seq.length===end-low&&/^[ACGTNRYSWKMBDHV]+$/.test(seq),'FASTA and .fai disagree. Rebuild the index.');
          cached={c,s:low,e:end,seq:seq.replace(/[^ACGT]/g,'N')};
        }
        return {s:low,seq:cached.seq.slice(low-cached.s,high-cached.s)};
      };
    }
    const ref=index(await fasta(file,'Reference',80000000,build));
    return async(c,s,e,extra)=>{
      let choice=null;
      for(const t of ref.query(c,s,e)){
        if(t.s>s||t.e<e)continue;
        const low=Math.max(t.s,s-extra),high=Math.min(t.e,e+extra);
        const candidate={s:low,e:high,seq:t.seq.slice(low-t.s,high-t.s)};
        if(choice){
          const a=Math.max(choice.s,low),b=Math.min(choice.e,high);
          demand(choice.seq.slice(a-choice.s,b-choice.s)===candidate.seq.slice(a-low,b-low),'Overlapping reference tiles disagree.');
        }
        if(!choice||candidate.seq.length>choice.seq.length)choice=candidate;
      }
      return choice;
    }
  }


  // Each eligible alternate allele is a record. Sample names, genotypes and INFO are never returned.
  async function inputRecords(input,cfg,qc,progress){
    if(cfg.mode==='fasta'){
      const list=await fasta(input,'Query',MAXSEQ,cfg.build);
      for(const a of list)a.source=++qc.total;
      demand(list.length<=MAXRECORDS,'Split query FASTA into smaller sets.');
      return list;
    }
    const result=[],seen=new Set();
    let n=0,vcf=false,header=null,nSamples=0,table=false;
    for await(const raw of lines(input)){
      n++;
      if(n%100000===0)progress(`Reading records · ${n.toLocaleString('en-US')} lines`);
      if(!raw.trim()||/^(track |browser )/.test(raw))continue;
      if(/^##|^#(?!CHROM\b)/i.test(raw)){
        if(/^##(reference|assembly|genome-build|contig)/i.test(raw))checkBuild(raw,cfg.build,'Variant file');
        if(/^##fileformat=VCF/i.test(raw))vcf=true;
        continue;
      }
      let fields=raw.trim().split('\t');
      if(fields.length===1)fields=raw.trim().split(/\s+/);
      checkAccession(fields[0],cfg.build);
      if(cfg.mode==='bed'){
        if(raw.startsWith('#'))continue;
        const [a,x,y,name]=fields;
        demand(a&&coord(x)&&coord(y)&&+x<+y,`Invalid BED interval on line ${n}.`);
        qc.total++;
        const c=chrom(a),key=`${c}|${x}|${y}`;
        if(seen.has(key)){qc.reject('Duplicate interval',n);continue}
        seen.add(key); result.push({c,s:+x,e:+y,name:name||'',source:n});
      }else{
        if(/^#?(CHROM|CHR|CHROMOSOME)$/i.test(fields[0])&&/^(position|pos)$/i.test(fields[1])){
          header=fields.map(x=>x.toLowerCase().replace(/^#/,''));
          table=!(vcf||header[7]==='info');vcf=!table;
          demand(header.includes('ref')&&header.includes('alt'),'Expected REF and ALT columns.');
          if(vcf) nSamples=Math.max(0,fields.length-9);
          continue;
        }
        if(!header&&fields.length<8)fail('Use VCF or a tab-separated table with CHROM, POS, REF and ALT headers.');
        const val=(key,i)=>header?fields[header.indexOf(key)]:fields[i];
        const c=chrom(fields[0]),x=fields[1],ref=(val('ref',3)||'').toUpperCase(),alts=(val('alt',4)||'').toUpperCase().split(',');
        const filter=val('filter',6)||(table?'PASS':'.'),id=val('id',2);
        demand(c&&c!=='.'&&coord(x)&&+x>=1&&ref&&alts[0]&&(table||fields.length>=8),`Invalid variant on line ${n}.`);
        if(nSamples>0)demand(fields.length===9+nSamples,`Sample column count differs from the header on line ${n}.`);
        const gt=table?-1:(fields[8]||'').split(':').indexOf('GT');
        const samples=gt<0?[]:fields.slice(9).map(x=>(x.split(':')[gt]||'.').split(/[/|]/));
        if(samples.some(g=>g.some(k=>k!=='.'&&(!coord(k)||+k>alts.length))))fail('Invalid genotype allele index on line '+n+'.');
        for(let i=0;i<alts.length;i++){
          const alt=alts[i];qc.total++;
          if(!/^[ACGT]+$/.test(ref)||!/^[ACGT]+$/.test(alt)||ref===alt){
            qc.reject('Unsupported or non-variant allele',n);continue;
          }
          if(filter!=='PASS'&&(filter!=='.'||cfg.requirePass)){qc.reject('VCF filter',n);continue}
          const carriers=samples.length?samples.filter(g=>g.includes(String(i+1))).length:null;
          if(carriers===0){qc.reject('No called ALT carrier',n);continue}
          const key=[c,x,ref,alt].join('|');
          if(seen.has(key)){qc.reject('Duplicate allele',n);continue}
          seen.add(key);
          const s=+x-1;
          // Conservative VCF REF footprint, plus the right flank of an insertion.
          const e=s+ref.length+(alt.length>ref.length?1:0);
          result.push({c,s,e,name:id&&id!=='.'?id:'',ref,alt,filter,carriers,source:n});
        }
      }
      demand(result.length<=MAXRECORDS,'The interactive screen supports 100,000 distinct records. Use the region preparer or subset the file.');
    }
    demand(qc.total,'No input records. Check the selected format.');
    qc.sampleCount=nSamples;
    return result;
  }
  function feature(fields){
    const [a,x,y,d='',v='',f='',g='',h='']=fields;
    const known=/^(?:dELS|pELS|PLS|CTCF[- ]only|CA(?:-CTCF|-TF|-H3K4me3)?|TF|DNase-H3K4me3|enhancer|silencer|insulator|promoter(?:-like)?|(?:distal|proximal)[ _-]enhancer|CTCF|TF-only)(?:[,;].*)?$/i;
    const custom=fields.length>=5&&v!=='.'&&!/^\d+(?:\.\d+)?$/.test(v)&&!/^EH\d+E\d+/.test(v)&&!known.test(f)&&!known.test(fields[9]||'');
    const cls=([fields[9],f,v,d].find(z=>z&&known.test(z)) || (custom?v:'Region')).split(/[;,]/)[0];
    const type=/^PLS$|promoter/i.test(cls)?'Promoter':/^dELS$|distal/i.test(cls)?'dELS':/^pELS$|proximal/i.test(cls)?'pELS':/silencer/i.test(cls)?'Silencer':/ctcf/i.test(cls)?'CTCF':/enhancer/i.test(cls)?'Enhancer':/insulator/i.test(cls)?'Insulator':cls;
    const value=x=>x&&x!=='.'?x:'';
    return {c:chrom(a),s:+x,e:+y,id:value(/^EH38E[0-9]+$/.test(v)?v:d),type,cls,tissue:custom&&!['+','-','.'].includes(f)?value(f):'',link:custom?value(g):'',method:custom?value(h):''};
  }

  function unbase64(str){
    if(typeof Uint8Array.fromBase64==='function')return Uint8Array.fromBase64(str);
    const s=atob(str),b=new Uint8Array(s.length);
    for(let i=0;i<b.length;i++)b[i]=s.charCodeAt(i);
    return b;
  }
  async function* modelLines(file,scope){
    if(!file.builtin){yield*lines(file);return}
    for(const c of scope){
      if(!Object.hasOwn(file.shards,c))continue;
      yield*lines(new Blob([unbase64(file.shards[c])]));
    }
  }
  async function unpackTrack(file,scope,areas,prom,elements,progress){
    let n=0;
    for(const c of scope){
      if(!Object.hasOwn(file.shards,c))continue;
      progress('Reading ENCODE SCREEN · chr'+c);
      const fileBlob=new Blob([unbase64(file.shards[c])]);
      const chunks=[];for await(const a of bytes(fileBlob))chunks.push(a);
      const view=new DataView(await new Blob(chunks).arrayBuffer());
      demand(view.byteLength%10===0,'Invalid local SCREEN resource.');
      let x=0;
      for(let j=0;j<view.byteLength;j+=10){
        n++;x+=view.getUint32(j,true);
        const end=x+view.getUint16(j+4,true);
        if(!overlapsAny(areas,c,x,end))continue;
        const code=view.getUint32(j+6,true),cls=file.classes[code>>>24];
        const item=feature(['chr'+c,String(x),String(end),'EH38E'+String(code&0xffffff).padStart(7,'0'),cls]);
        if(item.type==='Promoter')prom.push({...item,name:item.id});else elements.push(item);
      }
    }
    return n;
  }


  async function annotations(files,cfg,records,progress){
    const genes=[],prom=[],elements=[],seen=new Set(),scope=new Set(records.map(r=>r.c).filter(Boolean));
    const padding=Math.max(500000,cfg.up,cfg.down);
    const areas=index(records.filter(r=>r.c).map(r=>({c:r.c,s:r.s-padding,e:r.e+padding})));
    const present=new Set(),geneNames=new Map();
    let nGene=0,nTx=0,nElement=0;
    if(files.genes){
      let n=0;
      for await(const line of modelLines(files.genes,scope)){
        n++;
        if(n%500000===0)progress(`Reading gene models · ${n.toLocaleString('en-US')} lines`);
        if(!line.trim()||/^(#|track |browser )/.test(line)){
          if(/^#{1,}.*(?:assembly|description|genome|GRCh|hg38|hg19)/i.test(line))checkBuild(line,cfg.build,'Gene annotation');
          continue;
        }
        const a=line.split('\t');
        const gtf=a.length===9&&!coord(a[2]);
        if(gtf&&a[2]!=='gene'&&a[2]!=='transcript'){demand(!coord(a[1]),'Malformed BED9 gene span at line '+n);continue}
        checkAccession(a[0],cfg.build);
        const c=chrom(a[0]),x=a[gtf?3:1],y=a[gtf?4:2],strand=a[gtf?6:5];
        const s=+x-(gtf?1:0),e=+y;
        demand(c&&coord(x)&&coord(y)&&s>=0&&e>s&&['+','-'].includes(strand),`Invalid gene model on line ${n}. Use GTF or full-span BED6 with + or − strand.`);
        const geneId=gtf?a[8].match(/\bgene_id\s+"([^"]+)"/)?.[1]:null;
        const geneName=gtf?a[8].match(/\bgene_name\s+"([^"]+)"/)?.[1]:null;
        if(geneId&&geneName)geneNames.set(geneId,geneName);
        const name=gtf?(geneName||geneNames.get(geneId)||geneId||'Gene'):a[3];
        if(gtf&&a[2]==='transcript')nTx++;else nGene++;
        if(!scope.has(c))continue;
        present.add(c);
        const key=[c,s,e,strand,name].join('|');if(seen.has(key))continue;seen.add(key);
        const gene={c,s,e,name,strand};genes.push(gene);prom.push(promoter(gene,cfg));
      }
      demand(files.genes.builtin||nGene+nTx>0,'The gene file contains no gene or transcript spans. Exon-only files cannot exclude introns.');
    }
    if(files.elements?.builtin){
      nElement=await unpackTrack(files.elements,scope,areas,prom,elements,progress);
    }else if(files.elements){
      let n=0;
      for await(const line of lines(files.elements)){
        n++;
        if(n%250000===0)progress(`Reading regulatory elements · ${n.toLocaleString('en-US')} lines`);
        if(!line.trim()||/^(#|track |browser )/.test(line)){
          if(line[0]==='#')checkBuild(line,cfg.build,'Element annotation');continue;
        }
        const a=line.split('\t'),c=chrom(a[0]);
        checkAccession(a[0],cfg.build);
        demand(c&&coord(a[1])&&coord(a[2])&&+a[1]<+a[2],`Invalid regulatory BED on line ${n}. Expected tab-separated, 0-based intervals.`);
        nElement++;
        if(!scope.has(c)||!overlapsAny(areas,c,+a[1],+a[2]))continue;
        const item=feature(a);
        if(item.type==='Promoter')prom.push({...item,name:item.id||'PLS'});
        else elements.push(item);
      }
      demand(nElement,'The regulatory track has no BED data.');
    }
    return {genes:index(genes),prom:index(prom),elements:index(elements),present,nGene,nTx,nElement};
  }
  function overlapsAny(ix,c,s,e){
    const a=ix.groups.get(c)||[];let lo=0,hi=a.length;
    while(lo<hi){const mid=(lo+hi)>>1;if(a[mid].s<e)lo=mid+1;else hi=mid}
    return lo>0&&a[lo-1].mx>s;
  }
  function nearestIndex(genes){
    const groups=new Map();
    for(const [c,group] of genes.groups){
      const arr=group.map(g=>({t:g.strand==='+'?g.s:g.e-1,name:g.name,strand:g.strand})).sort((a,b)=>a.t-b.t);
      groups.set(c,arr);
    }
    return r=>{
      const a=groups.get(r.c)||[];if(!a.length)return null;
      let i=0,h=a.length;while(i<h){const j=(i+h)>>1;if(a[j].t<r.s)i=j+1;else h=j}
      const distance=t=>t<r.s?r.s-t:t>=r.e?t-r.e+1:0;
      const pick=[a[i-1],a[i]].filter(Boolean).sort((x,y)=>distance(x.t)-distance(y.t))[0];
      return {...pick,distance:distance(pick.t)};
    };
  }


  // Each k-mer contributes at most once per record, across both strands.
  function words(seq,k,at=null){
    const ans=new Set();
    const first=at===null?0:Math.max(0,at-k+1),last=at===null?seq.length-k:Math.min(seq.length-k,at);
    for(let i=first;i<=last;i++){
      const kmer=seq.slice(i,i+k);if(kmer.includes('N'))continue;
      const rev=rc(kmer);ans.add(kmer<rev?kmer:rev);
    }
    return ans;
  }
  function tailTest(n1,n0){
    const lf=new Float64Array(n1+n0+1);
    for(let i=1;i<lf.length;i++)lf[i]=lf[i-1]+Math.log(i);
    const comb=(n,k)=>lf[n]-lf[n-k]-lf[k];
    const cache=new Map();
    return (x,y)=>{
      const key=x+','+y;if(cache.has(key))return cache.get(key);
      const m=x+y,top=Math.min(m,n1),den=comb(n1+n0,m);
      let p=0;
      for(let i=x;i<=top;i++)p+=Math.exp(comb(n1,i)+comb(n0,m-i)-den);
      p=Math.min(1,p);cache.set(key,p);return p;
    };
  }
  function adjust(a,m){
    const b=a.slice().sort((x,y)=>x.p-y.p);
    let last=1;
    for(let i=b.length-1;i>=0;i--)b[i].q=last=Math.min(last,b[i].p*m/(i+1));
    return b;
  }
  function patterns(rows,bg,cfg,profiles){
    const k=cfg.k,counts=new Map(),controls=new Map(),motifs=new Map(),elements=new Map();
    let callable=0,totalGC=0,totalBases=0,ctrlGC=0,ctrlBases=0,nControl=0;
    const add=(key,what)=>{
      if(!counts.has(key))counts.set(key,{word:key,query:0,gains:0,losses:0});
      const a=counts.get(key);a.query++;if(what)a[what]++;
    };
    const inc=(map,key,data)=>{if(!map.has(key))map.set(key,{...data,count:0});map.get(key).count++};
    for(const row of rows){
      const met=new Set();
      for(const h of row.hits){
        const key=h.id+'|'+h.direction;
        if(!met.has(key)){met.add(key);inc(motifs,key,{id:h.id,name:h.name,direction:h.direction})}
      }
      const markers=new Set();
      for(const el of row.overlaps){
        const key=[el.c,el.s,el.e,el.id,el.type].join('|');
        if(markers.has(key))continue;
        markers.add(key);inc(elements,key,{key,id:el.id,c:el.c,s:el.s,e:el.e,type:el.type});
      }
      if(!row.seq||row.status==='Indel / MNV')continue;
      const w=words(row.seq,k,row.at);
      if(!w.size)continue;
      callable++;
      if(cfg.mode==='vcf'){
        const alt=words(row.seq.slice(0,row.at)+row.alt+row.seq.slice(row.at+1),k,row.at);
        for(const v of w)if(!alt.has(v))add(v,'losses');
        for(const v of alt)if(!w.has(v))add(v,'gains');
      }else{
        totalGC+=row.seq.replace(/[^GC]/g,'').length;
        totalBases+=row.seq.replace(/N/g,'').length;
        for(const v of w)add(v);
      }
    }
    for(const control of bg){
      const set=words(control.seq,k);
      if(!set.size)continue;
      nControl++;ctrlGC+=control.seq.replace(/[^GC]/g,'').length;ctrlBases+=control.seq.replace(/N/g,'').length;
      for(const w of set)controls.set(w,(controls.get(w)||0)+1);
    }
    const w=[...counts.values()];
    const nTests=(4**k+(k%2===0?4**(k/2):0))/2;
    if(nControl&&callable){
      const test=tailTest(callable,nControl);
      for(const item of w){
        item.control=controls.get(item.word)||0;
        item.p=test(item.query,item.control);
        item.fold=item.control?item.query*nControl/(callable*item.control):null;
      }
      adjust(w,nTests);
    }
    const order=(a,b)=>b.count-a.count;
    const motifList=[...motifs.values()].sort(order);
    if(cfg.mode!=='vcf'){
      // Count once per sequence. A short record cannot serve as a negative for a longer motif.
      const maxWidth=Math.max(...profiles.map(p=>p.n));
      const eligible=()=>new Array(maxWidth+1).fill(0);
      const cases=eligible(),controlsByLength=eligible(),positive=new Map();
      const addLengths=(seq,hist)=>{
        let longest=0,run=0;
        for(let i=0;i<seq.length&&longest<maxWidth;i++){
          run=seq[i]==='N'?0:run+1;longest=Math.max(longest,run);
        }
        for(let i=1;i<=longest;i++)hist[i]++;
      };
      for(const r of rows)addLengths(r.seq,cases);
      let workload=0;
      for(const r of bg){
        workload+=r.seq.length*profiles.length;
        demand(workload<=280000000,'Background too large. Reduce the background or matrix panel.');
        addLengths(r.seq,controlsByLength);
        const found=new Set(scan(r.seq,profiles,cfg).map(h=>h.id));
        for(const id of found)positive.set(id,(positive.get(id)||0)+1);
      }
      const widths=new Map(profiles.map(p=>[p.id,p.n])),byLength=new Map();
      for(const m of motifList){
        const n=widths.get(m.id);m.eligible=cases[n];
        if(!bg.length)continue;
        m.control=positive.get(m.id)||0;m.nControl=controlsByLength[n];
        if(!m.nControl)continue;
        if(!byLength.has(n))byLength.set(n,tailTest(m.eligible,m.nControl));
        m.p=byLength.get(n)(m.count,m.control);
        m.fold=m.control?m.count*m.nControl/(m.control*m.eligible):null;
      }
      if(bg.length){
        adjust(motifList.filter(m=>m.p!==undefined),profiles.length);
        motifList.sort((a,b)=>(a.p??1)-(b.p??1)||order(a,b));
      }
    }
    return {motifs:motifList,elements:[...elements.values()].sort(order),
      words:w.sort((a,b)=>(a.p-b.p)||b.query-a.query||a.word.localeCompare(b.word)),
      callable,nControl,nTests,queryGC:totalBases?totalGC/totalBases:null,controlGC:ctrlBases?ctrlGC/ctrlBases:null,
      meanBases:totalBases&&callable?totalBases/callable:null,meanControl:ctrlBases&&nControl?ctrlBases/nControl:null};
  }
  function wordMatches(row,key){
    if(!row.seq||row.status==='Indel / MNV')return false;
    const k=key.length,ref=words(row.seq,k,row.at).has(key);
    if(row.at===null)return ref;
    return ref!==words(row.seq.slice(0,row.at)+row.alt+row.seq.slice(row.at+1),k,row.at).has(key);
  }
  // Subtract the union of all exclusions without ever joining nonadjacent DNA.
  function intergenicParts(input,ann,qc) {
    const parts=[],counts={maskedBases:0,keptBases:0,retainedInputs:0};
    for(const r of input){
      if(!r.c||!ann.present.has(r.c)){
        qc.reject(r.c?'No annotation for contig':'Missing genomic coordinates',r.source);
        continue;
      }
      let cursor=r.s;
      const before=parts.length;
      const masks=[...ann.genes.query(r.c,r.s,r.e),...ann.prom.query(r.c,r.s,r.e)];
      masks.sort((a,b)=>a.s-b.s||a.e-b.e);
      const keep=(s,e)=>{
        if(s>=e)return;
        demand(parts.length<MAXRECORDS,'Too many intergenic stretches. Use a smaller region.');
        parts.push({...r,s,e,seq:r.seq.slice(s-r.s,e-r.s)});
        counts.keptBases+=e-s;
      };
      for(const m of masks){
        keep(cursor,Math.min(m.s,r.e));
        counts.maskedBases+=Math.max(0,Math.min(m.e,r.e)-Math.max(cursor,m.s));
        cursor=Math.max(cursor,m.e);
        if(cursor>=r.e)break;
      }
      keep(cursor,r.e);
      if(parts.length===before)qc.reject('Fully masked',r.source);
      else counts.retainedInputs++;
    }
    return {parts,counts};
  }
  function validate(cfg){
    demand(['vcf','bed','fasta'].includes(cfg.mode),'Unrecognized input type.');
    demand(['GRCh38','GRCh37','Custom'].includes(cfg.build),'Choose a reference assembly.');
    for(const k of ['up','down'])demand(Number.isInteger(cfg[k])&&cfg[k]>=0&&cfg[k]<=100000,'Promoter lengths must be 0–100,000 bp.');
    demand(Number.isInteger(cfg.k)&&cfg.k>=4&&cfg.k<=8,'Use a k-mer length from 4 to 8.');
    demand(Number.isFinite(cfg.threshold)&&cfg.threshold>=0.5&&cfg.threshold<=1,'Set a relative score between 50% and 100%.');
    demand(Number.isFinite(cfg.delta)&&cfg.delta>=0.01&&cfg.delta<=50,'Use a positive minimum bit change up to 50.');
  }
  async function run(files,options={},progress=()=>{}){
    const cfg={...defaultSettings,...options};validate(cfg);
    if(cfg.splitFasta)demand(cfg.mode==='fasta'&&!cfg.unmasked,'Intergenic stretches require mapped FASTA and strict annotation.');
    demand(files.input,'Choose or paste query data.');
    demand(files.genes||cfg.unmasked,'A gene annotation is required for the intergenic filter. For a sequence-only search, select exploratory mode.');
    demand(files.profiles,'Choose a JASPAR profile set.');
    demand(!files.fai||files.reference,'Select the reference FASTA that belongs to this index.');
    demand(!files.controls||cfg.mode!=='vcf','Background sequences are for FASTA and BED screens.');
    demand(!files.controls||cfg.mode!=='bed'||files.reference,'Provide reference DNA for an interval background test.');
    for(const [role,file] of Object.entries(files))if(file?.name)checkBuild(file.name,cfg.build,role);
    progress('Reading input records');
    const discarded=[],reasons={},warnings=[];
    const qc={total:0,sampleCount:0,reasons,discarded,warnings,
      reject(reason,line){reasons[reason]=(reasons[reason]||0)+1;discarded.push({line,reason})}};
    const records=await inputRecords(files.input,cfg,qc,progress);
    const profiles=parsePFM(await small(files.profiles));
    const flank=Math.max(12,...profiles.map(p=>p.n-1));
    const source=await makeReference(files.reference,files.fai,cfg.build);
    const bg=files.controls?await fasta(files.controls,'Background',MAXSEQ,cfg.build):[];
    progress('Indexing gene spans and regulatory sites');
    const ann=await annotations(files,cfg,records,progress);
    const split=cfg.splitFasta?intergenicParts(records,ann,qc):null;
    if(split)warnings.push('Each contiguous unmasked stretch is one record. Pattern counts reflect these stretches. Adjacent stretches can be correlated and unequal in length.');
    const nearest=nearestIndex(ann.genes);
    if(files.genes&&!files.genes.builtin&&ann.nTx===0)warnings.push('Promoters were derived from the supplied spans only. Check that all alternative transcription starts were included.');
    if(!files.genes||!records.some(r=>r.c))warnings.push('No gene models supplied. Location relative to genes and promoters is unverified.');
    if(records.some(r=>!r.c))warnings.push('Unmapped sequences cannot be tested against genomic annotations. Their offsets start at base 1.');
    if(!files.elements||!records.some(r=>r.c))warnings.push('No regulatory BED supplied. Only sequence evidence can be assessed.');
    if(!files.reference&&cfg.mode!=='fasta')warnings.push('No reference FASTA. Motifs and allele consistency cannot be evaluated.');
    if(!files.reference&&!files.elements&&cfg.mode!=='fasta')warnings.push('Location filter only. Add a regulatory BED or reference FASTA to look for regulatory evidence.');
    const rows=[];let nSites=0,scanned=0,partial=0,noDNA=0,nonSNV=0,nBases=0,work=0,ambiguous=0;
    let processed=0;
    const isVariant=cfg.mode==='vcf';
    for(const r of (split?split.parts:records)){
      if(processed++%1000===0)progress(`Screening ${processed.toLocaleString('en-US')} / ${records.length.toLocaleString('en-US')}`);
      const verified=!!r.c&&ann.present.has(r.c);
      if(!verified&&!cfg.unmasked){qc.reject(r.c?'No annotation for contig':'Missing genomic coordinates',r.source);continue}
      if(verified&&overlapsAny(ann.genes,r.c,r.s,r.e)){qc.reject('Gene body',r.source);continue}
      if(r.c&&overlapsAny(ann.prom,r.c,r.s,r.e)){qc.reject('Promoter or PLS',r.source);continue}
      const snv=isVariant&&r.ref.length===1&&r.alt.length===1;
      let seq=r.seq||'',offset=r.s,at=null,status='Scanned',hits=[];
      if(source&&cfg.mode!=='fasta'){
        if(cfg.mode==='bed')demand(r.e-r.s<=MAXSEQ,'A single interval exceeds 8 Mb. Split the BED.');
        const ref=await source(r.c,r.s,isVariant?r.s+r.ref.length:r.e,snv?flank:0);
        if(ref){
          if(isVariant&&ref.seq.slice(r.s-ref.s,r.s-ref.s+r.ref.length)!==r.ref){qc.reject('REF mismatch',r.source);continue}
          if(!isVariant||snv){seq=ref.seq;offset=ref.s}
          if(snv){
            // Do not let a matched site or overlapping k-mer extend across an exclusion boundary.
            let left=offset,right=offset+seq.length;
            for(const ix of [ann.genes,ann.prom]){
              for(const mask of ix.query(r.c,left,right)){
                if(mask.e<=r.s)left=Math.max(left,mask.e);
                if(mask.s>=r.e)right=Math.min(right,mask.s);
              }
            }
            seq=seq.slice(left-offset,right-offset);offset=left;at=r.s-offset;
          }
        }
      }
      if(isVariant&&!snv){status='Indel / MNV';nonSNV++}
      else if(!seq){status=source?'No coverage':'No FASTA';noDNA++}
      else{
        nBases+=seq.length;
        work+=profiles.length*(snv?flank+1:seq.length);
        demand(nBases<=MAXSEQ&&work<=280000000,'Sequence workload too large for the interactive screen. Use smaller batches.');
        const minN=Math.min(...profiles.map(p=>p.n));
        const callable=snv?seq.slice(0,at+1).split('N').pop().length+seq.slice(at+1).split('N')[0].length>=minN:
          seq.split('N').some(part=>part.length>=minN);
        if(!callable){status='No valid window';ambiguous++}
        else{
          if(snv&&(at<flank||seq.length-at-1<flank)||seq.includes('N')){partial++;status='Partial'}
          scanned++;hits=scan(seq,profiles,cfg,snv?{at,alt:r.alt}:null);
          nSites+=hits.length;demand(nSites<=MAXSITES,'Over 250,000 sites. Select fewer profiles or raise the score threshold.');
        }
      }
      const overlaps=r.c?ann.elements.query(r.c,r.s,r.e):[];
      for(const h of hits){
        h.start=offset+h.i;h.end=h.start+h.n;
        h.within=overlaps.filter(el=>el.s<h.end&&el.e>h.start).map(el=>el.id||el.type);
      }
      const evidence=overlaps.length&&hits.length?(hits.some(h=>h.within.length)?'Both':'Separate sites'):overlaps.length?'Track only':hits.length?'Motif only':'No signal';
      rows.push({...r,seq,offset,at,status,verified,hits,overlaps,nearest:verified?nearest(r):null,evidence,idx:rows.length});
    }
    if(discarded.length&&reasons['REF mismatch'])warnings.push('REF mismatches were excluded. Verify the assembly and reference FASTA.');
    if(!rows.length)warnings.push('No retained records. Check exclusions and coordinate conventions in the run log.');
    if(partial)warnings.push('Some sequence windows were incomplete. Only fully called A/C/G/T windows were scored.');
    if(nonSNV)warnings.push('Indels and multi-base substitutions use interval evidence only. No motif change was inferred.');
    if(noDNA&&source)warnings.push('Some retained records have no matching reference tile. Their motif status is unknown.');
    if(files.elements&&records.some(r=>r.c)&&!rows.some(r=>r.overlaps.length))warnings.push('No overlap with the supplied regulatory track. Check contig names and assembly.');
    if(ambiguous)warnings.push('Some sequences are too short or ambiguous for all profiles.');
    if(isVariant&&records.some(r=>r.filter==='.'))warnings.push('FILTER "." means no filter status. Those records were accepted by the current setting.');
    progress('Counting recurring patterns');
    const summary=patterns(rows,bg,cfg,profiles);
    if(bg.length){
      warnings.push('Controls are treated as independent, preselected sequences. Check length, GC, mappability and non-overlap before interpreting enrichment.');
      if(bg.length>summary.nControl)warnings.push('Background records with no callable k-mer were omitted.');
      const total=bg.length+rows.length;
      if(new Set([...bg,...rows].map(a=>a.seq)).size<total)warnings.push('Repeated sequences detected. Fisher tests may be anticonservative.');
    }
    const info={total:qc.total,sampleCount:qc.sampleCount,reasons,discarded,warnings,scanned,partial,noDNA,nonSNV,ambiguous,nSites,
      nGene:ann.nGene,nTx:ann.nTx,nElement:ann.nElement,nBases,profiles:profiles.map(p=>[p.id,p.name,p.n]),nBackground:bg.length};
    if(split)info.split=split.counts;
    // Only keep nearby annotation features for the locus view.
    const near=index(rows.filter(r=>r.c).map(r=>({c:r.c,s:r.s-500000,e:r.e+500000})));
    function subset(ix){
      const out=[];
      for(const [c,items] of ix.groups){
        const last=new Set();
        for(const v of items){
          const k=[v.s,v.e,v.name,v.id,v.type,v.tissue].join('|');
          if(last.has(k)||!overlapsAny(near,c,v.s,v.e))continue;
          last.add(k);out.push(v);
        }
      }
      return out;
    }
    return {config:cfg,rows,summary,info,tracks:{genes:subset(ann.genes),prom:subset(ann.prom),elements:subset(ann.elements)}};
  }
  return {run,parsePFM,scan,index,lines,rc,words,wordMatches,adjust,tailTest,makeReference,defaultSettings,feature,promoter};

}
if (typeof module!=='undefined') module.exports = createEngine;
