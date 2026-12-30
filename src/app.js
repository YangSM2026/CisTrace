
'use strict';
const engine=createEngine(),$=id=>document.getElementById(id),all=(s)=>Array.from(document.querySelectorAll(s));
const glyphs={
 scan:'M9 3H5a2 2 0 0 0-2 2v4m12-6h4a2 2 0 0 1 2 2v4M3 15v4a2 2 0 0 0 2 2h4m12-6v4a2 2 0 0 1-2 2h-4M3 12h18M8 8v8m4-10v12m4-10v8',
 pattern:'M3 7v10m5-14v18m5-12v6m5-10v14m4-10v6',
 list:'M8 4h11a2 2 0 0 1 2 2v12a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2V6a2 2 0 0 1 2-2h3M7 9h.1m4 0h6M7 14h.1m4 0h6',
 lock:'M5 10h14v11H5zM8 10V7a4 4 0 0 1 8 0v3m-4 5v2',help:'M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0M9.3 9a2.7 2.7 0 1 1 4.1 2.4Q12 12.2 12 14m0 3h.01',
 flask:'M9 3h6m-5 0v7L3.8 19a1.4 1.4 0 0 0 1.3 2h13.8a1.4 1.4 0 0 0 1.3-2L14 10V3M8 14h8',
 plus:'M5 12h14M12 5v14',minus:'M5 12h14',download:'M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5',upload:'M12 16V4m-5 5 5-5 5 5M4 16v4h16v-4',
 down:'m6 9 6 6 6-6',prev:'m15 6-6 6 6 6',next:'m9 6 6 6-6 6',x:'m6 6 12 12M6 18 18 6',
 filter:'M3 7h4m4 0h10M3 17h10m4 0h4M7 5h4v4H7zm6 10h4v4h-4z',
 search:'M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0m-2 5 6 6',
 variant:'M3 7h3m4 0h1m4 0h6M3 12h8m4 0h6M3 17h3m4 0h6m4 0h1M6 5v4m4-4v4m5 1v4m-4-4v4m5 1v4m4-4v4',
 dna:'M4 3c0 11 16 7 16 18M20 3C20 14 4 10 4 21M5 6h14m-5 3h3M7 15h6M5 18h14',
 region:'M3 7h6v4H3zm12 6h6v4h-6zM9 9h12M3 15h12M12 4v16',
 sort:'M8 4v16m-4-4 4 4 4-4m4 4V4m-4 4 4-4 4 4',file:'M5 3h9l5 5v13H5zM14 3v6h5M8 13h8m-8 4h6',
 layers:'m12 3 10 5-10 5L2 8zm-10 9 10 5 10-5M2 16l10 5 10-5',target:'M21 12a9 9 0 1 1-18 0 9 9 0 1 1 18 0m-5 0a4 4 0 1 1-8 0 4 4 0 1 1 8 0M12 1v4m0 14v4M1 12h4m14 0h4',
 fit:'M3 9V4h5m8 0h5v5M3 15v5h5m8 0h5v-5M7 12h10',
 check:'m4 13 5 5L20 6',slide:'M3 4h18v13H3zM12 17v4m-4 0h8M7 13v-2m5 2V8m5 5V6',
 copy:'M8 8h12v13H8zM15 5V3H3v12h2',refresh:'M20 9A8 8 0 1 0 19 17M20 4v5h-5'
};
const icon=i=>`<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="${glyphs[i]||glyphs.file}"/></svg>`;
all('[data-i]').forEach(e=>e.outerHTML=icon(e.dataset.i));
const esc=v=>String(v??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=x=>Number(x).toLocaleString('en-US'),pct=x=>x==null?'—':`${(100*x).toFixed(1)}%`,fixed=x=>x==null?'—':Number(x).toFixed(2);
const signed=x=>x==null?'—':(x>=0?'+':'−')+fixed(Math.abs(x)),sig=x=>x===undefined?'—':x===0?'<1e-300':x<.001?x.toExponential(2):x.toFixed(3);
const loc=r=>r.c?`chr${r.c}:${fmt(r.s+1)}${r.e-r.s>1&&!r.ref?'–'+fmt(r.e):''}`:r.name;
const cut=(s,n=24)=>s&&s.length>n?s.slice(0,n-1)+'…':s;
const alleles=r=>r.ref?`${cut(r.ref,9)} › ${cut(r.alt,9)}`:`${fmt(r.e-r.s)} bp`;
const color=t=>({__proto__:null,CA:'#536f90','CA-TF':'#9b6f4a','CA-H3K4me3':'#c28a18',TF:'#bb5288',dELS:'#0b9b85',pELS:'#528ae0',CTCF:'#8961cd',Silencer:'#e69836',Insulator:'#8961cd',Enhancer:'#0b9b85'}[t]||'#657f9b');
const className=t=>({__proto__:null,dELS:'Distal enhancer-like',pELS:'Proximal enhancer-like',CTCF:'CTCF',Silencer:'Silencer'}[t]||t);
const tag=(t,long=false)=>`<span class="tag" style="--c:${color(t)}" title="${esc(className(t))}"><i></i>${esc(long?className(t):cut(t,16))}</span>`;
const markColor=h=>!h?'#9baab9':h.delta===null?'#148e82':h.delta>0?'#088f7b':'#cf5970';
const sub=(...args)=>args.filter(Boolean).join('<span class="sep">·</span>');
const button=(cmd,i,title,disabled=false)=>`<button type="button" class="sq plain" title="${esc(title)}" aria-label="${esc(title)}" data-act="${cmd}" ${disabled?'disabled':''}>${icon(i)}</button>`;
const kv=a=>`<div class="kv">${a.map(([k,v])=>`<div>${k}</div><div>${v}</div>`).join('')}</div>`;
const empty=(a,b)=>`<div class="zero"><h3>${a}</h3>${b}</div>`;
const opt=(value,label)=>`<option value="${esc(value)}">${esc(label)}</option>`;
const uniq=a=>[...new Set(a)],pageSize=10;
let activeLocus='MC4R';
let data,visible=[],selection,view='screen',sortKey='priority',ascending=true,page=0,pat='motifs',patPage=0,focus=null,hitIndex=0,range,localTrack,worker,mode='vcf',timer;
const isV=()=>data.config.mode==='vcf',sel=()=>data.rows[selection],nameMode=m=>({vcf:'VCF',fasta:'FASTA',bed:'BED'})[m];
function toast(msg){clearTimeout(timer);$('toast').textContent=msg;$('toast').hidden=false;timer=setTimeout(()=>$('toast').hidden=true,3500)}
function setView(v){
  view=v;
  for(const n of ['screen','patterns','log'])$(n).hidden=n!==v;
  all('[data-view]').forEach(b=>{b.classList.toggle('current',b.dataset.view===v);b.setAttribute('aria-pressed',b.dataset.view===v)});
  $('title').textContent=v==='log'?'Run log':v==='patterns'?'Sequence patterns':data.config.unmasked?'Exploratory screen':'Intergenic screen';

  $('demo').hidden=!data.demo;
  if(data.demo)$('demo').innerHTML=icon('layers')+(isV()?'NCBI · GIAB HG002':'NCBI · RefSeq');
  $('subtitle').innerHTML=sub(data.demo?`<select id="locusPick" aria-label="NCBI region">${Object.keys(ncbiMeta.loci).map(k=>`<option value="${k}" ${data.demo===k?'selected':''}>${k} region</option>`).join('')}</select>`:'',
    nameMode(data.config.mode),esc(data.config.build),`${fmt(data.info.profiles.length)} ${data.custom?'custom':'JASPAR'} profiles`,
    data.demo?`<button class="link" data-act="swap">Switch to ${isV()?'FASTA':'VCF'}</button>`:'',
    data.demo&&!isV()?`<button class="link" data-act="regional">${data.config.splitFasta?'Use 101 bp windows':'Scan full region'}</button>`:'');
  if($('locusPick'))$('locusPick').onchange=e=>example(data.config.splitFasta?'regional':data.config.mode,e.target.value);

  const unverified=data.rows.filter(r=>!r.verified).length;
  const notices=[];
  if(data.info.split)notices.push('Scanned each remaining stretch separately after removing '+fmt(data.info.split.maskedBases)+' masked bases. Pattern counts refer to stretches.');
  else if(data.config.mode==='fasta'&&!data.rows.length&&(data.info.reasons['Gene body']||data.info.reasons['Promoter or PLS']))notices.push('For long regional DNA, choose Keep intergenic stretches in New screen.');
  if(data.info.reasons['Missing genomic coordinates']||data.info.reasons['No annotation for contig'])notices.push('Records without coordinates or matching gene annotations were excluded.');
  if(unverified)notices.push(`${fmt(unverified)} records have unverified gene or promoter context.`);
  if(data.info.reasons['REF mismatch'])notices.push(`${data.info.reasons['REF mismatch']} REF mismatches were excluded.`);
  if(data.info.noDNA&&data.hasRef)notices.push(`${fmt(data.info.noDNA)} records lack reference coverage.`);
  if(!data.info.nElement&&!data.info.scanned)notices.push('No regulatory track or scannable DNA. This run only filters locations.');
  $('message').innerHTML=notices.length&&v!=='log'?`<p class="note">${notices.join(' ')} <button class="link" data-view="log">Review run log</button></p>`:'';
  if(v==='patterns')renderPatterns();
  if(v==='log')renderLog();
}
function accept(result,meta){
  data=Object.assign(result,meta);
  localTrack={};for(const [k,a] of Object.entries(data.tracks)) localTrack[k]=engine.index(a);
  localTrack.records=engine.index(data.rows.filter(r=>r.c));
  selection=undefined;hitIndex=0;focus=null;page=patPage=0;pat='motifs';range=null;sortKey='priority';ascending=true;
  $('search').value='';$('filters').hidden=true;
  const {rows,info}=data;
  const m=[
    [isV()?'dna':'layers',info.total,isV()?'Input alleles':data.config.mode==='fasta'?'Input sequences':'Input intervals'],
    ['filter',rows.length,info.split?'Intergenic stretches':data.config.unmasked?'Retained records':'Intergenic records'],
    ['layers',info.nElement?rows.filter(x=>x.overlaps.length).length:null,'Regulatory overlaps'],
    ['pattern',info.scanned?rows.filter(x=>x.hits.length).length:null,isV()?'With motif changes':'With motif matches']
  ];
  $('stats').innerHTML=m.map(([i,n,label])=>`<div class="metric"><span class="meticon">${icon(i)}</span><div><div class="val">${n===null?'—':fmt(n)}</div><div class="metlabel">${label}</div></div></div>`).join('');
  const elems=uniq(rows.flatMap(r=>r.overlaps.map(e=>e.type))).sort();
  const dirs=uniq(rows.flatMap(r=>r.hits.map(h=>h.direction))).sort();
  const contigs=uniq(rows.map(r=>r.c||'Unmapped')).sort();
  const filter=(id,label,a)=>`<select id="${id}" aria-label="${label}">${opt('',label)}${a.map(x=>opt(x,x)).join('')}</select>`;
  $('filters').innerHTML=filter('evid','All evidence',['Both','Separate sites','Motif only','Track only','No signal'])+filter('types','All elements',elems)+(isV()?filter('dirs','All changes',dirs):'')+(contigs.length>1?filter('ctg','All contigs',contigs):'')+`<button class="link" data-act="reset">Reset</button>`;
  all('#filters select').forEach(s=>s.onchange=()=>update(true));
  update(true);setView('screen');window.scrollTo(0,0);
}
function sortVal(r,k){
  const h=r.hits[0];
  if(k==='priority')return ['Both','Separate sites','Motif only','Track only','No signal'].indexOf(r.evidence);
  if(k==='locus')return (r.c||r.name)+'~'+String(r.s).padStart(12,'0');
  if(k==='element')return r.overlaps[0]?.type||'~';
  if(k==='motif')return h?.name||'~';
  if(k==='effect')return h?.direction||'~';
  if(k==='score')return h?(isV()?Math.abs(h.delta):h.rel):-1;
  if(k==='size')return isV()?r.ref+r.alt:r.e-r.s;
}
function update(reset=false){
  const q=$('search').value.trim().toLowerCase(),get=id=>$(id)?.value||'';
  const evidence=get('evid'),type=get('types'),dir=get('dirs'),c=get('ctg');
  visible=data.rows.filter(r=>{
    if(evidence&&r.evidence!==evidence||type&&!r.overlaps.some(x=>x.type===type)||dir&&!r.hits.some(x=>x.direction===dir)||c&&(r.c||'Unmapped')!==c)return false;
    if(focus){
      if(focus.kind==='words'&&!engine.wordMatches(r,focus.item.word))return false;
      if(focus.kind==='motifs'&&!r.hits.some(h=>h.id===focus.item.id&&h.direction===focus.item.direction))return false;
      if(focus.kind==='elements'&&!r.overlaps.some(a=>[a.c,a.s,a.e,a.id,a.type].join('|')===focus.item.key))return false;
    }
    return !q||[r.name,loc(r),loc(r).replaceAll(',',''),r.ref,r.alt,r.nearest?.name,r.status,...r.hits.map(h=>h.name+' '+h.id+' '+h.direction),...r.overlaps.map(a=>a.type+' '+a.id+' '+a.link+' '+a.tissue)].join(' ').toLowerCase().includes(q);
  });
  visible.sort((a,b)=>{
    const x=sortVal(a,sortKey),y=sortVal(b,sortKey);
    const d=typeof x==='number'?x-y:x.localeCompare(y,undefined,{numeric:true});
    return (ascending?1:-1)*d||(sortKey==='priority'?sortVal(b,'score')-sortVal(a,'score'):0)||a.idx-b.idx;
  });
  const n=[evidence,type,dir,c].filter(Boolean).length;
  $('filtersBtn').innerHTML=icon('filter')+'Filters'+(n?' ('+n+')':'');$('filtersBtn').classList.toggle('on',n>0||!$('filters').hidden);
  $('focusFilter').innerHTML=focus?`<button class="on" data-act="clearFocus">${esc(focus.label)} ${icon('x')}</button>`:'';
  if(reset||!visible.includes(sel())){page=0;selection=visible[0]?.idx;hitIndex=focusHit(sel());range=null}
  renderAll();
}
function focusHit(r){
  if(!r)return 0;
  if(focus?.kind==='motifs')return Math.max(0,r.hits.findIndex(h=>h.id===focus.item.id&&h.direction===focus.item.direction));
  if($('dirs')?.value)return Math.max(0,r.hits.findIndex(h=>h.direction===$('dirs').value));
  return 0;
}
function resetAll(){focus=null;$('search').value='';all('#filters select').forEach(s=>s.value='')}
function renderAll(){renderTable();renderDetails();renderLocus()}
function choose(idx,scroll=false){
  const target=data.rows[idx];if(!target)return;
  if(!visible.includes(target)){resetAll();update(true)}
  selection=idx;page=Math.floor(visible.indexOf(target)/pageSize);
  if(!range||range.c!==target.c||!target.c||target.s<range.s||target.e>range.e)range=null;
  hitIndex=focusHit(target);renderAll();
  if(scroll&&innerWidth<=965)$('details').scrollIntoView({block:'nearest'});
}
function pager(p,len,prefix='',size=pageSize){
  return `<div class="paginator"><span>${fmt(1+p*size)}–${fmt(Math.min((p+1)*size,len))} of ${fmt(len)}</span><div class="actions">${button(prefix+'back','prev','Previous page',p===0)}<span>${p+1} / ${Math.ceil(len/size)}</span>${button(prefix+'next','next','Next page',(p+1)*size>=len)}</div></div>`;
}
function renderTable(){
  $('count').textContent=fmt(visible.length);
  if(!visible.length){$('results').innerHTML=data.rows.length?empty('No matching records',`<button class="link" data-act="reset">Reset search and filters</button>`):empty('No records retained','<button class="link" data-view="log">Inspect exclusions</button>');return}
  const v=isV(),headers=[['locus',v?'Locus':'Sequence'],['size',v?'Allele':'Length'],['element','Element'],['motif','Top motif'],...(v?[['effect','Change']]:[]),['score',v?'Δ bits':'Score']];
  const head=headers.map(([k,name])=>`<th class="${k==='score'?'right':''}"><button class="sort" title="${k==='score'&&v?'Sort by absolute change':'Sort by '+name}" data-sort="${k}">${name} ${sortKey===k?ascending?'↑':'↓':icon('sort')}</button></th>`).join('');
  const body=visible.slice(page*pageSize,page*pageSize+pageSize).map(r=>{
    const el=r.overlaps[0],h=r.hits[0],more=r.hits.length-1;
    return `<tr tabindex="0" data-row="${r.idx}" aria-selected="${r.idx===selection}" class="${r.idx===selection?'selected':''}">
    <td class="position" title="${esc(loc(r)+' '+r.name)}">${esc(cut(v?loc(r):r.c?'chr'+r.c+':'+fmt(r.s+1):r.name,22))}</td>
    <td class="mono">${esc(alleles(r))}</td><td>${el?tag(el.type)+(r.overlaps.length>1?` +${r.overlaps.length-1}`:''):'<span class="muted">—</span>'}</td>
    <td>${h?`<b>${esc(cut(h.name,18))}</b>${more?` <small class="muted">+${more}</small>`:''}`:`<span class="muted tiny">${r.status==='Scanned'?'—':esc(r.status)}</span>`}</td>
    ${v?`<td>${h?`<span class="pill bg ${h.delta>0?'pos':'neg'}">${h.direction}</span>`:'—'}</td>`:''}
    <td class="right number ${v&&h?h.delta>0?'pos':'neg':''}">${h?v?signed(h.delta):pct(h.rel):'—'}</td></tr>`;
  }).join('');
  $('results').innerHTML=`<div class="scroll"><table><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table></div>${pager(page,visible.length)}`;
}


function displaySeq(r,h){
  if(!r.seq)return '';
  const at=r.at,focus=at??(h?h.i+Math.floor(h.n/2):0);
  const a=Math.max(0,Math.min(r.seq.length-19,focus-9)),b=Math.min(r.seq.length,a+19);
  const str=(label,alt=false)=>`<div><span>${label}</span>`+[...r.seq.slice(a,b)].map((x,j)=>{
    const i=a+j,base=(i===at&&alt)?r.alt:x;
    return `<b class="base${base} ${h&&i>=h.i&&i<h.i+h.n?'hit':''} ${i===at?'snp':''}">${base}</b>`;
  }).join('')+'</div>';
  return `<div class="sequence">${str(isV()?'REF':'DNA')}${isV()?str('ALT',true):''}</div>`+
    `<div class="subtle">${r.c?'Forward strand':'Sequence'} · ${fmt(r.offset+a+1)}–${fmt(r.offset+b)}${h?' · Shading marks motif bases':''}</div>`;
}
function renderDetails(){
  const r=sel(),box=$('details');if(!r){box.innerHTML=empty('Record details','Select a record to inspect its evidence.');return}
  const v=isV(),h=r.hits[hitIndex],j=visible.indexOf(r);
  const chooser=r.hits.length>1?`<select id="whichHit" aria-label="Matching sites">${r.hits.map((x,i)=>`<option value="${i}" ${i===hitIndex?'selected':''}>${esc(x.name)} · ${x.strand} · ${fmt(x.start+1)} · ${v?signed(x.delta)+' bits':pct(x.rel)}</option>`).join('')}</select>`:'';
  const hits=h?`${chooser}<div class="spread" style="margin-top:10px"><strong>${esc(h.name)}</strong><span class="${v?h.delta>0?'pos':'neg':'pos'} number">${v?h.direction+' '+signed(h.delta)+' bits':pct(h.rel)+' match'}</span></div>
    <div class="subtle">${esc(h.id)} · ${h.strand} strand · ${fmt(h.start+1)}–${fmt(h.end)}</div>
    ${displaySeq(r,h)}
    ${kv(v?[['REF score',`${fixed(h.bits)} bits · ${pct(h.rel)}`],['ALT score',`${fixed(h.altBits)} bits · ${pct(h.altRel)}`]]:[['Motif score',fixed(h.bits)+' bits'],['Site overlaps',esc(h.within.join(', ')||'None recorded')]])}`:
    `<p class="subtle">${esc(({'No FASTA':'Add reference DNA to assess motifs.','No coverage':'Reference tiles do not cover this record.','Indel / MNV':'Only interval evidence is available for this allele.','No valid window':'Insufficient unambiguous bases for the panel.'})[r.status]||'No motif met the screening thresholds.')}</p>${displaySeq(r,null)}`;
  const overlap=r.overlaps.map(e=>`<div class="featureBox"><div class="spread">${tag(e.type,true)}<b>${esc(e.id)}</b></div><p>${esc(loc(e))}</p>
    ${e.tissue?`<div class="subtle">Tissue · ${esc(e.tissue)}</div>`:''}${e.link?`<div class="subtle">Supplied link · ${esc(e.link)} ${e.method?'('+esc(e.method)+')':''}</div>`:''}</div>`).join('');
  box.innerHTML=`<div class="detailTop"><h2>${v?'Variant':'Sequence'} details</h2><div class="inline">${button('prevRow','prev','Previous record',j===0)}${button('nextRow','next','Next record',j===visible.length-1)}</div></div>
  <div class="detailBody"><div class="spread"><strong class="position">${esc(loc(r))}</strong><span class="badge">${esc(alleles(r))}</span></div>
  <div class="sub">${sub(r.name&&r.c&&!r.name.startsWith('NC_')?esc(cut(r.name,24)):'',r.verified?'Intergenic':'Location unverified',r.carriers!=null?`${r.carriers} carrier${r.carriers===1?'':'s'}`:'',r.status==='Partial'?'Partial coverage':'')}</div>
  <div class="section"><div class="spread"><h3>${v?'Motif changes':'Motif matches'} <span class="pill">${r.hits.length}</span></h3>${h?`<button class="link" data-act="showPattern">Find similar</button>`:''}</div>${hits}</div>
  <div class="section"><h3>Regulatory evidence</h3>${overlap||`<p class="subtle">${data.info.nElement?'No overlapping element in this track.':'No regulatory track supplied.'}</p>`}
  ${r.nearest?kv([['Nearest TSS',esc(r.nearest.name)+' · '+fmt(r.nearest.distance)+' bp']])+'<p class="subtle">Proximity alone does not identify the target gene.</p>':''}</div>
  <div class="section spread"><button class="link" data-act="ppt">${icon('slide')} Editable PowerPoint</button>${h?`<button class="link" data-act="oneSite">Site TSV</button>`:''}</div></div>`;
  if($('whichHit'))$('whichHit').onchange=e=>{hitIndex=+e.target.value;renderDetails();renderLocus()};
}
function defaultRange(r){
  if(!r.c)return {s:0,e:r.e,c:'',anchor:r.idx};

  const d=Math.max(1,r.e-r.s),w=Math.min(500000,Math.max(20000,d*2));
  return {c:r.c,s:Math.max(0,r.s-Math.ceil((w-d)/2)),e:r.e+Math.ceil(Math.max(0,w-d)/2)};
}
function zoom(f){
  const r=sel();if(!r)return;
  if(!f)range=defaultRange(r);
  else{
    const full=r.c?500000:r.e;
    const size=Math.min(full,Math.max(10,Math.round((range.e-range.s)*f)));
    const h=r.hits[hitIndex],center=r.c?(r.s+r.e)/2:h?(h.start+h.end)/2:(range.s+range.e)/2;
    const s=Math.max(0,Math.min(full===r.e&&!r.c?full-size:Infinity,Math.floor(center-size/2)));
    range={s,e:s+size,c:r.c};
  }
  renderLocus();
}
function locusInfo(){
  const r=sel();if(!r)return null;
  if(!range)range=defaultRange(r);
  const {s,e,c}=range,w=e-s;
  const query=k=>localTrack[k].query(c,s,e);
  const uniqueFeatures=(arr)=>{
    const seen=new Set();
    return arr.filter(x=>{const id=[x.s,x.e,x.name,x.type].join('|');if(seen.has(id))return false;seen.add(id);return true});
  };
  const g=c?uniqueFeatures(query('genes')):[],p=c?uniqueFeatures(query('prom')):[],el=c?query('elements'):[];
  const markers=c?query('records').map(x=>({x:(x.s+x.e)/2,idx:x.idx,h:x.hits[0],label:loc(x)+' · '+alleles(x),selected:x===r})):
  r.hits.map((h,i)=>({x:(h.start+h.end)/2,site:i,h,label:h.name+' · '+fmt(h.start+1),selected:i===hitIndex})).filter(x=>x.x>=s&&x.x<e);
  const spot=((!c&&r.hits[hitIndex])?(r.hits[hitIndex].start+r.hits[hitIndex].end)/2:(r.s+r.e)/2);
  const pos=x=>Math.min(100,Math.max(0,(x-s)/w*100));
  return {r,g,p,el,markers,s,e,w,c,pos,spot,caption:(c?'chr'+c:cut(r.name,20))+' · '+fmt(s+1)+'–'+fmt(e)+' bp'};
}
function renderLocus(){
  const m=locusInfo(),box=$('locus');box.hidden=!m;if(!m)return;
  const {r,g,p,el,markers,s,e,w,c,pos,spot}=m;
  const nTick=Math.max(1,Math.min(w,7)-1),ticks=Array.from({length:nTick+1},(_,i)=>i/nTick);
  const grid=ticks.map((f,i)=>`<i class="grid" style="left:${f*100}%"></i>`).join('');
  const focus=`<i class="tint" style="left:${pos(spot)}%"></i><i class="hair" style="left:${pos(spot)}%"></i>`;
  const track=(label,items,cl='')=>`<div class="track ${cl}"><div class="tracklabel">${label}</div><div class="lane">${grid}${cl==='axis'?'':'<i class="mid"></i>'+focus}${items}</div></div>`;
  const ticksHtml=ticks.map((f,i)=>`<span class="tick ${i===0?'first':i===nTick?'last':''}" style="left:${f*100}%">${fmt(s+Math.max(1,Math.round(w*f)))}</span>`).join('');
  function block(item,cls=''){
    const width=pos(item.e)-pos(item.s);
    const title=(item.name||item.id||'')+' '+(item.type||'')+' · '+(item.c?loc(item):fmt(item.s+1)+'–'+fmt(item.e));
    return `<span class="block ${cls}" title="${esc(title)}" style="--c:${color(item.type)};left:${pos(item.s)}%;width:${width}%">${cls==='gene'&&width>=6?esc(item.name):''}</span>`;
  }
  const cats=uniq(el.map(x=>x.type)),legend=cats.slice(0,5).map(t=>`<span class="swatch"><i style="--c:${color(t)}"></i>${esc(cut(t,15))}</span>`).join('');
  // Bin dense marks for interactive performance. The active record always wins its bin.
  const keep=new Map();
  for(const t of markers){const bin=Math.floor(pos(t.x)*10);if(!keep.has(bin)||t.selected)keep.set(bin,t)}
  const marks=[...keep.values()].map(t=>{
    const h=t.h,height=h?isV()?Math.min(32,6+Math.abs(h.delta)*1.8):8+Math.round(23*h.rel):7;
    const label=esc(t.label+(h?' · '+h.name+' '+(isV()?signed(h.delta)+' bits':pct(h.rel)):''));
    return `<button class="marker ${t.selected?'active':''}" ${t.idx!=null?'data-mark="'+t.idx+'"':'data-site="'+t.site+'"'} title="${label}" aria-label="${label}" style="left:${pos(t.x)}%;--c:${markColor(h)};--height:${height}px"></button>`;
  }).join('');
  const limit=2500;
  let body=track('Position (bp)',ticksHtml,'axis');
  if(c){
    body+=track('Genes',p.slice(0,limit).map(x=>block(x,'prom')).join('')+g.slice(0,limit).sort((x,y)=>(y.e-y.s)-(x.e-x.s)).map(x=>block(x,'gene')).join(''));
    body+=track('Elements',el.slice(0,limit).map(x=>block(x)).join(''));
  }else body+=track('Sites',r.hits.filter(h=>h.start<e&&h.end>s).slice(0,limit).map(h=>block({s:h.start,e:h.end,name:h.name,type:'Match'})).join(''));
  body+=track(c?isV()?'Variants':'Regions':'Matches',marks,'marklane');
  const note=markers.length>keep.size?'Dense markers binned':Math.max(el.length,p.length,g.length)>limit?'Tracks limited to 2,500 features':'';
  box.innerHTML=`<div class="locusTop"><div class="inline"><h2>${c?'Locus view':'Sequence view'}</h2><span class="regioninfo mono">${esc(m.caption)}</span></div>
  <div class="inline"><div class="legend">${legend}${cats.length>5?' +'+(cats.length-5):''}</div>
  <div class="zoom">${button('out','minus','Zoom out',w>=(c?500000:r.e))}${button('in','plus','Zoom in',w<=10)}<button data-act="fit" title="Reset zoom">Reset</button>${button('ppt','slide','Export editable locus to PowerPoint')}</div></div></div>
  <div class="plotwrap"><div class="plot">${body}</div></div>
  <div class="plotfooter"><div class="legend">${isV()?'<span class="swatch"><i style="--c:#088f7b"></i>Higher score</span><span class="swatch"><i style="--c:#cf5970"></i>Lower score</span>':'<span class="swatch"><i style="--c:#148e82"></i>Motif match</span>'}${c?'<span class="swatch"><i style="--c:#9baab9"></i>No reported hit</span>':''}</div><span>${note|| (c?'Hatched regions mark promoters':'Offsets are relative to this sequence')} · ${fmt(markers.length)} ${c?'records':'sites'}</span></div>`;
}


function patternRows(kind,a,total){
  const v=isV(),s=data.summary,den=s.callable;
  const bar=(x,n)=>`<span class="numbar"><i style="width:${100*x/Math.max(1,n)}%"></i></span><b>${fmt(x)}</b> <span class="muted">/ ${fmt(n)}</span>`;
  if(kind==='motifs'){
    const denom=a.eligible??total;
    return [esc(a.name),esc(a.id),a.direction,bar(a.count,denom),pct(a.count/denom),...(data.info.nBackground?[a.nControl?a.control+' / '+a.nControl:'—',a.fold==null?'—':fixed(a.fold),sig(a.p),sig(a.q)]:[])];
  }
  if(kind==='elements')return [esc(a.id||'Region'),esc(loc(a)),tag(a.type),bar(a.count,total),pct(a.count/total)];
  const chars=[...a.word].map(c=>`<b class="base${c}">${c}</b>`).join('');
  return [`<span class="position">${chars}</span>`,bar(a.query,den),...(v?[fmt(a.gains),fmt(a.losses)]:s.nControl?[`${fmt(a.control)} / ${fmt(s.nControl)}`,a.fold===null?'—':fixed(a.fold),sig(a.p),sig(a.q)]:[pct(a.query/den)])];
}
function renderPatterns(){
  const s=data.summary,v=isV(),a=s[pat],k=data.config.k;
  const b=pat==='motifs'?['Profile','Profile ID','Direction','Records with hit','Share',...(data.info.nBackground?['Background','Fold','Fisher P','BH-adjusted P']:[])]:pat==='elements'?['Element','Location','Class','Overlapping records','Share']:['Canonical word','Query records',...(v?['ALT only','REF only']:s.nControl?['Background','Fold','Fisher P','BH-adjusted P']:['Share'])];
  const total=pat==='motifs'?data.info.scanned:data.rows.length;
  const msg=pat==='motifs'?(v?'Each motif and direction counts once per scanned allele. The denominator is all motif-scanned alleles.':'Each profile counts once per sequence with a match. The denominator includes sequences with a callable window of that width.'+(data.info.nBackground?' One-sided Fisher tests use the complete panel for BH correction. A dash indicates an undefined estimate.':'')):pat==='elements'?'Each interval is counted once per retained record. Sequence overlap alone does not establish regulatory activity.':v?'Each change counts once per allele. Only words spanning the SNV that appear or disappear across alleles are included.':'Each sequence counts once per word, pooling both strands. '+(s.nControl?`One-sided Fisher tests cover ${fmt(s.nTests)} possible canonical ${k}-mers. A dash indicates zero controls with that word.`:'Add a matched background FASTA for Fisher enrichment tests.');
  const tab=(n,label)=>`<button class="${n===pat?'on':''}" data-pat="${n}">${label} (${fmt(s[n].length)})</button>`;
  const t=a.slice(patPage*15,patPage*15+15).map((x,i)=>`<tr tabindex="0" data-pick="${patPage*15+i}">${patternRows(pat,x,total).map(u=>`<td>${u}</td>`).join('')}<td><button class="link" data-pick="${patPage*15+i}">View records</button></td></tr>`).join('');
  const meta=pat!=='elements'&&s.nControl?`<p class="subtle">Mean callable length and GC content in the query are ${fixed(s.meanBases)} bp and ${pct(s.queryGC)}, versus ${fixed(s.meanControl)} bp and ${pct(s.controlGC)} in the background. Check independence and matching before interpreting these exploratory tests.</p>`:'';
  $('patterns').innerHTML=`<div class="panel"><div class="cardhead"><div class="seg">${tab('motifs','Motifs')}${tab('elements','Elements')}${tab('words',k+'-mers')}</div><button data-act="patternsTSV">${icon('download')}Pattern TSV</button></div><div style="padding:0 20px 19px"><div class="sub">${msg}</div>${meta}</div>${t?`<div class="scroll"><table><thead><tr>${b.map(l=>`<th>${l}</th>`).join('')}<th></th></tr></thead><tbody>${t}</tbody></table></div>${pager(patPage,a.length,'pat',15)}`:empty('No patterns for this view',pat==='elements'?'Add a matching regulatory annotation BED.':'Check sequence availability and score thresholds in the run log.')}</div>`;
}
function renderLog(){
  const i=data.info,c=data.config;
  const stats=[['Input '+(isV()?'alleles':'records'),fmt(i.total)],...Object.entries(i.reasons).map(([k,v])=>[k,'−'+fmt(v)]),...(i.split?[['Original sequences with retained DNA',fmt(i.split.retainedInputs)],['Masked bases',fmt(i.split.maskedBases)],['Retained bases',fmt(i.split.keptBases)]]:[]),[i.split?'Intergenic stretches':'Retained',fmt(data.rows.length)],['Scanned for motifs',fmt(i.scanned)],['Partial scans',fmt(i.partial)],['Reported motif sites',fmt(i.nSites)]];
  const run=[['Source',data.demo?esc(data.demo)+(isV()?' · GIAB v4.2.1':' · NCBI RefSeq'):'Local input'],['Assembly',c.build],['Filter',c.unmasked?'Allow unverified':'Strict'],['TSS window',`−${fmt(c.up)} / +${fmt(c.down)} bp`],['Minimum score',pct(c.threshold)],...(isV()?[['Minimum |Δ|',c.delta+' bits'],['VCF filter',c.requirePass?'PASS only':'PASS or .'],['Samples',fmt(i.sampleCount)]]:[]),['Gene models',data.autoGenes?'RefSeq 110':i.nGene||i.nTx?'User file':'None'],['Elements',data.autoElements?'ENCODE4':i.nElement?'User file':'None'],['Loaded gene / BED spans',fmt(i.nGene)],['Transcript rows',fmt(i.nTx)],['Regulatory intervals',fmt(i.nElement)],['Background records',fmt(i.nBackground)]];
  $('log').innerHTML=`${sourceNote()}<div class="pair"><div class="panel pad"><h2>Record accounting</h2>${kv(stats)}<p class="subtle">Each excluded record is assigned its first failing rule. Scanned records may have no qualifying hits.</p><button class="link" data-act="discarded">${icon('download')} Exclusion log</button></div>
  <div class="panel pad"><h2>Run settings</h2>${kv(run)}</div></div>
  <div class="panel pad"><div class="spread"><h2>Quality checks</h2><button class="link" data-act="json">Download run JSON</button></div>
  ${i.warnings.length?'<ul>'+i.warnings.map(w=>`<li>${esc(w)}</li>`).join('')+'</ul>':'<p>No parsing or coverage warnings.</p>'}<p>Assembly labels, tissue relevance and the completeness of the supplied annotations require independent review.</p></div>
  <div class="panel pad"><h2>Transcription factor panel</h2><p>${i.profiles.map(([id,name,n])=>`<span title="${esc(id)} · ${n} bp" class="badge" style="margin:3px">${esc(name)} · ${esc(id)}</span>`).join(' ')}</p>
  <p class="subtle">${data.custom?'User-supplied count matrices.':'Pinned human profiles from JASPAR, licensed under CC BY 4.0.'} CisTrace 1.1.0 · ${esc(data.date)}</p>
  <button class="link" data-act="guide">Scoring methods and references</button></div>`;
}
function startPattern(kind,item){
  resetAll();focus={kind,item,label:kind==='motifs'?item.name+' · '+item.direction:kind==='words'?item.word:item.id||loc(item)};
  update(true);setView('screen');
}
function fileControl(id,label,prompt){
  return `<div class="filelabel">${label}<label class="file" id="label_${id}">${icon('upload')}<span>${esc(prompt)}</span><input type="file" id="f_${id}" aria-label="${esc(label)}" data-hint="${esc(prompt)}"><button type="button" class="sq plain" data-remove="${id}" hidden aria-label="Remove file">${icon('x')}</button></label></div>`;
}
function updateFiles(){
  all('.file').forEach(e=>{
    const input=e.querySelector('input'),f=input.files[0];
    e.classList.toggle('loaded',!!f);e.querySelector('span').textContent=f?f.name:input.dataset.hint;e.querySelector('button').hidden=!f;
  });
}
function maskText(){
  $('splitWrap').hidden=mode!=='fasta'||$('mask').value!=='strict';
  $('maskText').textContent=$('mask').value==='strict'?'Require mapped records outside all supplied gene spans and promoter windows. Use the same assembly for all files.':'Any supplied gene masks still apply. Unmapped records and contigs without gene data stay unverified.';
}
function setMode(m){
  mode=m;
  const old={};all('#files input[type=file]').forEach(i=>{if(i.files.length)old[i.id]=i.files});
  all('[data-mode]').forEach(b=>b.classList.toggle('on',b.dataset.mode===mode));
  const v=mode==='vcf',f=mode==='fasta';
  $('queryName').textContent=v?'Variant calls':f?'Query sequences':'Query intervals';
  $('modeHint').textContent=v?'Use called variants. Add matching reference DNA for SNV motif changes. With GRCh38 tracks, a VCF alone can screen annotated elements.':f?'Use >chr11:100001-100061 headers for mapped DNA. For plain headers, allow unverified locations below.':'Use 0-based, half-open intervals. Add a reference FASTA to search their sequences.';
  $('pickMain').innerHTML=fileControl('input','',`Drop ${v?'VCF or TSV':f?'FASTA':'BED'} here or choose a file · .gz supported`);
  $('paste').value='';$('paste').placeholder=v?'CHROM\tPOS\tREF\tALT\nchr18\t60182354\tG\tC':f?'>NC_000018.10:60100066-60100076\nTGTGACCCTGA':'chr18\t60100065\t60100166';
  $('files').innerHTML=fileControl('genes','Gene annotation','GTF or full-span BED6')+fileControl('elements','Regulatory elements','SCREEN or custom BED')+
    (!f?fileControl('reference','Reference DNA','FASTA or reference tiles')+fileControl('fai','Reference index','FAI for large references'):'')+
    (!v?fileControl('controls','Matched background','Optional FASTA'):'');
  if(!$('panelInput').firstChild)$('panelInput').innerHTML=fileControl('profiles','Replace built-in panel','JASPAR counts');
  for(const [id,list] of Object.entries(old))if($(id))$(id).files=list;
  $('passWrap').hidden=$('deltaWrap').hidden=!v;$('delta').disabled=!v;
  $('example').textContent=`NCBI ${nameMode(m)} example`;
  $('error').hidden=true;updateBundle();
}
function getFiles(){
  const files={};all('#newForm input[type=file]').forEach(i=>{if(i.files[0])files[i.id.slice(2)]=i.files[0]});
  if(!$('paste').hidden)files.input=$('paste').value.trim();
  return files;
}

function example(m,locus=activeLocus){
  activeLocus=locus;
  const group=demoFiles[locus];
  if(m==='regional')return run({input:group['reference.fa']},{mode:'fasta',build:'GRCh38',bundled:true,splitFasta:true},locus);
  const files={input:group[m==='vcf'?'calls.vcf':m==='fasta'?'sequences.fa':'regions.bed']};
  if(m!=='fasta')files.reference=group['reference.fa'];
  if(m!=='vcf')files.controls=group['background.fa'];
  return run(files,{mode:m,build:'GRCh38',bundled:true},locus);
}
function tracksEnabled(){
  return $('build').value==='GRCh38'&&$('bundled').checked;
}
function updateBundle(){
  $('builtLabel').hidden=$('build').value!=='GRCh38';
  const on=tracksEnabled();
  const hints={genes:on?'NCBI RefSeq 110 · replace':'GTF or full-span BED6',elements:on?'ENCODE4 · replace':'SCREEN or custom BED'};
  for(const [id,hint] of Object.entries(hints))if($('f_'+id))$('f_'+id).dataset.hint=hint;
  updateFiles();maskText();
}
function sourceNote(){
  if(!data.demo)return '';
  const a=ncbiMeta.loci[data.demo];
  return `<div class="panel pad"><h2>NCBI source data · ${esc(data.demo)} region</h2>
    <p>${esc(a.accession)} · ${fmt(a.start1)}–${fmt(a.end1)} · GRCh38.p14</p>
    <p>${isV()?`All ${a.sites} public HG002 v4.2.1 sites were extracted from the NCBI-hosted GIAB release. Every REF field was verified against the RefSeq interval before packaging. Multi-allelic records can yield multiple rows. Only site fields were retained.`:
    data.config.splitFasta?`This screen starts from the entire ${fmt(a.end1-a.start1+1)} bp RefSeq interval. Gene bodies and promoter intervals are removed before motif scoring. The retained stretches were not preselected by enhancer annotation. There is no background comparison in this view.`:
    `The ${a.queries} query windows are 101 bp of actual RefSeq DNA centered on SCREEN distal enhancer-like elements. The ${a.controls} comparison windows are real, non-overlapping intergenic regions from the same locus outside the supplied elements. Selection used length and similar GC content. The query was chosen from SCREEN, so element overlap is expected.`}</p>
    <p>The locus name identifies the neighborhood. It does not assign regulation to ${esc(data.demo)}.</p>
    <p><a href="${esc(a.url)}" target="_blank" rel="noreferrer">NCBI FASTA</a> · <a href="${esc(ncbiMeta.hg002_sites_only)}" target="_blank" rel="noreferrer">NCBI GIAB VCF</a> · <a href="https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Homo_sapiens/110/" target="_blank" rel="noreferrer">RefSeq release 110</a> · <a href="https://screen.wenglab.org/downloads" target="_blank" rel="noreferrer">SCREEN</a></p>
    <button class="link" data-act="templates">Download regional inputs and provenance</button></div>`;
}

function showError(msg){
  if(!$('setup').open)$('setup').showModal();$('error').textContent=msg;$('error').hidden=false;
  $('error').scrollIntoView({block:'center'});
}
function run(files,cfg,demo=false){
  if(!files.input){showError('Choose a query file or paste your input.');return}
  const autoGenes=!!(cfg.build==='GRCh38'&&cfg.bundled&&!files.genes),autoElements=!!(cfg.build==='GRCh38'&&cfg.bundled&&!files.elements);
  if(autoGenes)files.genes={builtin:true,shards:hgTracks.genes};
  if(autoElements)files.elements={builtin:true,shards:hgTracks.elements,classes:hgTracks.classes};
  if(!cfg.unmasked&&!files.genes){showError('Add a GTF or gene BED6 to exclude introns, exons and promoters. If coordinates or annotations are unavailable, choose “Allow unverified locations”.');return}
  if(cfg.mode!=='fasta'&&!files.reference&&!files.elements){showError('Add a regulatory BED or reference FASTA to screen for regulatory evidence.');return}
  const meta={demo,autoGenes,autoElements,custom:!!files.profiles,hasRef:!!files.reference,date:new Date().toISOString(),
    inputs:Object.entries(files).map(([role,file])=>({role,origin:file.builtin?'GRCh38 built-in':demo?'public reference':'local',bytes:typeof file==='string'?new TextEncoder().encode(file).length:file.size}))};
  files.profiles=files.profiles||panel;
  const done=r=>{
    $('busy').close();$('setup').close();$('guide').close();accept(r,meta);
    if(!demo){$('newForm').reset();$('paste').value='';$('paste').hidden=true;$('pickMain').hidden=false;$('togglePaste').textContent='Paste text';setMode(mode)}
  };
  if(demo&&!cfg.splitFasta){
    $('guide').close();$('setup').close();
    $('progress').textContent='Reading '+demo+' reference data';$('busy').showModal();
    return engine.run(files,cfg,msg=>$('progress').textContent=msg).then(done).catch(e=>{$('busy').close();showError(e.message)});
  }
  $('guide').close();$('setup').close();$('progress').textContent='Reading local files';$('busy').showModal();
  const source=createEngine.toString()+`
  self.onmessage=async e=>{
    try{const r=await createEngine().run(e.data.files,e.data.cfg,progress=>self.postMessage({progress}));self.postMessage({result:r})}
    catch(error){self.postMessage({error:error.message})}
  };`;
  const url=URL.createObjectURL(new Blob([source],{type:'text/javascript'}));
  try{
    worker=new Worker(url);
    worker.onmessage=({data:d})=>{
      if(d.progress){$('progress').textContent=d.progress;return}
      stop();
      if(d.error)showError(d.error);else done(d.result);
    };
    worker.onerror=e=>{stop();showError('Screening worker failed. Open the downloaded HTML in a current Chrome or Firefox browser. '+(e.message||''))};
    worker.postMessage({files,cfg});
  }catch(e){stop();showError('Local background processing is unavailable in this browser. '+e.message)}
  finally{URL.revokeObjectURL(url)}
}
function stop(){worker?.terminate();worker=null;$('busy').close()}
$('busy').addEventListener('cancel',stop);
$('mask').onchange=maskText;
$('build').onchange=updateBundle;$('bundled').onchange=updateBundle;
$('newForm').onsubmit=e=>{
  e.preventDefault();
  const cfg={mode,bundled:tracksEnabled(),build:$('build').value,unmasked:$('mask').value==='explore',k:+$('k').value,up:+$('up').value,down:+$('down').value,delta:mode==='vcf'?+$('delta').value:2,threshold:+$('threshold').value/100,requirePass:$('pass').checked};
  if(mode==='fasta'&&!cfg.unmasked&&$('splitFasta').checked)cfg.splitFasta=true;
  run(getFiles(),cfg);
};
$('newForm').addEventListener('invalid',()=>{$('more').open=true},true);
$('newForm').onchange=updateFiles;
$('newForm').ondragover=e=>{const box=e.target.closest('.file');if(box){e.preventDefault();box.classList.add('over')}};
$('newForm').ondragleave=e=>e.target.closest('.file')?.classList.remove('over');
$('newForm').ondrop=e=>{const box=e.target.closest('.file');if(!box)return;e.preventDefault();box.classList.remove('over');if(e.dataTransfer.files.length!==1){showError('Drop a single file into each field.');return}box.querySelector('input').files=e.dataTransfer.files;updateFiles()};
$('search').oninput=()=>update(true);


function download(file,blob,type='text/plain;charset=utf-8'){
  const a=document.createElement('a');
  a.download=file;a.href=URL.createObjectURL(blob instanceof Blob?blob:new Blob([blob],{type}));
  document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),30000);
}
function safeCell(x){
  if(x===undefined||x===null)return '';
  if(typeof x==='number')return String(x);
  const v=String(x).replace(/[\t\n\r]/g,' ');
  return /^[\s\uFEFF]*[=+@-]/.test(v)?"'"+v:v;
}
const tsv=a=>a.map(row=>row.map(safeCell).join('\t')).join('\r\n')+'\r\n';
function tableData(kind){
  const a=data.summary[kind],s=data.summary;
  if(kind==='motifs')return [['profile','factor','direction','records','eligible','background_present','background_eligible','fold','fisher_p','bh_p'],...a.map(t=>[t.id,t.name,t.direction,t.count,t.eligible??data.info.scanned,t.control,t.nControl,t.fold,t.p,t.q])];
  if(kind==='elements')return [['chrom','start0','end','element_id','class','records'],...a.map(t=>['chr'+t.c,t.s,t.e,t.id,t.type,t.count])];
  return [['canonical_word','query_present','query_callable','alt_only','ref_only','background_present','background_callable','fold','fisher_p','bh_p'],...a.map(t=>[t.word,t.query,s.callable,isV()?t.gains:null,isV()?t.losses:null,t.control,s.nControl||null,t.fold,t.p,t.q])];
}
function resultsData(rows){
  return [['source_line_or_record','build','chrom','start1','end1_mask','input_id','ref','alt','carriers','filter','location_status','motif_status','evidence','element_ids','classes','tissues','supplied_links','link_methods','nearest_TSS_gene','distance_bp','n_sites','top_profile','top_factor','top_site_direction','top_delta_bits','top_relative_score','top_alt_relative_score'],
    ...rows.map(r=>[r.source,data.config.build,r.c?'chr'+r.c:'',r.s+1,r.e,r.name,r.ref,r.alt,r.carriers,r.filter,r.verified?'outside supplied masks':'UNVERIFIED',r.status,r.evidence,...['id','type','tissue','link','method'].map(k=>r.overlaps.map(e=>e[k]).join('|')),r.nearest?.name,r.nearest?.distance,r.hits.length,r.hits[0]?.id,r.hits[0]?.name,r.hits[0]?.direction,r.hits[0]?.delta,r.hits[0]?.rel,r.hits[0]?.altRel])];
}
function siteData(rows,single=false){
  const a=[['source_line_or_record','record_id','chrom_or_record','record_start1','ref','alt','profile','factor','site_start1','site_end1','strand','forward_sequence','forward_alt','bits','alt_bits','delta_bits','relative','alt_relative','direction','site_element_overlap']];
  for(const r of rows)for(const h of single?[r.hits[hitIndex]]:r.hits){
    const seq=r.seq.slice(h.i,h.i+h.n),i=r.at-h.i;
    a.push([r.source,r.name,r.c?'chr'+r.c:r.name,r.s+1,r.ref,r.alt,h.id,h.name,h.start+1,h.end,h.strand==='+'?'plus':'minus',seq,isV()?seq.slice(0,i)+r.alt+seq.slice(i+1):'',h.bits,h.altBits,h.delta,h.rel,h.altRel,h.direction,h.within.join('|')]);
  }
  return a;
}
const dropped=()=>[['input_line_or_fasta_record','reason'],...data.info.discarded.map(a=>[a.line,a.reason])];
function runManifest(){
  const {discarded,...stats}=data.info;
  return JSON.stringify({software:'CisTrace 1.1.0',source:data.demo||'Local data',ncbiRegion:data.demo?ncbiMeta.loci[data.demo]:undefined,vcfOrigin:data.demo&&isV()?ncbiMeta.hg002_sites_only:undefined,vcfSourceDigest:data.demo&&isV()?ncbiMeta.vcf_source_sha256:undefined,annotationSources:{genes:data.autoGenes?hgTracks.manifest.genes:undefined,elements:data.autoElements?hgTracks.manifest.elements:undefined},dateUTC:data.date,settings:data.config,inputs:data.inputs,
    profiles:data.custom?'user JASPAR counts':'JASPAR CC BY 4.0',stats,retained:data.rows.length,unverified:data.rows.filter(r=>!r.verified).length,
    patternSummary:{canonicalFamily:data.summary.nTests,callable:data.summary.callable,control:data.summary.nControl,queryGC:data.summary.queryGC,controlGC:data.summary.controlGC},
    coordinateConvention:'BED 0-based half-open. Report positions and FASTA headers 1-based inclusive. Unmapped FASTA uses relative positions.',
    method:'Log2 odds with pseudocount 0.5 per base and uniform background. ALT minus REF on the same window. Candidate evidence only.',
    references:['10.1038/s41586-025-09909-9','10.1093/nar/gkaf1209','10.1093/bioinformatics/btv470']},null,2);
}
function out(kind){
  const prefix='CisTrace_'+(data.demo?data.demo+'_':'')+(data.config.splitFasta?'Regional_FASTA':nameMode(data.config.mode))+'_';
  switch(kind){
    case 'all':{
      const pack={'records.tsv':tsv(resultsData(data.rows)),'sites.tsv':tsv(siteData(data.rows)),'exclusions.tsv':tsv(dropped()),'run.json':runManifest()};
      for(const n of ['motifs','words','elements'])pack[n+'.tsv']=tsv(tableData(n));
      download(prefix+'screen.zip',packZip(pack));break;
    }
    case 'results': download(prefix+'filtered.tsv',tsv(resultsData(visible)));break;
    case 'sites':download(prefix+'sites.tsv',tsv(siteData(visible)));break;
    case 'oneSite':download(prefix+'site.tsv',tsv(siteData([sel()],true)));break;
    case 'patternsTSV':download(prefix+pat+'.tsv',tsv(tableData(pat)));break;
    case 'discarded':download(prefix+'exclusions.tsv',tsv(dropped()));break;
    case 'json':download(prefix+'run.json',runManifest(),'application/json');break;
    case 'templates':download('CisTrace_NCBI_'+activeLocus+'.zip',packZip({...demoFiles[activeLocus],'sources.json':JSON.stringify(ncbiMeta,null,2),'tracks.json':JSON.stringify(hgTracks.manifest,null,2)}));break;
    case 'bed':{
      const lines=visible.filter(r=>r.c).map(r=>['chr'+r.c,r.s,r.e,'record_'+(r.idx+1)].join('\t'));
      if(!lines.length){toast('No mapped coordinates in the current filter.');return}
      download(prefix+'intervals.bed',lines.join('\n')+'\n');break;
    }
    case 'ppt':{
      const info=locusInfo();if(!info){toast('Choose a record first.');return}
      const bytes=makeSlide(info,sel().hits[hitIndex],{demo:data.demo,build:data.config.build,mode:data.config.mode,threshold:data.config.threshold,delta:data.config.delta});
      download(prefix+'locus.pptx',new Blob([bytes],{type:'application/vnd.openxmlformats-officedocument.presentationml.presentation'}));break;
    }
  }
}
function exportMenu(){
  const options=[['all','layers','Full results · ZIP'],['results','file','Filtered records · TSV'],['sites','pattern','Filtered motif sites · TSV'],['bed','region','Mapped intervals · BED'],['ppt','slide','Editable locus · PPTX'],['json','list','Run details · JSON']];
  $('menu').innerHTML=options.map(([k,i,l])=>`<button data-act="${k}" ${['sites','bed','results','ppt'].includes(k)&&!visible.length?'disabled':''}>${icon(i)}${l}</button>`).join('');
  $('menu').hidden=!$('menu').hidden;$('export').setAttribute('aria-expanded',!$('menu').hidden);
}
function act(cmd){
  switch(cmd){
    case 'new':$('error').hidden=true;setMode(data.config.mode);$('setup').showModal();$('setup').scrollTop=0;break;
    case 'clear':location.reload();break;
    case 'stop':stop();$('setup').showModal();break;
    case 'guide':$('guide').showModal();$('guide').scrollTop=0;break;
    case 'example':example(mode==='fasta'&&!$('splitWrap').hidden&&$('splitFasta').checked?'regional':mode);break;
    case 'regional':example(data.config.splitFasta?'fasta':'regional');break;
    case 'swap':example(isV()?'fasta':'vcf');break;
    case 'paste':$('paste').hidden=!$('paste').hidden;$('pickMain').hidden=!$('paste').hidden;$('togglePaste').textContent=$('paste').hidden?'Paste text':'Choose file';if(!$('paste').hidden)$('paste').focus();break;
    case 'filters':$('filters').hidden=!$('filters').hidden;$('filtersBtn').classList.toggle('on',!$('filters').hidden||all('#filters select').some(s=>s.value));break;
    case 'reset':resetAll();sortKey='priority';ascending=true;update(true);break;
    case 'clearFocus':focus=null;update(true);break;
    case 'in':zoom(.5);break;
    case 'out':zoom(2);break;
    case 'fit':zoom(0);break;
    case 'back':case 'next':{
      page+=cmd==='next'?1:-1;
      const r=visible[page*pageSize];if(r)choose(r.idx);break;
    }
    case 'patback':case 'patnext':patPage+=cmd==='patnext'?1:-1;renderPatterns();break;
    case 'prevRow':case 'nextRow':choose(visible[visible.indexOf(sel())+(cmd==='prevRow'?-1:1)]?.idx);break;
    case 'showPattern':startPattern('motifs',sel().hits[hitIndex]);break;
    case 'export':exportMenu();break;
    default:out(cmd);
  }
}
document.addEventListener('click',e=>{
  const t=e.target.closest('button,[data-row],[data-pick]');
  if(!e.target.closest('#export')){$('menu').hidden=true;$('export').setAttribute('aria-expanded','false')}
  if(!t||t.disabled)return;
  const d=t.dataset;
  if(d.remove){e.preventDefault();$('f_'+d.remove).value='';updateFiles();return}
  if(d.close!==undefined){t.closest('dialog').close();return}
  if(d.view)setView(d.view);
  else if(d.mode)setMode(d.mode);
  else if(d.act)act(d.act);
  else if(d.guideDemo)example(d.guideDemo);
  else if(d.site!==undefined){hitIndex=+d.site;renderDetails();renderLocus()}
  else if(d.row!==undefined||d.mark!==undefined)choose(+(d.row??d.mark),true);
  else if(d.sort){ascending=sortKey===d.sort?!ascending:d.sort!=='score';sortKey=d.sort;update(true)}
  else if(d.pat){pat=d.pat;patPage=0;renderPatterns()}
  else if(d.pick!==undefined)startPattern(pat,data.summary[pat][+d.pick]);
});
document.addEventListener('keydown',e=>{
  if(e.key==='Escape'){$('menu').hidden=true;$('export').setAttribute('aria-expanded','false')}
  if(['Enter',' '].includes(e.key)&&e.target.matches('tr[tabindex]')){e.preventDefault();e.target.click()}
});
setMode('vcf');example('vcf');

