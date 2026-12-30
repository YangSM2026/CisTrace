
// Store-only ZIP with UTF-8 names, using the same writer for TSV bundles and editable OOXML.
function packZip(files){
  const enc=new TextEncoder(),table=new Uint32Array(256);
  for(let i=0;i<256;i++){let c=i;for(let j=0;j<8;j++)c=c&1?0xedb88320^(c>>>1):c>>>1;table[i]=c}
  const chunks=[],central=[];let offset=0,dirSize=0;
  const u16=n=>[n&255,(n>>>8)&255],u32=n=>[...u16(n),...u16(n>>>16)];
  for(const [name,body] of Object.entries(files)){
    const key=enc.encode(name),bytes=typeof body==='string'?enc.encode(body):body;
    let crc=0xffffffff;
    for(const x of bytes)crc=table[(crc^x)&255]^(crc>>>8);
    crc=(crc^0xffffffff)>>>0;
    const common=[...u16(20),...u16(2048),...u16(0),...u16(0),...u16(33),...u32(crc),...u32(bytes.length),...u32(bytes.length),...u16(key.length),...u16(0)];
    const local=Uint8Array.from([80,75,3,4,...common,...key]);
    const record=Uint8Array.from([80,75,1,2,...u16(20),...common,...Array(10).fill(0),...u32(offset),...key]);
    chunks.push(local,bytes);central.push(record);dirSize+=record.length;offset+=local.length+bytes.length;
  }
  const tail=Uint8Array.from([80,75,5,6,0,0,0,0,...u16(central.length),...u16(central.length),...u32(dirSize),...u32(offset),0,0]);
  return new Blob([...chunks,...central,tail],{type:'application/zip'});
}
// Each label, observed interval and lollipop is an independent, editable PowerPoint object.
function makeSlide(m,h,cfg){
  const {r,g,p,el,markers,s,e,c,pos,w,spot}=m;
  const parts={...pptBlank},xml=[];
  const clean=v=>String(v??'').replace(/[\u0000-\u0008\u000B\u000C\u000E-\u001F]/g,'').replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
  const emu=v=>Math.round(v*914400),ink='152C43',muted='536A80',teal='007C6B',rule='DBE4EB';
  function add(name,pr,text=''){
    const id=xml.length+2;
    xml.push(`<p:sp><p:nvSpPr><p:cNvPr id="${id}" name="${clean(name)} ${id}"/><p:cNvSpPr${text?' txBox="1"':''}/><p:nvPr/></p:nvSpPr><p:spPr>${pr}</p:spPr>${text}</p:sp>`);
  }
  const transform=(x,y,w,h)=>`<a:xfrm><a:off x="${emu(x)}" y="${emu(y)}"/><a:ext cx="${emu(w)}" cy="${emu(h)}"/></a:xfrm>`;
  const shape=k=>`<a:prstGeom prst="${k}"><a:avLst/></a:prstGeom>`;
  const fill=k=>`<a:solidFill><a:srgbClr val="${k.replace('#','')}"/></a:solidFill>`;
  function rect(x,y,w,h,col,label,oval=false){add(label,transform(x,y,w,h)+shape(oval?'ellipse':'rect')+fill(col)+'<a:ln><a:noFill/></a:ln>')}
  function label(t,x,y,w,height=0.36,pt=14,col=ink,bold=false,align='l',font='Arial'){
    add(String(t).slice(0,30),transform(x,y,w,height)+shape('rect')+'<a:noFill/><a:ln><a:noFill/></a:ln>',
      `<p:txBody><a:bodyPr wrap="none" anchor="ctr" lIns="0" rIns="0" tIns="0" bIns="0"><a:normAutofit/></a:bodyPr><a:lstStyle/><a:p><a:pPr algn="${align}"/><a:r><a:rPr lang="en-US" sz="${Math.round(pt*100)}" b="${bold?1:0}">${fill(col)}<a:latin typeface="${font}"/></a:rPr><a:t>${clean(t)}</a:t></a:r></a:p></p:txBody>`);
  }
  const isV=cfg.mode==='vcf',x0=2.02,end=12.55,px=v=>x0+(end-x0)*pos(v)/100;
  label(cut(loc(r),46)+'    '+alleles(r),0.62,.32,10.2,.54,25,ink,true);
  label(cfg.demo?cfg.demo+' · GRCh38':cfg.build,10.5,.37,2.15,.39,12,cfg.demo?'94600C':teal,true,'r');
  label(`${cut(m.caption,75)}    ·    ${r.verified?'Outside supplied gene and promoter masks':'Gene and promoter status unverified'}`,0.64,.95,12.05,.34,14,muted);
  rect(.62,1.46,12.05,.013,rule,'Divider');
  for(let j=0;j<6;j++){
    const x=x0+(end-x0)*j/5;
    label(fmt(s+Math.max(1,Math.round(w*j/5))),x-.74,1.68,1.48,.3,11,muted,false,'ctr');
    rect(x,2.06,.008,2.23,rule,'Position grid');
  }
  label('Position (bp)',.64,1.67,1.32,.32,12,muted);
  const draw=(arr,y,col,title)=>{
    for(const a of arr.slice(0,350)){
      const width=Math.max(.025,px(a.e)-px(a.s)),x=px(a.s);
      rect(x,y-.11,width,.22,col||color(a.type),title+' '+(a.name||a.id||a.type||''));
      if(width>1.05&&title==='Gene')label(cut(a.name,Math.floor(width*8)),x,y-.12,width,.24,11,'FFFFFF',true,'ctr');
    }
  };
  const sites=c?el:r.hits.filter(a=>a.start<e&&a.end>s).map(a=>({s:a.start,e:a.end,type:'Motif',name:a.name}));
  for(const [j,txt] of (c?['Genes','Elements',isV?'Variants':'Regions']:['Sequence','Motif sites','Matches']).entries()){
    const y=2.4+j*.83;label(txt,.64,y-.21,1.32,.38,14,ink,true);rect(x0,y,end-x0,.012,rule,'Baseline');
  }
  draw(p,2.4,'BDC9D7','Promoter');draw(g,2.4,'526A82','Gene');draw(sites,3.23,null,'Annotation');
  for(let j=0;j<13;j++)rect(px(spot),2.07+j*.17,.015,.089,teal,'Selected coordinate');
  const view=markers.slice().sort((a,b)=>Number(b.selected)-Number(a.selected)).slice(0,500).reverse();
  for(const a of view){
    const col=markColor(a.h),x=px(a.x),height=a.h?(isV?Math.min(.48,.10+Math.abs(a.h.delta)*.027):.45*a.h.rel):.075;
    rect(x-.009,4.06-height,.018,height,col,'Marker stem');
    if(a.selected)rect(x-.101,4.06-height-.101,.202,.202,'143749','Selection',true);
    rect(x-.064,4.06-height-.064,.128,.128,col,a.label,true);
  }
  const legend=[...new Set(sites.map(x=>x.type))].slice(0,5);
  if(c)legend.unshift('Promoter');
  legend.forEach((t,i)=>{rect(0.64+i*2.02,4.56,.13,.13,t==='Promoter'?'BDC9D7':color(t),'Legend key');label(cut(t,15),.85+2.02*i,4.45,1.75,.34,11,muted)});
  rect(.62,4.99,12.05,.013,rule,'Detail divider');
  label(h?`${cut(h.name,25)}   ${cut(h.id,22)}   ${h.strand} strand`:'No reported motif',.64,5.2,6.3,.4,16,ink,true);
  label(h?isV?`${h.direction}    Δ ${signed(h.delta)} bits`:`Relative score    ${pct(h.rel)}`:r.status,7.3,5.2,5.28,.4,16,h?markColor(h):muted,true,'r');
  if(h){
    const dna=r.seq.slice(h.i,h.i+h.n),i=r.at-h.i;
    label((isV?'REF    ':'DNA    ')+cut(dna,39),.64,5.68,7.95,.33,14,ink,false,'l','Courier New');
    if(isV)label('ALT    '+cut(dna.slice(0,i)+r.alt+dna.slice(i+1),39),.64,6.03,7.95,.33,14,teal,false,'l','Courier New');
    label(isV?`REF ${fixed(h.bits)} bits    ALT ${fixed(h.altBits)} bits`:`${fmt(h.start+1)}–${fmt(h.end)} bp`,8.65,5.73,3.93,.36,13,muted,false,'r');
  }
  const limited=markers.length>500||[p,g,sites].some(a=>a.length>350);
  label(limited?'Dense tracks truncated. See the exported TSV for complete records.':(isV?'Teal indicates higher motif scores, rose indicates lower scores. Gray marks records without a reported hit.':'Teal marks motif matches. Gray indicates no reported match.'),.64,6.57,12.02,.27,11,muted);
  label(`CisTrace 1.1   ·   Score ≥ ${pct(cfg.threshold)}${isV?'   ·   |Δ| ≥ '+cfg.delta+' bits':''}   ·   Locus-level evidence only. A motif match does not establish an effect on expression.`,.64,6.94,12.02,.27,11,muted);
  parts['ppt/slides/slide1.xml']=parts['ppt/slides/slide1.xml'].replace('</p:spTree>',xml.join('')+'</p:spTree>');
  return packZip(parts);
}

