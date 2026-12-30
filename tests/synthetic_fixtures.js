/* Deterministic synthetic fixtures, never observations. Run from project root. */
const fs=require("node:fs");
const engine = require("../src/engine")();
const pfms=engine.parsePFM(fs.readFileSync('src/human.jaspar','utf8'));
const write=(filename,body)=>fs.writeFileSync('tests/fixtures/'+filename,body.trim()+'\n');
let state=79243;
const draw=n=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return Math.floor((state/4294967296)*n)};
const dna=n=>Array.from({length:n},()=> 'ACGT'[draw(4)]).join('');
const swap={A:'G',C:'T',T:'C',G:'A'};
const genes=[
  ['chrDemo',100000,105500,'SYN1',0,'-'],
  ['chrDemo',128200,133700,'SYN2',0,'+'],
  ['chrDemo',154500,159500,'SYN3',0,'+']
];
const track=[
  [108300,109950,'dELS'],[111050,112500,'CTCF'],[113380,114100,'Silencer'],
  [114960,117540,'dELS'],[119040,120700,'pELS'],[123280,124550,'dELS'],
  [125100,125800,'PLS'],[135160,136850,'CTCF'],[138880,140040,'dELS'],
  [142650,144600,'Silencer'],[146650,148500,'dELS'],[149800,151240,'pELS']
];
const tab=a=>a.map(x=>x.join('\t')).join('\n');
write('genes.bed',tab(genes));
write('elements.bed',tab(track.map(([a,b,t],i)=>['chrDemo',a,b,'CRE-'+String(i+1).padStart(2,'0'),t,'Synthetic',i%3===2?'.':'SYN'+(i<4?1:i<9?2:3),i%3===2?'.':'Demo link'])));
const orders=[
 [102080],[106280],[108980,'FOXA2',1],[109480,'FOXA2',0],[111520,'CTCF',0],[112140],
 [113720,'REST',0],[115900,'POU1F1',0],[116590,'POU1F1',1],[118520],[119630,'CREB1',1],
 [121490],[123720,'GATA2',0],[125380],[127430],[129300],[131200],[134300,'FOS::JUN',0],
 [135900,'CTCF',1],[137800],[139360,'NR5A1',1],[141530],[143340,'REST',0],[144160],
 [147040,'POU1F1',1],[147910,'GATA2',0],[149010],[150600,'FOXA2',0],[152900],[156400]
];

const vcf=['##fileformat=VCFv4.2','##reference=SYNTHETIC_ONLY','##contig=<ID=chrDemo,length=200000>','##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">','#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDemoA\tDemoB\tDemoC'];
const refs=[],queries=[],controls=[];
const motifSeq=p=>p.pwm.map(row=>'ACGT'[row.indexOf(Math.max(...row))]).join('');
orders.forEach(([pos,name,gain],j)=>{
  let s=dna(61),alt=swap[s[30]],query=s;
  if(name){
    const p=pfms.find(x=>x.name===name),seq=motifSeq(p);
    const center=Math.floor(p.n/2),i=({POU1F1:9,CTCF:9,REST:12})[name]??(center-1+draw(3));
    const a=30-i;
    s=s.slice(0,a)+seq+s.slice(a+seq.length);query=s;
    alt='ACGT'[p.pwm[i].indexOf(Math.min(...p.pwm[i]))];
    if(gain){const x=s[30];s=s.slice(0,30)+alt+s.slice(31);alt=x}
  }
  const header=`>chrDemo:${pos-30}-${pos+30}`;
  refs.push(header,s);
  queries.push(header,query);
  controls.push(`>bg${j+1}`,dna(61));
  vcf.push(['chrDemo',pos,'var'+(j+1),s[30],alt,80,'PASS','.','GT',j%3?'0/1':'0/0',j%2?'0/0':'0/1',j%4&&j%3?'0/0':'0/1'].join('\t'));
});
vcf.push('chrDemo\t118860\tvar31\tC\tA\t9\tLowQual\t.\tGT\t0/0\t0/1\t0/0','chrDemo\t134120\tvar32\tA\tT\t80\tPASS\t.\tGT\t0/0\t0/0\t0/0');
write('calls.vcf',vcf.join('\n'));write('reference.fa',refs.join('\n'));
write('sequences.fa',queries.join('\n'));write('background.fa',controls.join('\n'));
write('regions.bed',tab(orders.map(([p],i)=>['chrDemo',p-31,p+30,'region'+(i+1)])));

