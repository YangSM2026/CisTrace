
// Exercise the actual browser serializers without DOM or disk access for sample metadata.
const fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const region=process.argv[3]||'MC4R';
if(!Object.hasOwn(require('../examples/sources.json').loci,region))throw Error('Unknown example region');
const dir=process.argv[2];if(!dir)throw new Error('Supply an empty test directory.');
fs.mkdirSync(dir,{recursive:true});
const src=fn=>fs.readFileSync('src/'+fn,'utf8'),app=src('app.js');
const context=vm.createContext({region,Blob,atob,TextDecoder,DecompressionStream,ncbiMeta:require("../examples/sources.json"),hgTracks:require("../reference/GRCh38.json"),TextEncoder,console,fs,dir,path,pptBlank:JSON.parse(src('blank.json')),
  panel:src('human.jaspar'),demoFiles:Object.fromEntries(fs.readdirSync('examples/'+region).map(n=>[n,fs.readFileSync('examples/'+region+'/'+n,'utf8')]))});
const part=(a,b)=>app.slice(app.indexOf(a),app.indexOf(b,app.indexOf(a)));
const code=[src('engine.js'),src('export.js'),part('const engine=createEngine()', 'const glyphs='),part('const esc=v','function toast('),part('function defaultRange(','function renderLocus('),part('function safeCell(','function exportMenu(')].join('\n');
const check=`
const outputs=[];
function download(name,b){
 const blob=b instanceof Blob?b:new Blob([b]);
 outputs.push(blob.arrayBuffer().then(bytes=>fs.writeFileSync(path.join(dir,name),new Uint8Array(bytes))));
}
(async()=>{
for(const mode of ['vcf','fasta','bed']){
 const input=demoFiles[{vcf:'calls.vcf',fasta:'sequences.fa',bed:'regions.bed'}[mode]];
 const files={input,genes:{builtin:true,shards:hgTracks.genes},elements:{builtin:true,shards:hgTracks.elements,classes:hgTracks.classes},profiles:panel};
 if(mode!=='fasta')files.reference=demoFiles['reference.fa'];
 if(mode!=='vcf')files.controls=demoFiles['background.fa'];
 data=await engine.run(files,{mode,build:'GRCh38',bundled:true});Object.assign(data,{demo:region,autoGenes:true,autoElements:true});
 visible=data.rows;selection=visible.findIndex(r=>r.hits.length>0&&r.overlaps.length>0);range=null;
 localTrack={};for(const [k,a] of Object.entries(data.tracks))localTrack[k]=engine.index(a);
 localTrack.records=engine.index(visible);
 for(const name of ['ppt','all','sites','results','discarded','json','oneSite','patternsTSV','bed'])out(name);
}
data=await engine.run({input:demoFiles['reference.fa'],genes:{builtin:true,shards:hgTracks.genes},elements:{builtin:true,shards:hgTracks.elements,classes:hgTracks.classes},profiles:panel},{mode:'fasta',build:'GRCh38',bundled:true,splitFasta:true});
Object.assign(data,{demo:region,autoGenes:true,autoElements:true});
visible=data.rows;selection=0;range=null;out('all');out('bed');
data=await engine.run({input:'>standalone\\n'+demoFiles['sequences.fa'].split('\\n')[1],profiles:panel},{mode:'fasta',unmasked:true});
visible=data.rows;selection=0;range=null;out('ppt');
if(!safeCell('=2+3').startsWith("'")||safeCell(-4)!=='-4')throw Error('Unsafe cell.');
await Promise.all(outputs);
})()`;
vm.runInContext(code+check,context).then(()=>console.log('All file serializers completed.')).catch(e=>{console.error(e);process.exitCode=1});

