"""Build the portable HTML and the offline dist folder, using only the Python standard library."""
from pathlib import Path
import hashlib
import json

root = Path(__file__).resolve().parent
src = root / 'src'
dist = root / 'dist'
dist.mkdir(exist_ok=True)
track_file = root / 'reference' / 'GRCh38.json'
track_digest = '9058591031cbddf0204f3126d5d83248bba643cdc708246ea424ef5c22c082eb'
chunk_size = 5400000

def read(name):
    return (src / name).read_text(encoding='utf-8')

def encode(v):
    return json.dumps(v, ensure_ascii=True, separators=(',', ':')).replace('<', r'\u003c')

def unpack():
    chunks = []
    for n in range(1, 5):
        code = (dist / f'GRCh38.{n}.js').read_text(encoding='utf-8').rstrip()
        prefix = f'const cisTrackChunk{n}='
        if not code.startswith(prefix) or not code.endswith(';'):
            raise ValueError(f'Invalid track file {n}')
        chunks.append(json.loads(code[len(prefix):-1]))
    raw = ''.join(chunks).encode('utf-8')
    if hashlib.sha256(raw).hexdigest() != track_digest:
        raise ValueError('The bundled GRCh38 data failed the release checksum.')
    track_file.write_bytes(raw)

if not track_file.exists():
    unpack()
tracks = track_file.read_text(encoding='utf-8')
meta = json.loads((root / 'examples/sources.json').read_text(encoding='utf-8'))
examples = {k: {p.name:p.read_text(encoding='utf-8') for p in sorted((root/'examples'/k).glob('*')) if p.is_file()} for k in meta['loci']}

def assemble(track_expr, scripts=''):
    app = read('index.html')
    data = ('const panel='+encode(read('human.jaspar'))+',demoFiles='+encode(examples)+
            ',ncbiMeta='+encode(meta)+',hgTracks='+track_expr+
            ',pptBlank='+encode(json.loads(read('blank.json')))+';')
    if scripts:
        app = app.replace("script-src 'unsafe-inline';", "script-src 'unsafe-inline' 'self' file:;")
        app = app.replace('<script>/*CORE*/', scripts + '<script>/*CORE*/')
    parts = dict(THEME=read('style.css'), CORE=read('engine.js'), DATA=data,
                 EXPORT=read('export.js'), APP=read('app.js'))
    for key, contents in parts.items():
        if '</script' in contents.lower():
            raise ValueError('Unsafe script delimiter in '+key)
        app = app.replace('/*'+key+'*/', contents)
    return app.encode('utf-8')

single = assemble(tracks)
(dist / 'CisTrace_1.1.0.html').write_bytes(single)
names, tags = [], []
for n, start in enumerate(range(0, len(tracks), chunk_size), 1):
    name = f'cisTrackChunk{n}'
    names.append(name)
    fn = f'GRCh38.{n}.js'
    (dist / fn).write_bytes(('const '+name+'='+encode(tracks[start:start+chunk_size])+';\n').encode())
    tags.append(f'<script src="./{fn}"></script>')
check = '||'.join('typeof '+name+'!=="string"' for name in names)
tags.append('<script>if('+check+'){document.body.textContent="Missing GRCh38 data. Extract the entire ZIP and keep the GRCh38 JavaScript files next to index.html."}</script>')
(dist / 'index.html').write_bytes(assemble('JSON.parse('+'+'.join(names)+')',''.join(tags)))
print('Offline project ready. Standalone HTML SHA-256', hashlib.sha256(single).hexdigest())
