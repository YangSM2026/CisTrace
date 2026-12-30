import json, sys, zipfile, pathlib, posixpath
import xml.etree.ElementTree as ET
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE_TYPE
root=pathlib.Path(sys.argv[1])
region=sys.argv[2] if len(sys.argv)>2 else 'MC4R'
v,f={'MC4R':(137,58),'AIP':(119,88),'MEN1':(38,38),'GH1':(221,98)}[region]
decks = list(root.glob("*.pptx"))
assert len(decks)==4
for deck in decks:
    with zipfile.ZipFile(deck) as z:
        assert not z.testzip()
        for n in z.namelist():
            xml = ET.fromstring(z.read(n))
            if n.endswith('.rels'):
                for rel in xml:
                    dest=posixpath.normpath(posixpath.join(posixpath.dirname(posixpath.dirname(n)),rel.attrib['Target']))
                    assert dest in z.namelist(),(n,dest)
    p=Presentation(deck)
    assert len(p.slides)==1
    shapes=p.slides[0].shapes
    for s in shapes:
        assert s.shape_type!=MSO_SHAPE_TYPE.PICTURE
        assert min(s.left,s.top)>=0 and s.left+s.width<=p.slide_width and s.top+s.height<=p.slide_height
    assert len(shapes)>30
    assert any('CisTrace' in s.text for s in shapes if s.has_text_frame)
    print(deck.name,len(shapes),'editable objects')
archives=list(root.glob("*.zip"))
assert len(archives)==4
for result in archives:
    with zipfile.ZipFile(result) as z:
        assert z.testzip() is None and len(z.namelist())==7
        meta=json.loads(z.read("run.json"))
        long=meta['settings'].get('splitFasta')
        assert meta['source']==region
        if long:
            assert meta['retained']=={'MC4R':6,'AIP':12,'MEN1':6,'GH1':13}[region]
        else:
            assert meta['retained']==(v if meta['settings']['mode']=='vcf' else f)
        assert len(z.read('records.tsv').splitlines())==meta['retained']+1
        assert len(z.read('sites.tsv').splitlines())==meta['stats']['nSites']+1
        assert len(z.read('exclusions.tsv').splitlines())==meta['stats']['total']-(meta['stats']['split']['retainedInputs'] if long else meta['retained'])+1
        for n in z.namelist():
            b=z.read(n)
            assert b'DemoA' not in b
            if n.endswith('.tsv'):
                assert len({len(l.split(b'\t')) for l in b.splitlines()})==1
        print(result.name,'row counts, headers and ZIP verified')

