"""Rebuild the empty, single-slide XML template. Only required for template maintenance."""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from pptx import Presentation
from pptx.util import Inches
from lxml import etree as ET
import json
deck = Presentation()
deck.slide_width, deck.slide_height = 12192000,6858000
deck.slides.add_slide(deck.slide_layouts[6])
deck.core_properties.author = 'CisTrace'
deck.core_properties.last_modified_by = 'CisTrace'
deck.core_properties.title = 'Regulatory screen'
deck.core_properties.comments = ''
buf = BytesIO()
deck.save(buf)
xml={}
with ZipFile(buf) as z:
    for name in z.namelist():
        if name.startswith(('docProps/thumbnail','ppt/printerSettings')): continue
        if name.startswith('ppt/slideLayouts/') and 'slideLayout7.xml' not in name: continue
        root=ET.fromstring(z.read(name))
        if name=='ppt/slideMasters/slideMaster1.xml':
            for node in list(root.iter()):
                if ET.QName(node).localname=='sldLayoutId' and node.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')!='rId7':
                    node.getparent().remove(node)
        if name.endswith('.rels') or name=='[Content_Types].xml':
            for node in list(root):
                ref=node.get('Target','')+node.get('PartName','')
                if (('slideLayouts/' in ref and 'slideLayout7.xml' not in ref) or 'thumbnail' in ref or 'printerSettings/' in ref):
                    root.remove(node)
        if name=='ppt/presentation.xml':
            for node in root.iter():
                if ET.QName(node).localname=='sldSz':node.set('type','screen16x9')
        xml[name]=ET.tostring(root,encoding='unicode')
Path('src/blank.json').write_text(json.dumps(xml,separators=(',',':')))
