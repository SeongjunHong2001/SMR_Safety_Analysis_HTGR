"""Add native Excel links absent from Artifact Tool's current hyperlink renderer.

Only hyperlink XML and the cached label of one dynamic HYPERLINK formula are added.
The workbook's values, formatting, tables, validations and other formulas are preserved.
"""
import argparse
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile, ZIP_DEFLATED

NS = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'
ET.register_namespace('', NS)


def finalize(book, metadata):
    links = json.loads(metadata.read_text(encoding='utf-8'))
    with ZipFile(book) as z:
        content = {i.filename: (i, z.read(i.filename)) for i in z.infolist()}
    workbook = ET.fromstring(content['xl/workbook.xml'][1])
    namespaces = {'s': NS}
    sheet_names = [s.attrib['name'] for s in workbook.findall('s:sheets/s:sheet', namespaces)]
    # Resolve worksheet relationships, rather than assuming sheet numbering.
    rels = ET.fromstring(content['xl/_rels/workbook.xml.rels'][1])
    targets = {r.attrib['Id']: r.attrib['Target'] for r in rels}
    rid = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'
    files = {}
    for sh in workbook.findall('s:sheets/s:sheet', namespaces):
        target = targets[sh.attrib[rid]].lstrip('/')
        files[sh.attrib['name']] = target if target.startswith('xl/') else 'xl/'+target
    for name in sheet_names:
        selected = [r for r in links if r['sheet']==name]
        if not selected: continue
        filename=files[name]
        tree=ET.fromstring(content[filename][1])
        cells={c.attrib['r']:c for c in tree.findall('.//s:sheetData/s:row/s:c',namespaces)}
        hyperlink=ET.Element(f'{{{NS}}}hyperlinks')
        for item in selected:
            cell=cells[item['cell']]
            if item.get('formula'):
                for child in list(cell):
                    if child.tag in {f'{{{NS}}}is',f'{{{NS}}}v',f'{{{NS}}}f'}: cell.remove(child)
                cell.set('t','str')
                ET.SubElement(cell,f'{{{NS}}}f').text=item['formula'].lstrip('=')
                ET.SubElement(cell,f'{{{NS}}}v').text=item['label']
            else:
                assert item['targetSheet'] in sheet_names
                ET.SubElement(hyperlink,f'{{{NS}}}hyperlink',{
                    'ref':item['cell'], 'location':f"'{item['targetSheet']}'!A{item['row']}", 'display':item['label']})
        # OOXML order: conditionalFormatting, dataValidations, hyperlinks, printOptions...
        if len(hyperlink):
            before={'printOptions','pageMargins','pageSetup','headerFooter','rowBreaks','colBreaks','customProperties','cellWatches','ignoredErrors','smartTags','drawing','legacyDrawing','picture','oleObjects','controls','webPublishItems','tableParts','extLst'}
            index=next((i for i,e in enumerate(tree) if e.tag.split('}')[-1] in before),len(tree))
            tree.insert(index,hyperlink)
        content[filename]=(content[filename][0],ET.tostring(tree,encoding='utf-8',xml_declaration=True))
    temp=book.with_suffix('.linked.xlsx')
    with ZipFile(temp,'w',compression=ZIP_DEFLATED) as z:
        for info,value in content.values(): z.writestr(info,value)
    temp.replace(book)
    print(f'native Excel links: {len(links)}')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workbook',type=Path); p.add_argument('links',type=Path)
    args=p.parse_args(); finalize(args.workbook,args.links)
