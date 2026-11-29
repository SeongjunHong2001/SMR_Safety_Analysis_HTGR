"""Build the Korean code guide from reviewed prose and a verified source snapshot.

Use the Codex document runtime (python-docx, lxml, Pillow). No simulation is run.
The existing model atlas must match its recorded sources. Output is under
docs/code_guide; render and paginate with verify_code_guide.ps1 before delivery.
"""
from __future__ import annotations

import argparse
import ast
from datetime import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess

from docx import Document
from docx.enum.section import WD_SECTION_START, WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from PIL import Image, ImageDraw, ImageFont

from word_math import to_omml
from code_guide_content import PAGES, FILE_ROLES, TEST_GROUPS

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'docs/code_guide'
TITLE = 'HTGR 코드 구조 및 실행 흐름 설명서'
FILENAME = 'HTGR_코드_구조_및_실행흐름_설명서.docx'
FONT = '맑은 고딕'
CODE_FONT = 'Consolas'
PALE, BORDER = 'E8EEF4', 'D9D9D9'
NS = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def symbols(path):
    tree = ast.parse(path.read_text(encoding='utf-8-sig'))
    found = {}
    def walk(nodes, prefix=''):
        for node in nodes:
            if isinstance(node, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
                name = prefix + node.name
                unique_name = name if name not in found else f'{name}@{node.lineno}'
                found[unique_name] = {'line': node.lineno, 'end': node.end_lineno,
                               'kind': 'class' if isinstance(node, ast.ClassDef) else 'function'}
                walk(node.body, name + '.')
            else:
                # Definitions inside branches and loops still belong to the
                # enclosing function or class, and need an index entry too.
                walk(list(ast.iter_child_nodes(node)), prefix)
    walk(tree.body)
    return found


def snapshot():
    atlas_path = ROOT / 'outputs/model_atlas/model_atlas.json'
    atlas = json.loads(atlas_path.read_text(encoding='utf-8'))
    stale = [name for name, sha in atlas['sources'].items()
             if not (ROOT / name).is_file() or digest(ROOT / name) != sha]
    if stale:
        raise ValueError('Regenerate model_atlas.json first: ' + ', '.join(stale))
    pyfiles = [ROOT / 'main.py']
    for folder in ('interfaces', 'system', 'models', 'physics', 'solvers', 'validation', 'examples', 'scripts'):
        pyfiles += sorted((ROOT / folder).rglob('*.py'))
    inventory = {}
    for path in pyfiles:
        rel = path.relative_to(ROOT).as_posix()
        if path.name == '__init__.py':
            continue
        inventory[rel] = {'sha256': digest(path), 'symbols': symbols(path),
                          'role': FILE_ROLES.get(rel, '문서 생성 및 점검 보조 도구')}
    tests = sorted(p.relative_to(ROOT).as_posix() for p in (ROOT / 'tests').rglob('test_*.py'))
    for _, paths, _ in TEST_GROUPS:
        for path in paths:
            if path not in tests:
                raise ValueError(f'Test reference does not exist: {path}')
    def git(*args):
        return subprocess.run(['git', *args], cwd=ROOT, capture_output=True, text=True,
                              encoding='utf-8', timeout=10, check=True).stdout.strip()
    source_paths = set(atlas['sources']) | set(inventory)
    source_paths |= set(tests)
    source_paths |= {'docs/config_schema.md', 'docs/model.md',
                     'scripts/verify_code_guide.ps1'}
    hashes = {name: digest(ROOT / name) for name in sorted(source_paths)}
    aggregate = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    return atlas, {'reference_date': '2026-11-28',
                   'generated_at': datetime.now().astimezone().isoformat(timespec='seconds'),
                   'commit': git('rev-parse', 'HEAD'),
                   'dirty': bool(git('status', '--porcelain', '--untracked-files=no')),
                   'source_digest': aggregate, 'sources': hashes, 'inventory': inventory,
                   'tests': tests, 'atlas_generated_utc': atlas['generated_utc'],
                   'atlas_sha256': digest(atlas_path)}


def set_run(run, size=None, bold=None, code=False, color='000000'):
    run.font.name = CODE_FONT if code else FONT
    run.font.color.rgb = RGBColor.from_string(color)
    if size is not None:
        run.font.size = Pt(size)
    if bold is not None:
        run.bold = bold
    rf = run._element.get_or_add_rPr().get_or_add_rFonts()
    for attr in ('ascii', 'hAnsi', 'cs'):
        rf.set(qn('w:' + attr), CODE_FONT if code else FONT)
    rf.set(qn('w:eastAsia'), FONT)


def text_runs(paragraph, text, size=None):
    # Backticks in the authoring source identify identifiers, never appear in Word.
    for i, chunk in enumerate(re.split(r'`([^`]+)`', str(text))):
        set_run(paragraph.add_run(chunk), size=size, code=bool(i % 2))


def ptext(doc, text, style=None, size=None):
    p = doc.add_paragraph(style=style)
    text_runs(p, text, size)
    return p


def bookmark(p, name, bid):
    start, end = OxmlElement('w:bookmarkStart'), OxmlElement('w:bookmarkEnd')
    start.set(qn('w:id'), str(bid)); start.set(qn('w:name'), name)
    end.set(qn('w:id'), str(bid))
    p._p.insert(0, start); p._p.append(end)


def hyperlink(p, text, target=None, anchor=None, size=9):
    h = OxmlElement('w:hyperlink')
    if anchor:
        h.set(qn('w:anchor'), anchor)
    else:
        rid = p.part.relate_to(target, RT.HYPERLINK, is_external=True)
        h.set(qn('r:id'), rid)
    run = OxmlElement('w:r'); props = OxmlElement('w:rPr')
    fonts = OxmlElement('w:rFonts')
    for attr, value in [('ascii', CODE_FONT), ('hAnsi', CODE_FONT), ('eastAsia', FONT)]:
        fonts.set(qn('w:' + attr), value)
    props.append(fonts)
    sz = OxmlElement('w:sz'); sz.set(qn('w:val'), str(int(size * 2))); props.append(sz)
    color = OxmlElement('w:color'); color.set(qn('w:val'), '244D73'); props.append(color)
    run.append(props); t = OxmlElement('w:t'); t.text = text; run.append(t); h.append(run); p._p.append(h)


def field(p, instruction):
    f = OxmlElement('w:fldSimple'); f.set(qn('w:instr'), instruction)
    r = OxmlElement('w:r'); t = OxmlElement('w:t'); t.text = '1'; r.append(t); f.append(r); p._p.append(f)


def source_para(doc, refs, snap):
    p = doc.add_paragraph(style='Source')
    set_run(p.add_run('구현 위치  '), size=8.2)
    for i, reference in enumerate(refs):
        filename, _, symbol = reference.partition('::')
        path = ROOT / filename
        if not path.is_file():
            raise ValueError(f'Unknown source {filename}')
        label = filename
        if symbol:
            record = snap['inventory'].get(filename, {}).get('symbols', {}).get(symbol)
            if record is None:
                raise ValueError(f'Unknown symbol {reference}')
            label += f' · {symbol} · L{record["line"]}'
        if i:
            set_run(p.add_run('\n'), size=8.2)
        hyperlink(p, label, os.path.relpath(path, OUT).replace('\\', '/'), size=8.2)
    return p


def table(doc, headers, rows, widths=None, size=9.4):
    t = doc.add_table(rows=1, cols=len(headers)); t.autofit = False
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    section = doc.sections[-1]
    usable = (section.page_width-section.left_margin-section.right_margin)/36000
    widths = widths or [usable / len(headers)] * len(headers)
    for col, width in zip(t.columns, widths):
        col.width = Mm(width)
    pr = t._tbl.tblPr
    borders = OxmlElement('w:tblBorders')
    for side in ('top', 'left', 'bottom', 'right', 'insideH', 'insideV'):
        e = OxmlElement('w:' + side); e.set(qn('w:val'), 'single'); e.set(qn('w:sz'), '4')
        e.set(qn('w:color'), BORDER); borders.append(e)
    pr.append(borders)
    margins = OxmlElement('w:tblCellMar')
    for side, value in [('top', '85'), ('left', '100'), ('bottom', '85'), ('right', '100')]:
        e = OxmlElement('w:' + side); e.set(qn('w:w'), value); e.set(qn('w:type'), 'dxa'); margins.append(e)
    pr.append(margins)
    all_rows = [headers] + list(rows)
    for ri, values in enumerate(all_rows):
        row = t.rows[0] if ri == 0 else t.add_row()
        trpr = row._tr.get_or_add_trPr(); trpr.append(OxmlElement('w:cantSplit'))
        if ri == 0:
            trpr.append(OxmlElement('w:tblHeader'))
        for ci, (cell, value, width) in enumerate(zip(row.cells, values, widths)):
            cell.width = Mm(width); cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            cp = cell._tc.get_or_add_tcPr()
            if ri == 0 or ri % 2 == 0:
                shading = OxmlElement('w:shd'); shading.set(qn('w:fill'), PALE if ri == 0 else 'F7F9FB'); cp.append(shading)
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(0); p.paragraph_format.line_spacing = 1.08
            p.paragraph_format.keep_with_next = False
            p.paragraph_format.widow_control = True
            text_runs(p, value, size=size)
            if ri == 0:
                for r in p.runs:
                    r.bold = True
            if width < 25:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    doc.add_paragraph().paragraph_format.space_after = Pt(0)
    return t


def page_section(doc, landscape=False, first=False, a3=False):
    if first:
        sec = doc.sections[0]
    else:
        sec = doc.add_section(WD_SECTION_START.NEW_PAGE)
    sec.orientation = WD_ORIENT.LANDSCAPE if landscape else WD_ORIENT.PORTRAIT
    sec.page_width, sec.page_height = ((Mm(420), Mm(297)) if a3 else (Mm(297), Mm(210))) if landscape else (Mm(210), Mm(297))
    sec.left_margin = sec.right_margin = Mm(18)
    sec.top_margin = Mm(17); sec.bottom_margin = Mm(17)
    sec.header_distance = Mm(7); sec.footer_distance = Mm(8)
    return sec


def setup(doc):
    page_section(doc, first=True)
    for name, size in [('Normal', 10.5), ('Title', 22), ('Heading 1', 16), ('Heading 2', 12),
                       ('Heading 3', 10.5), ('Caption', 9)]:
        style = doc.styles[name]; style.font.name = FONT; style.font.size = Pt(size)
        style.font.color.rgb = RGBColor(0, 0, 0)
        rf = style.element.get_or_add_rPr().get_or_add_rFonts()
        for attr in ('ascii', 'hAnsi', 'eastAsia', 'cs'):
            rf.set(qn('w:' + attr), FONT)
        for tag in ('color', 'rFonts'):
            el = style.element.rPr.find(qn('w:' + tag))
            if el is not None:
                for key in list(el.attrib):
                    if 'theme' in key.lower():
                        del el.attrib[key]
        style.paragraph_format.space_after = Pt(6)
        style.paragraph_format.line_spacing = 1.12
        if name.startswith('Heading'):
            style.paragraph_format.space_before = Pt(10)
            style.paragraph_format.keep_with_next = True
        for border in style.element.xpath('.//w:pBdr'):
            border.getparent().remove(border)
    doc.styles['Title'].paragraph_format.space_after = Pt(12)
    doc.styles['Normal'].paragraph_format.widow_control = True
    from docx.enum.style import WD_STYLE_TYPE
    for name, size in [('Source', 8.2), ('Code', 9.5)]:
        st = doc.styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
        st.base_style = doc.styles['Normal']; st.font.size = Pt(size)
        st.paragraph_format.space_after = Pt(5)
        st.paragraph_format.line_spacing = 1.04
    p = doc.sections[0].footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    set_run(p.add_run('HTGR 코드 구조  '), size=8)
    field(p, 'PAGE'); set_run(p.add_run(' / '), size=8); field(p, 'NUMPAGES')
    settings = doc.settings.element
    update = OxmlElement('w:updateFields'); update.set(qn('w:val'), 'true'); settings.append(update)
    doc.core_properties.title = TITLE
    doc.core_properties.subject = 'S0 코드의 모듈 책임 실행 순서 상태와 residual 및 노드 대응'
    doc.core_properties.author = ''; doc.core_properties.last_modified_by = ''
    doc.core_properties.comments = ''


def diagram(kind, path):
    scale = 3
    width, height = {'architecture': (1120, 520), 'lifecycle': (1000, 635), 'residual': (1000, 550),
                     'solver': (1000, 730)}[kind]
    im = Image.new('RGB', (width*scale, height*scale), 'white'); d = ImageDraw.Draw(im)
    fontpath = Path(os.environ.get('WINDIR', 'C:/Windows')) / 'Fonts/malgun.ttf'
    boldpath = fontpath.with_name('malgunbd.ttf')
    font = ImageFont.truetype(str(fontpath), 19*scale)
    small = ImageFont.truetype(str(fontpath), 17*scale)
    bold = ImageFont.truetype(str(boldpath), 21*scale)
    def line(points, arrow=True):
        pts = [(int(x*scale), int(y*scale)) for x,y in points]
        d.line(pts, fill='#45596A', width=2*scale, joint='curve')
        if arrow:
            (x0,y0),(x,y)=pts[-2:]; a=math.atan2(y-y0,x-x0)
            tri=[(x,y),(x-11*scale*math.cos(a-.42),y-11*scale*math.sin(a-.42)),
                 (x-11*scale*math.cos(a+.42),y-11*scale*math.sin(a+.42))]
            d.polygon(tri,fill='#45596A')
    def label(x,y,text,f=small):
        d.multiline_text((int(x*scale),int(y*scale)), text, fill='#000000', font=f,
                         anchor='mm', align='center', spacing=5*scale)
    def box(x,y,w,h,title,sub='',fill='#EFF4F8'):
        d.rectangle((x*scale,y*scale,(x+w)*scale,(y+h)*scale), fill=fill,outline='#8B9CAB',width=2*scale)
        label(x+w/2,y+h*.37 if sub else y+h/2,title,bold)
        if sub: label(x+w/2,y+h*.71,sub,small)
    if kind == 'architecture':
        box(25,25,245,100,'입력','config  /  data')
        box(405,25,300,100,'실행과 조립','main  /  system')
        box(850,25,245,100,'수치해석','solvers')
        box(405,220,300,100,'장치와 연결 residual','models  /  connections')
        box(25,220,245,100,'공통 규칙','interfaces')
        box(850,220,245,100,'물리 함수','physics')
        box(405,415,300,90,'판정과 결과 저장','validation  /  simulation')
        line([(270,75),(405,75)]); label(337,55,'입력값')
        line([(705,75),(850,75)]); label(775,54,'풀이 요청')
        line([(555,125),(555,220)]); label(628,174,'객체 생성')
        line([(270,270),(405,270)]); label(337,244,'상태·포트')
        line([(705,270),(850,270)]); label(775,244,'함수 호출')
        line([(970,125),(970,165),(728,165),(728,243),(705,243)]); label(840,150,'같은 trial의 residual 평가')
        line([(455,320),(455,415)]); label(377,363,'상태·출력')
        line([(1095,75),(1110,75),(1110,460),(705,460)]); label(930,440,'수용한 해 전달')
        label(188,406,'화살표는 주요 전달과 호출 관계\n폴더의 모든 import를 뜻하지 않음',small)
    elif kind == 'lifecycle':
        steps=[('1  입력 읽기와 검사','load_inputs  /  settings_from_scenario'),
               ('2  정상용 시스템 조립','build_system(mode="steady")'),
               ('3  정상 Newton 풀이','solve_steady'),
               ('4  과도 시스템 재조립과 상태 전달','verify_steady  /  transfer_state'),
               ('5  유지 적분 또는 생략','run_hold  /  --no-hold'),
               ('6  수지와 판정 및 결과 저장','summary  /  numerical_checks  /  write_outputs')]
        for i,(title,sub) in enumerate(steps):
            y=15+i*103; box(90,y,650,79,title,sub)
            if i<5: line([(415,y+79),(415,y+103)])
        label(870,75,'형상·운전·시나리오\n가정·보정 파일')
        label(870,180,'상태와 residual\n포트·열링크')
        label(870,282,'모든 상태의\n시간미분을 0으로 설정')
        label(870,385,'U 고정·질량식 복원\n이름으로 상태 매핑')
        label(870,488,'일치 초기화 후\n전역 DAE 시간 적분')
        label(870,590,'CSV 두 개\n메타데이터 JSON')
    elif kind == 'residual':
        box(55,25,890,80,'현재 trial과 Registry','t  /  읽기 전용 y와 ydot  /  상태 키')
        box(55,165,480,85,'장치 사이 열링크','ThermalLink → context.heat_rates')
        box(55,305,480,100,'장치 residual','Core  /  SG  /  Piping\nPlenum  /  Vessel 등')
        box(655,305,290,100,'연결 residual','StreamJunction\ny와 Registry 참조')
        box(200,460,600,75,'전역 residual과 메타데이터','F  /  residual IDs  /  scales')
        line([(295,105),(295,165)])
        line([(295,250),(295,305)])
        line([(800,105),(800,305)])
        label(650,195,'연결에는 상태 키 전달')
        line([(295,405),(295,460)])
        line([(800,405),(800,440),(700,440),(700,460)])
    else:
        steps=[('1  일치 초기화와 사전 검사','consistent_initialize  /  preflight'),
               ('2  다음 시각과 BDF 차수 선택','현재 수용 시점의 이력 사용'),
               ('3  상태 예측과 Newton 보정','F(t, y, ydot) 반복 평가'),
               ('4  국소 오차 평가','가중 RMS 오차가 1 이하인지 확인'),
               ('5  해를 수용하고 이력 갱신','수용한 상태·변화율·통계만 저장'),
               ('6  종료 또는 다음 단계','종료 시각까지 간격과 차수 조절')]
        for i,(title,sub) in enumerate(steps):
            y=20+i*115; box(55,y,620,85,title,sub)
            if i<5:line([(365,y+85),(365,y+115)])
        box(745,250,230,90,'실패 시 재시도','시간 간격 축소',fill='#F7F7F7')
        line([(675,292),(745,292)])
        line([(675,407),(860,407),(860,340)])
        line([(860,250),(860,177),(675,177)])
        label(830,445,'연속 실패 시 차수 감소\n한도 초과 시 예외 종료')
        line([(675,637),(714,637),(714,157),(675,157)])
        label(835,620,'수용 후에도\n종료 전이면 반복')
    im.save(path)


def render_block(doc, block, snap, atlas):
    kind, *args = block
    if kind == 'p':
        ptext(doc, args[0])
    elif kind == 'h':
        doc.add_heading(args[0], 2)
    elif kind == 'table':
        table(doc, *args)
    elif kind == 'code':
        ptext(doc, '`' + args[0] + '`', style='Code')
    elif kind == 'eq':
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p._p.append(to_omml(args[0]))
    elif kind == 'source':
        source_para(doc, args, snap)
    elif kind == 'figure':
        path = OUT / 'assets' / (args[0] + '.png'); diagram(args[0], path)
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        shape = p.add_run().add_picture(str(path), width=Mm(args[2] if len(args)>2 else 172))
        shape._inline.docPr.set('descr', args[1])
        ptext(doc, args[1], 'Caption')
    elif kind == 'counts':
        table(doc, ['조건', '시스템', '미지수', '미분', '대수', 'residual'],
              [[r['case'],r['phase'],r['states'],r['differential'],r['states']-r['differential'],r['residuals']]
               for r in atlas['counts']], [54,24,24,24,24,24])
    elif kind == 'tests':
        for title, paths, explanation in TEST_GROUPS:
            doc.add_heading(title, 2); ptext(doc, explanation)
            source_para(doc, paths, snap)
    elif kind == 'toc':
        for target, title in args[0]:
            p = doc.add_paragraph(); hyperlink(p,title,anchor=target,size=10.5)
            set_run(p.add_run('    '),size=10.5); field(p, f'PAGEREF {target} \\h')
    else:
        raise ValueError(kind)


def node_rows(atlas):
    order = ['100','110','120','130','140','150','200','210','220','230','240','300','310','320','330','340','350',
             '500','930','400','410','420','900','910','920',*[f'HS-{i:02d}' for i in range(1,15)],'GLOBAL']
    nodes = {n['ID']: n for n in atlas['nodes']}
    rows = []
    for nid in order:
        n = nodes[nid]; inst = n['instance']; status = f"단독 {n['core_benchmark']}\n폐루프 {n['system_loop']}"
        keys = sorted({re.sub(r'\[[0-9,]+\]$', '', v['ID']) for v in atlas['variables']
                       if v['condition']=='system_loop' and v['phase']=='과도'
                       and v['kind'] in ('미분 상태','대수 상태') and nid in v['node'].split('/')})
        primary = [k for k in keys if '.helium_' not in k]
        priority = {'h_he':0, 'm_dot_fluid_face':1, 'p_fluid_cell':2, 'T':3, 'T_block':4, 'T_fuel':5}
        primary.sort(key=lambda k: (0 if k.startswith(inst+'.') else 1, priority.get(k.rsplit('.',1)[-1],6), k))
        state = ', '.join(k.removeprefix(inst+'.') for k in primary[:6])
        if len(primary)>6: state += ' 등'
        if any('.helium_' in k for k in keys): state += '\n유체 포트는 ports() 참조'
        if nid == '100': impl='models/compressor/compressor.py\nCompressor.residual'; note='유량 지정과 heat input\n유체 체적 없음'
        elif n['model']=='branch' or nid=='350':
            impl='models/plenum/plenum.py\nPlenum.residual'
            note='열린 무손실 밸브 대용' if nid=='350' else '0D 혼합 체적'
        elif n['model']=='pipe': impl='models/piping/piping.py\nPiping.residual'; note='cell enthalpy (h)와 압력\n면 유량'
        elif nid in ('200','210','220'): impl='models/core/fluid.py\nParallelChannelCoreFluid.residual'; note='Core 하나의 3유로\n입출구 포트 공유'
        elif nid in ('310','320'): impl='models/heat_exchanger/helium_side.py\nSGHeliumSide → Piping.residual_with_heat'; note='sg.helium 하나의 9셀\n310 1셀 / 320 8셀'
        elif nid=='500': impl='models/heat_exchanger/secondary_side.py\nFixedTemperatureWaterSink'; note='정상 U_overall 대수 1개\n과도는 상태 없이 U 고정'; state='정상 sg.secondary.U_overall\n과도 독립 상태 없음'
        elif nid=='930': inst='BuiltSystem.parts["rccs"]\nRCCS0Sink'; impl='models/rccs/rccs.py\nRCCS0Sink.link'; note='고정 heat sink\nThermalLink로 RPV에 연결'; state='독립 상태 없음'
        elif nid=='HS-07': impl='models/vessel/vessel.py\nVessel.residual'; note='축방향 RPV 온도\n내외면은 같은 상태'
        elif nid in ('HS-01','HS-02','HS-03','HS-04','HS-05','HS-06','HS-08'):
            impl='models/core/solid.py\nUnitCellCoreSolid.residual'
            if nid in ('HS-01','HS-02'): note='컴팩트와 블록 온도\n비연료 셀은 HS-08로도 표시'
            elif nid in ('HS-03','HS-04','HS-05'): note='반사체의 축 및 반경 온도'
            elif nid=='HS-06': note='배럴 온도\nbarrel_riser 열링크'
            else:
                note='HS-01 및 HS-02와 상태 공유\n독립 상태 추가 없음'
                state='average.T_block과 hot.T_block의 비연료 셀'
        elif nid=='HS-12':
            inst='sg.wall\nNoStorageWall'; impl='models/heat_exchanger/wall.py\nNoStorageWall.residual'
            status='단독 영역 밖\n폐루프 무축열 대체'; state='독립 상태 없음'; note='설계 전열관에 대응\n벽 순 열전달률 0 확인'
        elif nid=='GLOBAL':
            inst='p_sys'; impl='system/boundaries.py / models/plenum/plenum.py'; state='p_sys [Pa]'; note='단독 FixedSystemPressure\n폐루프 lower_plenum 단일 소유'
        else:
            inst='실행 객체 없음'; impl='config/geometry.yaml\n설계 항목'; state='독립 상태 없음'; note='설계 항목만 존재' if nid.startswith('HS') else '현재 S0 계산 영역 밖'
            if nid in ('HS-09','HS-10','HS-11'): note='영역 안에서는 단열 가정'
        rows.append([nid+'\n'+n['name'], inst+'\n'+(state or '키는 해당 구현의 register 참조'), impl, status, note])
    return rows


def add_appendices(doc, atlas, snap):
    rows = node_rows(atlas)
    for batch in range(4):
        page_section(doc, landscape=True, a3=True)
        p = doc.add_heading('부록 A 노드와 코드 대응' + (f' {batch+1}' if batch else ''), 1)
        if batch == 0: bookmark(p, 'appendix_nodes', 80)
        ptext(doc, '단독은 core_benchmark, 폐루프는 system_loop이다. 상태 키는 과도 시스템 기준이며 U 보정 상태는 따로 표시한다. '
              '같은 객체가 여러 노드에 나타나도 상태와 체적은 한 번만 등록한다. 대표 상태는 객체 이름 접두어와 배열 첨자를 생략했다.', size=9.5)
        table(doc, ['노드', '실행 객체와 대표 상태', '구현 파일과 진입점', '조건별 사용', '대응 관계'],
              rows[batch*10:(batch+1)*10], [43,102,105,53,81], size=9.5)
    groups = [('실행과 조립', ['main.py'] + [p for p in snap['inventory'] if p.startswith('system/')]),
              ('인터페이스', [p for p in snap['inventory'] if p.startswith('interfaces/')]),
              ('노심 모델', [p for p in snap['inventory'] if p.startswith('models/core/')]),
              ('유로와 열경계 모델', [p for p in snap['inventory'] if p.startswith('models/') and not p.startswith(('models/core/','models/heat_exchanger/'))]),
              ('열교환기 모델', [p for p in snap['inventory'] if p.startswith('models/heat_exchanger/')]),
              ('물리 함수', [p for p in snap['inventory'] if p.startswith('physics/')]),
              ('솔버와 검증', [p for p in snap['inventory'] if p.startswith(('solvers/','validation/'))]),
              ('예제와 문서 도구', [p for p in snap['inventory'] if p.startswith(('examples/','scripts/'))])]
    page_section(doc, landscape=True, a3=True)
    p = doc.add_heading('부록 B 파일과 정의 색인', 1)
    bookmark(p, 'appendix_files', 81)
    ptext(doc, '파일의 클래스와 함수 정의를 시작 행과 함께 수록한다. 클래스 이름 뒤의 같은 문단은 메서드 목록이며 '
          '점 표기는 중첩 함수다. 같은 이름의 재정의는 @행 번호로 구분한다. 밑줄 이름은 내부 보조 구현이다. '
          '__init__.py의 패키지 재노출은 생략한다.', size=9.5)
    records=[]
    for gi,(title, paths) in enumerate(groups):
        for path in paths:
            item=snap['inventory'][path]
            # Class groups stay readable while retaining every nested definition.
            groups_of_defs = []
            last_top_kind = None
            for name, record in item['symbols'].items():
                if '.' not in name:
                    value = f"{name} [{record['line']}]"
                    if record['kind'] == 'function' and last_top_kind == 'function':
                        groups_of_defs[-1] += '; ' + value
                    else:
                        groups_of_defs.append(value)
                    last_top_kind = record['kind']
                else:
                    # Methods share a class heading; nested free-function helpers
                    # retain their parent name within the grouped function list.
                    relative = name.split('.', 1)[1] if last_top_kind == 'class' else name
                    groups_of_defs[-1] += f"; {relative} [{record['line']}]"
            defs='\n'.join(groups_of_defs) or '실행 함수 정의 없음'
            records.append([path, item['role'], defs])
    table(doc, ['파일', '역할과 현재 사용', '클래스 함수 및 시작 행'], records, [68,83,233], size=9.3)
    page_section(doc)
    p=doc.add_heading('부록 C 기준 파일과 문서 갱신',1);bookmark(p,'appendix_sources',82)
    ptext(doc, f"기준일은 {snap['reference_date']}이다. Git {snap['commit'][:12]}를 기반으로 한 수정 작업 사본을 설명한다. "
          '커밋 번호만으로 현재 내용을 복원할 수 없으므로 파일별 SHA256을 code_guide_manifest.json에 함께 기록한다.')
    table(doc,['항목','식별 정보'],[
        ['검토 코드',snap['commit']],['소스 묶음 SHA256',snap['source_digest']],
        ['코드 색인',f"Python 구현 파일 {len(snap['inventory'])}개 / 시험 파일 {len(snap['tests'])}개"],
        ['노드 대응','설계 번호 25개 + 열구조체 14개 + 공유 압력 1개'],
        ['노드 자료','outputs/model_atlas/model_atlas.json\n기록된 소스 SHA256과 현재 파일 일치 확인'],
        ['수치 검증 기록','docs/model.md#검증-기록과-한계\n실행 조건과 코드 지문이 일치하는 기록의 범위로 해석']
    ],[39,135],size=9.2)
    doc.add_heading('관련 문서',2)
    for filename, desc in [('docs/model.md','모델 가정·개발 구조·검증 기록'),
                           ('docs/config_schema.md','YAML 입력 규칙과 가정 및 보정 파일'),
                           ('docs/model_review/HTGR_모델_노드_통합점검.docx','노드별 연결 변수 형상과 편집 가능한 수식')]:
        p=doc.add_paragraph(); hyperlink(p, filename, os.path.relpath(ROOT/filename,OUT).replace('\\','/'),size=9)
        set_run(p.add_run('  '+desc),size=9.5)
    doc.add_heading('갱신 순서',2)
    ptext(doc,'코드 또는 입력을 바꾸면 먼저 노드 자료를 갱신한다. 설명의 의미 변화는 code_guide_content.py에 반영하고, '
          'build_code_guide.py로 본문과 색인을 다시 생성한다. 행 번호와 파일 지문은 생성할 때 갱신된다. '
          'verify_code_guide.ps1로 페이지 필드를 갱신하고 Word 출력의 행 분할과 페이지 배치를 확인한다.')
    ptext(doc,'자동 추출은 이름과 위치 및 상태 대응을 확인한다. 함수의 의도와 호출 관계 설명은 코드 변경 때 함께 검토해야 한다. '
          '이번 문서 생성은 해석을 재실행하지 않으며 기존 검증 결과를 새 코드의 합격 판정으로 대체하지 않는다.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/FILENAME)
    args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'assets').mkdir(exist_ok=True)
    atlas,snap=snapshot();doc=Document();setup(doc)
    for i,page in enumerate(PAGES):
        if i:
            desired=bool(page.get('landscape'))
            current=doc.sections[-1].orientation==WD_ORIENT.LANDSCAPE
            if desired!=current:
                page_section(doc,landscape=desired)
        title=doc.add_paragraph(page['title'],'Title' if i==0 else 'Heading 1')
        if i and desired==current:
            title.paragraph_format.page_break_before=True
        bookmark(title,page['id'],i+1)
        for block in page['blocks']:
            render_block(doc,block,snap,atlas)
    add_appendices(doc,atlas,snap)
    args.output.parent.mkdir(parents=True,exist_ok=True);doc.save(args.output)
    snap['document']=str(args.output.resolve());snap['document_sha256']=digest(args.output)
    snap['content_pages']=len(PAGES);snap['node_rows']=len(atlas['nodes'])
    snap['generation_checks']={'atlas_sources_match':True,'test_references_exist':True,
                               'source_symbols_exist':True,'node_ids_unique':len(set(n['ID'] for n in atlas['nodes']))==40}
    (args.output.parent/'code_guide_manifest.json').write_text(json.dumps(snap,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'document':str(args.output),'content_pages':len(PAGES),
                      'indexed_files':len(snap['inventory']),'node_rows':len(atlas['nodes'])},ensure_ascii=False))


if __name__=='__main__':
    main()
