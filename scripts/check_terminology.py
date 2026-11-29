"""Check prose in source files and generated documents against the terminology guide."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
from xml.etree import ElementTree
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
SKIP = {'.git', '.venv', 'venv', 'node_modules', '__pycache__', '.pytest_cache'}
TEXT = {'.py', '.md', '.txt', '.json', '.yaml', '.yml', '.csv', '.mjs', '.ps1', '.toml'}
# Unicode escapes keep the checker's own diagnostic patterns out of prose searches.
PATTERNS = [
    re.compile(r'\uc794\ucc28|\uacc4\uc57d|\uc785\uc5f4|\uc0dd\uc0b0|\ube44?\uc5d4\ud0c8\ud53c'),
    re.compile(r'\uc218\uc5f4|\uc5f4\uce68\uc6d0|\ud3d0\ud569|(?<![발방전])\uc5f4\ub960'),
    re.compile(r'(?<![가-힣])\uacc4(?=(?:[은는이가을를의와과도에로]|[\s,.;·]|$))'),
    re.compile(r'\uc2dc\uc2a4\ud15c(?:[는가를와]|로)|\uc778\ud130\ud398\uc774\uc2a4 \uc815\uc758[과을은]'),
    re.compile(r'heat sink(?:[은을과]|이(?!다|면|며|고|라|었|니)|으로)'),
    re.compile(r'\b(?:math|aggregation|equation|diagnostic) \x63ontract\b|\b\x63ontract (?:only|implemented)\b', re.I),
]


def document_text(path: Path, pdf: bool):
    """Yield logical text units; JSON escapes and Office run boundaries are decoded."""
    if path.suffix.lower() in TEXT:
        raw = path.read_bytes()
        encoding = 'utf-16' if raw.startswith((b'\xff\xfe', b'\xfe\xff')) else 'utf-8-sig'
        text = raw.decode(encoding)
        if path.suffix.lower() == '.json':
            text = json.dumps(json.loads(text), ensure_ascii=False)
        yield from enumerate(text.splitlines(), 1)
    elif path.suffix.lower() in {'.docx', '.xlsx'}:
        with ZipFile(path) as package:
            for name in package.namelist():
                if not name.endswith('.xml'):
                    continue
                tree = ElementTree.fromstring(package.read(name))
                local = lambda e: e.tag.rsplit('}', 1)[-1]
                # Paragraphs/cells join split runs without joining adjacent records.
                units = [e for e in tree.iter() if local(e) in {'p', 'si', 'c'}]
                for index, element in enumerate(units or [tree], 1):
                    yield f'{name}:{index}', ''.join(element.itertext())
    elif pdf and path.suffix.lower() == '.pdf':
        from pypdf import PdfReader
        for index, page in enumerate(PdfReader(path).pages, 1):
            yield f'page {index}', page.extract_text() or ''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdf', action='store_true', help='Also inspect PDF text using pypdf.')
    args = parser.parse_args()
    findings = []
    errors = []
    checked = 0
    for path in sorted(ROOT.rglob('*')):
        if not path.is_file() or any(part in SKIP for part in path.relative_to(ROOT).parts):
            continue
        if path.suffix.lower() not in TEXT | {'.docx', '.xlsx'} | ({'.pdf'} if args.pdf else set()):
            continue
        checked += 1
        try:
            for location, text in document_text(path, args.pdf):
                for pattern in PATTERNS:
                    for match in pattern.finditer(text):
                        findings.append({'file': str(path.relative_to(ROOT)), 'location': location,
                                         'context': text[max(0, match.start()-30):match.end()+50]})
        except Exception as exc:
            errors.append({'file': str(path.relative_to(ROOT)), 'error': str(exc)})
    print(json.dumps({'files_checked': checked, 'findings': findings, 'errors': errors}, ensure_ascii=False, indent=2))
    return int(bool(findings or errors))


if __name__ == '__main__':
    raise SystemExit(main())
