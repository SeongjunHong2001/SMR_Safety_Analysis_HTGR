"""Native editable Word math for the LaTeX subset used in the node review.

Parse structure to MathML, then use Office's installed MML2OMML stylesheet.
Unsupported commands fail instead of silently becoming text or pictures.
"""
from pathlib import Path
import re

from lxml import etree as ET

MML = 'http://www.w3.org/1998/Math/MathML'
OMML = 'http://schemas.openxmlformats.org/officeDocument/2006/math'
TOKENS = re.compile(r'\\[A-Za-z]+|\\.|\d+(?:\.\d+)?|[^\s]')
GREEK = dict(alpha='α', beta='β', gamma='γ', delta='δ', epsilon='ε', varepsilon='ε',
             eta='η', theta='θ', kappa='κ', lambda_='λ', mu='μ', nu='ν', xi='ξ',
             pi='π', rho='ρ', sigma='σ', tau='τ', phi='φ', varphi='φ', chi='χ',
             psi='ψ', omega='ω', Gamma='Γ', Delta='Δ', Theta='Θ', Lambda='Λ',
             Xi='Ξ', Pi='Π', Sigma='Σ', Phi='Φ', Psi='Ψ', Omega='Ω')
GREEK['lambda'] = GREEK.pop('lambda_')
OPS = {'sum':'∑','prod':'∏','int':'∫','partial':'∂','nabla':'∇','infty':'∞',
       'cdot':'·','times':'×','pm':'±','mp':'∓','le':'≤','leq':'≤','ge':'≥','geq':'≥',
       'ne':'≠','neq':'≠','approx':'≈','equiv':'≡','in':'∈','notin':'∉',
       'to':'→','rightarrow':'→','leftarrow':'←','leftrightarrow':'↔','ldots':'…','cdots':'⋯',
       'forall':'∀','vert':'|','lvert':'|','rvert':'|','prime':'′'}


def tag(name, *children, text=None, **attributes):
    e = ET.Element(f'{{{MML}}}{name}', **attributes)
    e.extend(children)
    if text is not None: e.text = text
    return e


class Parser:
    def __init__(self, latex):
        self.tokens = TOKENS.findall(latex)
        self.pos = 0

    def peek(self):
        return self.tokens[self.pos] if self.pos < len(self.tokens) else None

    def take(self):
        token = self.peek()
        if token is None: raise ValueError('Unexpected end of equation')
        self.pos += 1
        return token

    def group(self):
        if self.peek() != '{': return self.atom()
        self.take()
        result = self.sequence('}')
        if self.take() != '}': raise ValueError('Unclosed equation group')
        return result

    def raw_group(self):
        if self.take() != '{': raise ValueError('Expected text group')
        out, depth = [], 1
        while depth:
            token = self.take()
            if token == '{': depth += 1
            elif token == '}': depth -= 1
            if depth: out.append(token)
        return ''.join(out)

    def atom(self):
        token = self.take()
        if token == '{':
            result = self.sequence('}')
            assert self.take() == '}'
            return result
        if token in ('}', '^', '_'): raise ValueError(f'Unexpected token {token}')
        if token.startswith('\\'):
            command = token[1:]
            if command in ('left','right','big','Big','bigg','Bigg'):
                return self.atom()
            if command in (',',';',':','!','quad','qquad',' '):
                return tag('mspace',width='0.18em')
            if command in ('{','}','_','%','|'):
                return tag('mo',text=command)
            if command in GREEK: return tag('mi',text=GREEK[command])
            if command in OPS: return tag('mo',text=OPS[command])
            if command == 'frac': return tag('mfrac',self.group(),self.group())
            if command == 'sqrt': return tag('msqrt',self.group())
            if command in ('dot','ddot','bar','hat','tilde'):
                mark={'dot':'˙','ddot':'¨','bar':'¯','hat':'^','tilde':'~'}[command]
                return tag('mover',self.group(),tag('mo',text=mark),accent='true')
            if command in ('mathrm','operatorname','text'):
                return tag('mi' if command != 'text' else 'mtext',text=self.raw_group(),mathvariant='normal')
            if command in ('mathcal','mathbf'):
                return tag('mi',text=self.raw_group(),mathvariant='script' if command=='mathcal' else 'bold')
            if command in ('ln','log','exp','tanh','sin','cos','max','min','acosh'):
                return tag('mi',text=command,mathvariant='normal')
            raise ValueError(f'Unsupported LaTeX command: {token}')
        if re.fullmatch(r'\d+(?:\.\d+)?',token): return tag('mn',text=token)
        return tag('mi' if token.isalpha() else 'mo',text=token)

    def sequence(self, until=None):
        nodes=[]
        while self.peek() is not None and self.peek()!=until:
            atom=self.atom()
            sub=sup=None
            while self.peek() in ('_', '^'):
                token=self.take()
                value=self.group()
                if token=='_':
                    if sub is not None: raise ValueError('Repeated subscript')
                    sub=value
                else:
                    if sup is not None: raise ValueError('Repeated superscript')
                    sup=value
            large = ''.join(atom.itertext()) in ('∑','∏','∫')
            if sub is not None and sup is not None:
                atom=tag('munderover' if large else 'msubsup',atom,sub,sup)
            elif sub is not None: atom=tag('munder' if large else 'msub',atom,sub)
            elif sup is not None: atom=tag('mover' if large else 'msup',atom,sup)
            nodes.append(atom)
        return tag('mrow',*nodes)


_TRANSFORM = None


def office_stylesheet():
    candidates=[Path('C:/Program Files/Microsoft Office/root/Office16/MML2OMML.XSL'),
                Path('C:/Program Files (x86)/Microsoft Office/root/Office16/MML2OMML.XSL')]
    return next((p for p in candidates if p.is_file()),None)


def to_omml(latex):
    global _TRANSFORM
    if _TRANSFORM is None:
        path=office_stylesheet()
        if path is None: raise FileNotFoundError('Office MML2OMML.XSL is required for native math')
        _TRANSFORM=ET.XSLT(ET.parse(str(path)))
    parser=Parser(latex)
    root=tag('math',parser.sequence(),display='block')
    if parser.peek() is not None: raise ValueError('Unparsed equation content')
    result=_TRANSFORM(root).getroot()
    if result.tag != f'{{{OMML}}}oMath':
        match=result.find(f'.//{{{OMML}}}oMath')
        if match is None: raise ValueError('Office stylesheet did not produce an equation')
        result=match
    return result
