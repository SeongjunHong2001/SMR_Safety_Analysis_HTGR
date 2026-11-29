"""Build a landscape node review with editable equations and no embedded images.

Run with the Codex document runtime Python after scripts/export_model.py.
One table row contains all connections, variables and equations for one node.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import re

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor
from lxml import etree as ET

from word_math import to_omml, OMML

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'docs/model_review'
ORDER=['100','110','120','130','140','150','200','210','220','230','240','300','310','320','330','340','350',
       '500','930','400','410','420','900','910','920',*[f'HS-{i:02d}' for i in range(1,15)],'GLOBAL']
NAMES=dict(zip(ORDER,['주순환기','순환기 출구','저온 환형관','RV 입구','상승관','상부 플레넘',
    '평균 유로','고온 유로','우회 유로','하부 플레넘','고온 덕트','SG 입구','SG FSH','SG EES',
    'SG 출구','SG 상승관','순환기 입구','SG 2차측','RCCS','SCHE 셸','SCS 순환기','SLSV','급수','주증기','SCS 냉각수',
    '평균 기둥','고온 기둥','내측 반사체','외측 교체반사체','영구 반사체','노심 배럴','RPV 측벽','비연료 블록',
    '하부 헤드','상부 헤드','덕트 벽','SG 전열관','SG 용기','SCHE 전열관','공유 압력']))
CORRELATION_LABELS={'헬륨 물성','헬륨 수송물성','압력손실','Churchill 마찰계수','대류 상관식',
                    '자연대류 보정','고체 열용량','인접 고체 전도','반경 전도','냉각공 벽 전도',
                    '간극 복사율과 He 열전도도'}


def fmt(value):
    if value is None: return '미정'
    if isinstance(value,bool): return str(value)
    if isinstance(value,(int,float)): return f'{value:.7g}'
    return str(value)


def compact_indices(indices):
    result=[]
    for i in sorted(set(indices)):
        if result and i==result[-1][-1]+1: result[-1].append(i)
        else: result.append([i])
    return ','.join(str(r[0]) if len(r)==1 else f'{r[0]}–{r[-1]}' for r in result)


def indexed_values(cells,field):
    """Compress equal consecutive values while retaining every cell index."""
    groups=[]
    for g in cells:
        if g[field] is None: continue
        value=fmt(g[field])
        if groups and groups[-1][1]==value and g['index']==groups[-1][0][-1]+1:
            groups[-1][0].append(g['index'])
        else: groups.append(([g['index']],value))
    return '; '.join(f"{compact_indices(indices)}: {value}" for indices,value in groups)


def make_records(data):
    nodes={n['ID']:n for n in data['nodes']}
    parameters={v['ID']:v.get('initial') for v in data['variables'] if v['condition']=='설정 원본'}
    grids=data['grid']
    by_state={g['state']:g for g in grids if g['state']}
    by_grid={g['ID']:g for g in grids}
    source_equations={e['ID']:e for e in data['equations'] if e['record_type']=='공통식'}
    records=[]
    def endpoint(value):
        if value in nodes: return {value}
        g=by_grid.get(value) or by_state.get(value)
        if g: return {g['node'],g.get('related_node','')} - {''}
        return set()

    for nid in ORDER:
        n=nodes[nid]
        cfg=json.loads(n['geometry'])
        gs=[g for g in grids if nid in g['node'].split('/') or g.get('related_node')==nid]
        r=dict(id=nid,name=n['name'],instance=n['instance'],status=f"노심 단독: {n['core_benchmark']}\n폐루프: {n['system_loop']}",
               connections=[],variables=[],equations=[],notes=[],sources=[],grid_ids=[g['ID'] for g in gs])
        def eq(label,*latex):
            r['equations'].append(dict(label=label,latex=list(latex)))
        def src(*ids):
            for eid in ids:
                location=source_equations[eid]['source']
                if location not in r['sources']: r['sources'].append(location)
        # All original hydraulic links are shown even when inactive.
        for c in data['connections']:
            if c['kind']=='설계 연결' and c['condition']=='system_loop' and nid in (c['from_id'],c['to_id']):
                line=f"{c['from_id']} → {c['to_id']} ({c['ID']})"
                status=c['note'].split(';')[0]
                if status in ('닫힘','영역 밖'): line+=f' [{status}]'
                if c['coefficient'] is not None: line+=f"; K 증분 {c['coefficient']:.6g}"
                r['connections'].append(line)
        thermal=defaultdict(int)
        for c in data['connections']:
            if c['kind'] not in ('고체 내부 열전달','노심 대류','우회 대류','축격자 열 매핑','RPV 축전도','RCCS 열경계','SG 열경계'):
                continue
            a,b=endpoint(c['from_id']),endpoint(c['to_id'])
            if nid in a:
                for other in b-{nid}: thermal[(other,c['kind'])]+=1
            if nid in b:
                for other in a-{nid}: thermal[(other,c['kind'])]+=1
        for (other,kind),count in thermal.items():
            # HS-08 shares the same block states and is not a separate thermal edge.
            if (nid in ('HS-01','HS-02') and other=='HS-08') or (nid=='HS-08' and other in ('HS-01','HS-02')): continue
            r['connections'].append(f"열: {other} ↔ {nid} · {kind} ({count}개 셀 대응)")
        # Runtime state keys grouped into arrays, rather than copied from the design registry.
        owned={g['state'] for g in gs}
        state_rows=[]
        for v in data['variables']:
            if v['condition']!='system_loop' or v['phase']!='정상' or v['kind'] not in ('미분 상태','대수 상태'): continue
            belongs=nid in v['node'].split('/') or v['ID'] in owned
            if nid=='HS-08': belongs=v['ID'] in owned
            if belongs: state_rows.append(v)
        groups={}
        for v in state_rows:
            match=re.search(r'\[(\d+)\]$',v['ID'])
            base=v['ID'][:match.start()] if match else v['ID']
            group=groups.setdefault(base,dict(indices=[],kind=v['kind'],unit=v['unit'],description=v['description']))
            if match: group['indices'].append(int(match[1]))
        port_groups=defaultdict(list)
        for key,g in groups.items():
            if re.search(r'\.helium_(inlet|outlet)\.',key):
                prefix,field=key.rsplit('.',1)
                port_groups[prefix].append((field,g['unit']))
                continue
            relative=key.removeprefix(n['instance']+'.')
            r['variables'].append(f"{relative}{'['+compact_indices(g['indices'])+']' if g['indices'] else ''} [{g['unit']}] · {g['kind'].replace(' 상태','')}")
        for prefix,fields in port_groups.items():
            r['variables'].append(prefix.removeprefix(n['instance']+'.')+' · 대수\n'+', '.join(f'{field} [{unit}]' for field,unit in fields))
        r['state_keys']=[v['ID'] for v in state_rows]
        r['variables'].insert(0,f"코드: {n['instance']}")
        cells=[g for g in gs if g['kind']!='유량 면']
        if cells:
            cell_groups=defaultdict(list)
            for g in cells: cell_groups[g['state'].split('[')[0]].append(g)
            for state,group in cell_groups.items():
                r['variables'].append(f"{state.split('.')[-1]}의 축 셀 i: "+compact_indices(g['index'] for g in group))
                for name,field,unit in [('고도 z','z_from_m','m'),('체적 V','volume_m3','m³'),('면적 A','area_m2','m²'),('수력직경 D','Dh_m','m')]:
                    if nid in ('HS-01','HS-02') and '.T_fuel' in state and field=='z_from_m':
                        r['variables'].append('고도는 이 행의 블록 축 셀 i와 같다.')
                        continue
                    values=indexed_values(group,field)
                    if values:r['variables'].append(f'{name} [{unit}] · i: 값\n'+values)
                if group[-1]['z_to_m'] is not None:r['variables'].append('마지막 면 z = '+fmt(group[-1]['z_to_m'])+' m')
        r['notes'].append(r['status'])
        r['notes'].append('정상에서는 시간미분을 0으로 둔다.')

        # Local definitions appear in every relevant node; no common-formula cross-reference.
        def eos():
            eq('헬륨 물성',r'T_i=\frac{h_i}{c_p},\quad \rho_i=\frac{p_g}{RT_i}',
               r'\rho_{p,i}=\frac{1}{RT_i},\quad\rho_{h,i}=-\frac{p_g}{RT_i^2c_p}')
            r['variables'].append('cell enthalpy (h) [J/kg]; p_g: 공유 EOS 압력 [Pa]; p_i: 국부 운동량 압력 [Pa].\nR=2077.46 J/(kg·K), c_p=5195 J/(kg·K).')
            src('EOS')
        def he_transport():
            eq('헬륨 수송물성',r'\mu=3.674\times10^{-7}T^{0.7}',
               r'k_{\mathrm{He}}=a(1+bp_g)T^{c(1-dp_g)}')
            r['variables'].append('μ [Pa·s], k_He [W/(m·K)], T [K], p_g [Pa].\na=2.682e−3, b=1.123e−8, c=0.71, d=2e−9. 수송물성은 벌크 온도에서 평가한다.')
        def port_connections(core=False,sg=False):
            if core:
                eq('공유 포트',r'm_{\mathrm{in}}=\sum_{k=200,210,220}\dot{m}_{k,0}',
                   r'm_{\mathrm{out}}=-\sum_{k=200,210,220}\dot{m}_{k,17}',
                   r'h^{\mathrm{out}}_{\mathrm{in}}=\frac{\sum_k s^+(-\dot{m}_{k,0})h_{k,0}}{\sum_k s^+(-\dot{m}_{k,0})}',
                   r'h^{\mathrm{out}}_{\mathrm{out}}=\frac{\sum_k s^+(\dot{m}_{k,17})h_{k,16}}{\sum_k s^+(\dot{m}_{k,17})}')
                eq('유출 가중치',r's^+(m)=\frac{m+\sqrt{m^2+\epsilon_m^2}}{2}')
                r['notes'].append('200·210·220은 입출구 포트를 공유한다.')
            else:
                eq('유로 포트',r'm_{\mathrm{in}}=\dot{m}_0,\quad m_{\mathrm{out}}=-\dot{m}_N',
                   r'h^{\mathrm{out}}_{\mathrm{in}}=h_0,\quad h^{\mathrm{out}}_{\mathrm{out}}=h_{N-1}')
                if sg: r['notes'].append('310·320은 하나의 SG 유로다. j=1은 공유 내부 면이며, FSH–EES 사이에 별도 포트 상태를 두지 않는다.')
            eq('접속식',r'p_a=p_b,\quad m_a+m_b=0',
               r'h_a^{\mathrm{in}}=h_b^{\mathrm{out}},\quad h_b^{\mathrm{in}}=h_a^{\mathrm{out}}')
            r['variables'].append('a,b: 왼쪽에 기재한 실제 연결부의 양쪽 코드 포트. m은 각 장치 유입 양수. 2포트 접속에서는 반대 포트의 유출 enthalpy가 유입값이다.')
            src('PORT_M','CORE_H' if core else 'PORT_H','J_P','J_M','J_H')
        def loss():
            eq('압력손실',r'\Delta p_f=\frac{(f\,\mathrm{Re})\mu L\dot{m}}{2\rho D_h^2A}',
               r'\Delta p_K=\frac{K_{\mathrm{eff}}\dot{m}\sqrt{\dot{m}^2+\epsilon_m^2}}{2\rho A^2}',
               r'\Delta p_g=\frac{g}{2}(\rho_L\Delta z_L+\rho_R\Delta z_R)',
               r'\Delta p_a=\frac{\dot{m}^2\Delta v}{\bar A^2}+\frac{\dot{m}^2\Delta a}{2\bar\rho}',
               r'\Delta v=\frac{1}{\rho_R}-\frac{1}{\rho_L},\quad\Delta a=\frac{1}{A_R^2}-\frac{1}{A_L^2}',
               r'K_{\mathrm{eff}}=wK^++(1-w)K^-,\quad w=\frac{1+\tanh(\dot{m}/\epsilon_m)}{2}')
            eq('Churchill 마찰계수',r'f\,\mathrm{Re}=8\left[\left(\frac{8}{\Phi_s}\right)^{12}+\mathrm{Re}^{12}(A_c+B_c)^{-3/2}\right]^{1/12}',
               r'A_c=\left[2.457\ln\frac{1}{(7/\mathrm{Re})^{0.9}+0.27\epsilon_r/D_h}\right]^{16}',
               r'B_c=(37530/\mathrm{Re})^{16},\quad\mathrm{Re}=\frac{|\dot{m}|D_h}{\mu A}')
            r['notes'].append('마찰·중력은 인접 반셀의 합이다. K=기본값+보정 증분. 가속항은 내부 단면 변화와 경계 베르누이 항을 쓴다.')
            r['variables'].append('L=반셀 길이 |Δz|/2; Δz는 고도차. Ā, ρ̄는 좌우 산술평균, 형상손실 면적은 min(A_L,A_R). Φ_s=1(원관), 2/3(평행평판); ε_r=0 m. Re=0은 fRe=64/Φ_s. g=9.80665 m/s².')
            r['notes'].append('플레넘 입·출구 가속항: ±ṁ²/(2ρA²). 경계 바깥 반셀의 중력은 0이다. K⁺·K⁻는 정·역류 계수다.')
            src('FRICTION','FORM','GRAV','CHURCHILL')
        def convection():
            eq('대류 상관식',r'h_{\mathrm{cv}}=\frac{\mathrm{Nu}\,k_{\mathrm{He}}}{D_h},\quad\mathrm{Pr}=\frac{\mu c_p}{k_{\mathrm{He}}}',
               r'\mathrm{Re}_s=\sqrt{\mathrm{Re}^2+100^2},\quad r=\frac{T_w}{T_{\mathrm{He}}}',
               r'r_e=\frac{r+1+\sqrt{(r-1)^2+0.01^2}}{2}',
               r'\mathrm{Nu}_t=0.021\mathrm{Re}_s^{0.8}\mathrm{Pr}^{0.4}r_e^{-1/2}',
               r'w=\frac{1+\tanh[(\mathrm{Re}_s-3150)/350]}{2}',
               r'\mathrm{Nu}_f=(1-w)\mathrm{Nu}_l+w\mathrm{Nu}_t')
            eq('자연대류 보정',r'\mathrm{Gr}=\frac{g\sqrt{(T_w-T_{\mathrm{He}})^2+0.1^2}D_h^3\rho^2}{T_{\mathrm{He}}\mu^2},\quad\mathrm{Ra}=\mathrm{GrPr}',
               r'\mathrm{Nu}_n=\left[0.825+\frac{0.387\mathrm{Ra}^{1/6}}{[1+(0.492/\mathrm{Pr})^{9/16}]^{8/27}}\right]^2',
               r'\mathrm{Nu}=(\mathrm{Nu}_f^6+\mathrm{Nu}_n^6)^{1/6}')
            r['notes'].append('Nu_l=48/11(원관), 8.235(평행평판). 자연대류 보정 사용. 우회 벽온도=고체 온도. 직렬 전도 시 벽온도를 2회 평가한다.')
            src('NU','NU_BLEND','NU_NC')
        def solid_cp(metal=False):
            if metal:
                eq('고체 열용량',r'C_i=7800\times515V_i')
                r['variables'].append('배럴 Alloy 800H: ρ=7800 kg/m³, c_p=515 J/(kg·K), k=17.8 W/(m·K).')
                src('CP_SOLID')
                return
            eq('고체 열용량',r'C_i=\rho_s c_{p,s}(T_i)V_i',
               r'c_{p,g}=4184\left(c_0+c_1T+\frac{c_2}{T}+\frac{c_3}{T^2}+\frac{c_4}{T^3}+\frac{c_5}{T^4}\right)')
            r['variables'].append('c_p,g는 흑연 비열. c=(0.54212, −2.42667e−6, −90.2725, −43449.3, 1.59309e7, −1.43688e9). T는 300–2000 K로 제한.\nρ [kg/m³]: H-451·연료·컴팩트 1850, 2020 흑연 1780. k [W/(m·K)]: 컴팩트 20, 연료블록 37, H-451 66, 2020 흑연 35. CRE 금속은 ρ=7800, c_p=515, k=17.8.')
            src('CP_SOLID')
        def axial():
            eq('인접 고체 전도',r'Q_{a\to b}=G_{ab}(T_a-T_b)',
               r'G_{ab}=\left(\frac{\Delta z_a}{2k_aA}+\frac{\Delta z_b}{2k_bA}\right)^{-1}')
            r['notes'].append('축방향은 바로 위·아래 셀과 연결한다. 끝단에는 연결이 없는 방향의 전도항이 없다.')
            src('COND')

        kind=cfg.get('type') if isinstance(cfg,dict) else None
        if nid=='100':
            eq('질량과 승압',r'm_{100,\mathrm{in}}+m_{100,\mathrm{out}}=0',
               r'p_{100,\mathrm{out}}-p_{100,\mathrm{in}}-\Delta p_{100}=0',
               r'm_{100,\mathrm{in}}=157.1\ \mathrm{kg/s}')
            eq('헬륨 가열',r'\bar m=\sqrt{m_{100,\mathrm{in}}^2+\epsilon_m^2}',
               r'Q_{100}=Q_R\left(\frac{\bar m}{m_R}\right)^3,\quad\Delta h=\frac{Q_{100}}{\bar m}',
               r'w=\frac{1+\tanh(m_{100,\mathrm{in}}/\epsilon_m)}{2}',
               r'h_{\mathrm{out}}^{\mathrm{out}}=h_{\mathrm{in}}^{\mathrm{in}}+w\Delta h',
               r'h_{\mathrm{in}}^{\mathrm{out}}=h_{\mathrm{out}}^{\mathrm{in}}+(1-w)\Delta h')
            eq('양단 접속',r'p_a=p_b,\quad m_a+m_b=0',r'h_a^{\mathrm{in}}=h_b^{\mathrm{out}}')
            r['variables'].append('Q_R=3.1 MW, m_R=157.1 kg/s. Δp_100은 결과이며 입력이 아니다. 저장 체적·온도 상태 없음.')
            r['notes'].append('현재는 유량 지정 모드다. 회전자 관성·실제 감속을 계산하지 않는다.')
            src('COMP_M','COMP_P','COMP_FLOW','COMP_H','COMP_Q')
        elif kind in ('branch','valve') and nid in ('110','130','150','230','300','330','350'):
            ptag=nid
            eq('질량과 에너지',rf'V_{{{ptag}}}(\rho_p\dot{{p}}_g+\rho_h\dot{{h}}_{{{ptag}}})-\sum_a m_a=0',
               rf'\rho V_{{{ptag}}}\dot{{h}}_{{{ptag}}}-V_{{{ptag}}}\dot{{p}}_g+\sum_a s^+(m_a)(h_{{{ptag}}}-h_a^{{\mathrm{{in}}}})=0',
               r's^+(m)=\frac{m+\sqrt{m^2+\epsilon_m^2}}{2}')
            eq('포트와 고도',rf'p_a=p_{{{ptag}}}+\rho g(z_c-z_a),\quad h_a^{{\mathrm{{out}}}}=h_{{{ptag}}}',
               r'p_a=p_b,\quad m_a+m_b=0,\quad h_a^{\mathrm{in}}=h_b^{\mathrm{out}}')
            eos()
            r['variables'].append(f"V={fmt(cfg['volume_m3'])} m³.\na=0,1은 입구·출구 포트. z_c는 플레넘 체적의 중심 고도.")
            r['notes'].append('플레넘은 0D 완전 혼합, 외부 heat input Q=0이다. 포트 유량은 유입 양수다.')
            src('PL_M','PL_E','PL_P','PL_H')
            if nid=='230':
                eq('폐루프 정상과 과도',r'\mathrm{steady}:\quad p_g-6.3373\times10^6=0',
                   r'p_{230}-p_g=0')
                r['notes'].append('폐루프 정상은 위 질량식을 기준압 식으로 교체한다. 과도는 원래 질량식을 복원한다. 국부 기준압 식은 양쪽에서 유지한다. 노심 단독에서는 GLOBAL이 p_g를 소유한다.')
                src('CLOSE','PREF')
            if nid=='130':
                eq('노심 단독 입구',r'm_0=157.1\ \mathrm{kg/s},\quad h_0^{\mathrm{in}}=c_p(532.15\ \mathrm{K})')
                r['notes'].append('노심 단독 조건에서는 J03을 잘라 위 입구 경계를 적용한다.')
            if nid=='230':
                eq('노심 단독 출구',r'p_1=6.39\times10^6\ \mathrm{Pa}')
                r['notes'].append('노심 단독 J12 출구의 역류 유입 enthalpy는 builder의 온도 추정값으로 지정한다.')
            if nid=='350': r['notes'].append('열린 MLSV를 플레넘으로 대체했다. 역류 차단 밸브식은 없다.')
        elif nid in ('120','140','200','210','220','240','310','320','340'):
            nc=len(cells)
            eq('셀 질량',r'V_i(\rho_{p,i}\dot{p}_g+\rho_{h,i}\dot{h}_i)+\dot{m}_{i+1}-\dot{m}_i=0')
            eq('셀 에너지',r'\rho_iV_i\dot{h}_i-V_i\dot{p}_g+\mathcal{A}_i-Q_i=0',
               r'\mathcal{A}_i=\dot{m}_{i+1}(h_{i+1}^{*}-h_i)-\dot{m}_i(h_i^{*}-h_i)')
            eq('면 운동량',r'p_{R,j}-p_{L,j}+\Delta p_{a,j}+\Delta p_{f,j}+\Delta p_{K,j}+\Delta p_{g,j}=0')
            eq('면 enthalpy',r'h_j^*=w_jh_{L,j}+(1-w_j)h_{R,j}',
               r'w_j=\frac{1+\tanh(\dot{m}_j/\epsilon_m)}{2}')
            eos()
            he_transport()
            r['notes'].append('i는 셀, j는 면. 면 유량은 배열 방향 양수다. S0는 관성항을 생략한다. p_L·p_R은 좌우 셀압이며 끝 면에는 포트압을 쓴다.')
            src('MASS','ENERGY','MOM','UPWIND')
            if nid=='220':
                eq('고정 우회 분율',r'\dot{m}_{220,0}=0.11(\dot{m}_{200,0}+\dot{m}_{210,0}+\dot{m}_{220,0})',
                   r'\Delta p_{K,17}\leftarrow\Delta p_{K,17}+\Delta p_{\mathrm{bypass}}')
                r['notes'].append('Δp_bypass는 미지수이며 우회 출구 면에 더한다. 분율식의 추가 상태와 운동량 항을 함께 점검한다.')
            if nid in ('120','240','340'):
                eq('열경계',r'Q_i=0')
                r['notes'].append('현재 이 배관은 단열이다. 별도 벽 축열 상태가 없다.')
            if nid in ('200','210'):
                hsnode='HS-01' if nid=='200' else 'HS-02'
                eq('고체에서 받는 열',r'Q_i=\frac{G_{bw,i}G_{h,i}}{G_{bw,i}+G_{h,i}}(T_{b,i}-T_{\mathrm{He},i})',
                   r'G_{h,i}=h_{\mathrm{cv},i}A_{w,i},\quad A_{w,i}=\frac{4A_i\Delta z_i}{D_{h,i}}')
                eq('냉각공 벽 전도',r'G_{bw,i}=\frac{N_c\Delta z_i}{R_{\mathrm{web}}/2},\quad R_{\mathrm{web}}=\frac{1}{6k_{451}S}',
                   r'S=\frac{2\pi}{\mathrm{acosh}[(p^2-r_f^2-r_h^2)/(2r_fr_h)]}')
                r['variables'].append(f"N_c={6864 if nid=='200' else 108}; k_451=66 W/(m·K). p=0.018796 m, r_f=0.00635 m, r_h=0.00794 m. web 식은 비연료 셀에도 적용한다.")
                r['variables'].append(f'T_b는 {hsnode} 블록 온도. G_bw는 블록 web 절반의 전도 컨덕턴스다.')
                src('CORE_Q')
            if nid=='220':
                eq('우회 heat input',r'Q_i=\sum_s h_{\mathrm{cv},s,i}\,f_s A_{w,i}(T_{s,i}-T_{220,i})',
                   r'A_{w,i}=\frac{4A_i\Delta z_i}{D_{h,i}},\quad\sum_s f_s=1')
                r['variables'].append('s: 평균 블록·내측·외측·영구 반사체. f_s=(0.015, 0.017, 0.048, 0.030)/0.11이다.')
                src('BP_Q','BYPASS')
            if nid=='140':
                eq('배럴과 RPV의 열교환',r'Q_i=Q_{\mathrm{barrel}\to\mathrm{He},i}+Q_{\mathrm{RPV}\to\mathrm{He},i}',
                   r'T_{\mathrm{He},s}=\sum_i W_{si}T_i,\quad Q_i=\sum_s W_{si}q_s',
                   r'q_s=\frac{G_sG_h}{G_s+G_h}(T_s-T_{\mathrm{He},s})')
                eq('벽온도와 직렬 열저항',r'G_{h,0}=h_{\mathrm{cv}}(T_s)A_w,\quad T_w=\frac{G_sT_s+G_{h,0}T_{\mathrm{He},s}}{G_s+G_{h,0}}',
                   r'G_h=h_{\mathrm{cv}}(T_w)A_w')
                r['variables'].append('배럴 G_s=2π·17.8·Δz/ln[3.049/3.011], A_w=2π·3.049·Δz. RPV 쪽 G_s는 He 간극 전도·복사의 합이며 A_w=2π·3.201·Δz다. G는 W/K, A_w는 m².')
                r['notes'].append('W=겹침길이/고체 셀 길이. 배럴 17셀·RPV 5셀을 riser 5셀에 보존적으로 배분한다.')
                src('MAP_Q')
            if nid in ('310','320'):
                eq('SG 열제거',r'Q_i=-UA_i^{\mathrm{tube}}(T_i-T_w),\quad T_w=466.15\ \mathrm{K}')
                r['notes'].append('U는 폐루프 정상에서 출구 528.15 K에 맞춰 풀고, 과도에서는 그 값을 고정한다. SG 물·벽 축열은 없다.')
                src('SG_Q')
            port_connections(core=nid in ('200','210','220'),sg=nid in ('310','320'))
            r['variables'].append('N='+str(9 if nid in ('310','320') else nc)+'은 소속 유로의 전체 셀 수다. Δz의 절댓값이 셀 길이다.')
            loss()
            if nid in ('140','200','210','220'): convection()
        elif nid=='500':
            eq('각 He 셀에서 제거',r'Q_i=UA_i(T_{\mathrm{He},i}-T_w),\quad T_w=466.15\ \mathrm{K}',r'Q_{500}=\sum_{i=0}^{8}Q_i')
            eq('정상 보정',r'T_{\mathrm{He},8}-528.15\ \mathrm{K}=0')
            eq('과도 고정',r'U(t)=U_{\mathrm{steady}}')
            r['connections']=['310·320의 He 9셀 → 무축열 관벽 → 500 고정 수온','900 → 500 → 910은 설계 연결만 존재하며 S0에서 사용하지 않음.']
            r['variables'].append('U [W/(m²·K)]: 정상에서 대수 미지수, 과도에서 고정 입력.\nT_w: 고정 수온 [K]. 물 질량 입력은 축열식에 쓰지 않는다.')
            r['notes'].append('2차측 질량·에너지·상변화·급수 유동식은 없다. 물 포트 상태도 등록하지 않는다.')
            src('SG_Q','SG_U')
        elif nid=='930':
            eq('각 RPV 셀의 제거열',r'Q_i=\epsilon_{\mathrm{eff}}\sigma A_i(T_i^4-T_s^4)+G_{\mathrm{air},i}(T_i-T_s)',
               r'\epsilon_{\mathrm{eff}}=\left[\frac{1}{\epsilon_v}+\frac{r_v}{r_s}\left(\frac{1}{\epsilon_s}-1\right)\right]^{-1}',
               r'G_{\mathrm{air},i}=\frac{2\pi k_{\mathrm{air}}\Delta z_i}{\ln(r_s/r_v)},\quad A_i=2\pi r_v\Delta z_i',
               r'Q_{930}=\sum_iQ_i,\quad T_s=303.15\ \mathrm{K}')
            r['variables'].append('r_v=3.408 m, r_s=4.633 m; ε_v=0.85, ε_s=0.80;\nσ=5.670374419e−8 W/(m²·K⁴), k_air=0.068 W/(m·K).')
            r['notes'].append('RPV는 −Q_i, 경계는 +ΣQ_i. RCCS 경계 자체의 상태·축열은 없다. 공기 자연순환 모델도 없다.')
            src('RCCS_Q')
        elif nid in ('HS-01','HS-02'):
            channel='200' if nid=='HS-01' else '210'
            eq('컴팩트 에너지',r'C_{f,i}\dot{T}_{f,i}=P_i-G_{fb,i}(T_{f,i}-T_{b,i})')
            eq('블록 에너지',r'C_{b,i}\dot{T}_{b,i}=Q_{f\to b,i}+\sum_{j}G_{ij}(T_{b,j}-T_{b,i})-Q_{b\to\mathrm{He},i}',
               r'Q_{f\to b,i}=G_{fb,i}(T_{f,i}-T_{b,i})')
            if nid=='HS-01':
                eq('평균 기둥의 추가 열경로',r'Q_{b,\mathrm{extra}}=Q_{\mathrm{HS03}\to b}+Q_{\mathrm{HS04}\to b}-Q_{b\to220}')
                r['notes'].append('블록 에너지식 우변에 추가 열경로 Q_b,extra를 더한다. 고온 기둥에는 이 반경 경로와 우회 heat input 배분이 없다.')
            eq('출력과 단위격자',r'P_i=P_{\mathrm{tot}}f_{\mathrm{channel}}f_{\mathrm{axial},i}',
               r'G_{fb,i}=\frac{N_c\Delta z_i}{R_c+R_{\mathrm{gap}}+R_{\mathrm{web}}/2}',
               r'R_c=\frac{N_c}{8\pi k_cN_f},\quad R_{\mathrm{gap}}=\frac{N_c}{2\pi r_c h_{\mathrm{gap}}N_f}',
               r'h_{\mathrm{gap}}=\frac{k_{\mathrm{He}}}{\delta}+4\sigma\epsilon_{\mathrm{eff}}T_m^3',
               r'R_{\mathrm{web}}=\frac{1}{6k_{451}S},\quad S=\frac{2\pi}{\mathrm{acosh}[(p^2-r_f^2-r_h^2)/(2r_fr_h)]}')
            eq('유체로 전달',r'G_{bw,i}=\frac{N_c\Delta z_i}{R_{\mathrm{web}}/2},\quad G_h=h_{\mathrm{cv}}A_w',
               r'Q_{b\to\mathrm{He},i}=\frac{G_{bw,i}G_{h,i}}{G_{bw,i}+G_{h,i}}(T_{b,i}-T_{\mathrm{He},i})')
            eq('보고 중심온도',r'T_{\mathrm{center},i}=T_{f,i}+\frac{q_i^{\prime}}{8\pi k_c}',
               r'q_i^{\prime}=\frac{G_{fb,i}(T_{f,i}-T_{b,i})}{N_f\Delta z_i}')
            r['variables'].append(f'T_f는 컴팩트 평균, T_b는 블록 대표 온도. He는 {channel}.\nN_f,N_c는 해당 기둥군의 연료공·냉각공 수. p는 공 중심거리, r_f,r_h는 연료공·냉각공 반경, r_c는 컴팩트 반경. δ=0.1 mm.')
            r['variables'].append(f"N_f={13362 if nid=='HS-01' else 210}, N_c={6864 if nid=='HS-01' else 108}; p=0.018796 m, r_f=0.00635 m, r_h=0.00794 m, r_c=0.006225 m.\nP_tot=350 MW, f_channel={0.98484848 if nid=='HS-01' else 0.01515152}. f_axial=0.1(i=3–12), 나머지는 0.")
            r['variables'].append('간극 T_m=(T_f+T_b)/2. 양면 방사율 0.85, σ=5.670374419e−8 W/(m²·K⁴). He 물성 a=2.682e−3, b=1.123e−8, c=0.71, d=2e−9(SI). h_cv와 A_w는 연결된 He 유로의 대류계수·젖은 면적이다.')
            eq('간극 복사율과 He 열전도도',r'\epsilon_{\mathrm{eff}}=\left[\frac{1}{0.85}+\frac{r_c}{r_f}\left(\frac{1}{0.85}-1\right)\right]^{-1}',
               r'k_{\mathrm{He}}=a(1+bp_g)T_m^{c(1-dp_g)}')
            r['notes'].append('연료 상태 배열 0–9는 축 셀 3–12에 대응한다. 비연료 셀은 발열·컴팩트 항 없이 블록식만 사용한다. 최고온도는 TRISO 커널값이 아니다.')
            solid_cp(); axial()
            src('SOLID','UNITCELL','CORE_Q','POWER','PEAK')
        elif nid in ('HS-03','HS-04','HS-05','HS-06'):
            eq('고체 셀 에너지',r'C_i\dot{T}_i=\sum_{j\in\mathcal{N}_i}G_{ij}(T_j-T_i)-Q_{i\to\mathrm{fluid}}')
            eq('반경 전도',r'G_{ab}=\left[\frac{\ln(r_I/r_a)}{2\pi k_a\Delta z}+\frac{\ln(r_b/r_I)}{2\pi k_b\Delta z}\right]^{-1}')
            if nid in ('HS-05','HS-06'):
                eq('영구 반사체와 배럴 간극',r'G=\left[R_{s,a}+\frac{1}{h_{\mathrm{gap}}2\pi r_o\Delta z}+R_{s,b}\right]^{-1}',
                   r'h_{\mathrm{gap}}=\frac{k_{\mathrm{He}}}{r_b-r_o}+4\sigma\epsilon_{\mathrm{eff}}T_m^3')
                r['notes'].append('실제 간극은 반경차 2.973−2.970=3.0 mm다. 별도 설계 항목의 3.5 mm는 이 식에 쓰지 않는다. r_o는 영구 반사체 바깥면, r_b는 배럴 안쪽면이다.')
                r['variables'].append('간극 양면 방사율 0.85, ε_eff=[1/0.85+(2.970/2.973)(1/0.85−1)]⁻¹. T_m은 양쪽 고체 온도의 평균, σ=5.670374419e−8 W/(m²·K⁴).')
            if nid!='HS-06':
                eq('우회 유로로 전달',r'Q_{i\to220}=h_{\mathrm{cv},i}f_s\frac{4A_{220,i}\Delta z_i}{D_{h,220,i}}(T_i-T_{220,i})')
                r['notes'].append('이 링에 배정된 Type I 우회 젖은 면적 분율 f_s를 사용한다.')
            else:
                eq('riser로 전달',r'T_{140,s}=\sum_jW_{sj}T_{140,j}',
                   r'Q_s=\frac{G_sG_h}{G_s+G_h}(T_s-T_{140,s}),\quad Q_{140}=W^TQ',
                   r'G_s=\frac{2\pi k_b\Delta z_s}{\ln[r_o/((r_i+r_o)/2)]}')
                r['notes'].append('17개 배럴 셀을 riser 5셀에 겹침 비율 W로 연결한다. G_s는 배럴 바깥 반두께의 전도다.')
            solid_cp(metal=nid=='HS-06'); axial()
            r['variables'].append('N_i는 왼쪽에 기재한 실제 반경 이웃과 위·아래 축 셀이다. 링 온도는 두께 방향 대표값이다.\nr_a,r_b는 두 링의 대표 반경, r_I는 재료 경계 반경.')
            if cfg.get('r_m'): r['variables'].append('반경 [m]: '+', '.join(fmt(v) for v in cfg['r_m']))
            src('SOLID','RING_GAP','BP_Q' if nid!='HS-06' else 'MAP_Q')
        elif nid=='HS-07':
            eq('RPV 측벽 에너지',r'C_i\dot{T}_i=Q_{140\to i}-Q_{i\to930}+\sum_jG_{ij}(T_j-T_i)',
               r'C_i=\rho_vc_{p,v}\pi(r_o^2-r_i^2)\Delta z_i')
            eq('riser와 간극 열교환',r'Q_{i\to140}=\frac{G_sG_h}{G_s+G_h}(T_i-T_{140,i})',
               r'G_s=\frac{2\pi k_{\mathrm{He}}\Delta z_i}{\ln(r_v/r_r)}+4\sigma\epsilon_{\mathrm{eff}}T_m^3(2\pi r_r\Delta z_i)',
               r'G_h=h_{\mathrm{cv},i}(2\pi r_r\Delta z_i),\quad Q_{140\to i}=-Q_{i\to140}')
            eq('RCCS로 전달',r'Q_{i\to930}=\epsilon_{\mathrm{eff}}\sigma A_i(T_i^4-T_s^4)+G_{\mathrm{air},i}(T_i-T_s)',
               r'G_{\mathrm{air},i}=\frac{2\pi k_{\mathrm{air}}\Delta z_i}{\ln(r_s/r_o)},\quad A_i=2\pi r_o\Delta z_i',
               r'\epsilon_{\mathrm{eff}}=\left[\frac{1}{\epsilon_v}+\frac{r_o}{r_s}\left(\frac{1}{\epsilon_s}-1\right)\right]^{-1}')
            axial()
            r['variables'].append('ρ_v=7500 kg/m³, c_p,v=580 J/(kg·K), k_v=40 W/(m·K).\nRPV r_i=3.275 m, r_o=3.408 m. riser 외경계 r_r=3.201 m.\nRCCS r_s=4.633 m, T_s=303.15 K, ε_v=0.85, ε_s=0.80, k_air=0.068 W/(m·K).')
            r['notes'].append('r_v=RPV 내면 반경. 간극의 ε_eff는 riser와 RPV 두 표면의 동심 회색면 방사율이다. 내·외면은 같은 5개 온도 상태를 참조하며 별도 축열을 만들지 않는다. 상·하부 헤드는 제외한다.')
            src('RPV','MAP_Q','RCCS_Q')
        elif nid=='HS-08':
            eq('비연료 블록 에너지',r'C_{b,i}\dot{T}_{b,i}=\sum_jG_{ij}(T_j-T_{b,i})-Q_{b\to\mathrm{He},i}+Q_{b,\mathrm{extra}}')
            eq('블록에서 유체로',r'Q_{b\to\mathrm{He},i}=\frac{G_{bw,i}G_{h,i}}{G_{bw,i}+G_{h,i}}(T_{b,i}-T_{\mathrm{He},i})',
               r'G_{bw,i}=\frac{N_c\Delta z_i}{R_{\mathrm{web}}/2},\quad G_{h,i}=h_{\mathrm{cv},i}A_{w,i}',
               r'R_{\mathrm{web}}=\frac{1}{6k_{451}S}',
               r'S=\frac{2\pi}{\mathrm{acosh}[(p^2-r_f^2-r_h^2)/(2r_fr_h)]}')
            r['variables'].append('N_c=6864(평균군), 108(고온군); k_451=66 W/(m·K), p=0.018796 m, r_f=0.00635 m, r_h=0.00794 m. h_cv와 A_w는 해당 He 유로의 대류계수·젖은 면적이다.')
            solid_cp(); axial()
            r['notes'].append('별도 HS-08 상태는 없다. HS-01/02 블록의 비연료 셀을 다시 표시한 것이다. 평균군만 반경·우회 열경로 Q_b,extra가 있고 고온군은 0이다.')
            r['notes'].append('CRE는 Alloy 800H, 반사체·전이는 H-451, 유량분배·포스트는 2020 흑연이다. 금속 비열은 515 J/(kg·K)다.')
            r['notes'].append('비연료 블록의 벽 컨덕턴스도 현재 코드는 연료 단위격자의 web 식을 재사용한다. 재료별 축전도와 구분한다.')
            src('SOLID','CORE_Q')
        elif nid=='HS-12':
            eq('SG 0 무축열 벽',r'Q_{\mathrm{He}\to w,i}-Q_{w\to500,i}=0',
               r'Q_{\mathrm{He}\to w,i}=Q_{w\to500,i}=UA_i(T_{\mathrm{He},i}-466.15)')
            r['connections']=['310·320 → HS-12 무축열 경로 → 500 고정 수온']
            r['variables']=['관벽 온도·미분 상태 없음.','S0의 NoStorageWall은 상태·residual 없이 순 열전달률 0을 확인한다. 위 식은 그 수지 확인식이다.']
            r['notes'].append('실제 전열관 열용량·두께 방향 전도 모델은 없다. 관벽 온도식을 임의로 추가하지 않는다.')
            src('SG_Q')
        elif nid in ('HS-09','HS-10','HS-11'):
            r['equations']=[dict(label='현재 처리',text='계산 상태·residual 없음. 이 열경로는 조립하지 않으며 해당 영역을 단열로 둔다.',latex=[])]
            r['variables']=['독립 상태 없음. 열용량·온도·별칭을 새로 등록하지 않는다.']
            r['connections']=[f"설계 안쪽: {cfg.get('inner')}\n설계 바깥쪽: {cfg.get('outer')}",'S0 실제 열연결 없음.']
            r['notes']=r['notes'][:1]
        elif nid=='GLOBAL':
            eq('공유 EOS',r'\rho_i=\frac{p_g}{RT_i},\quad T_i=\frac{h_i}{c_p}')
            eq('폐루프 과도 총질량',r'\sum_i V_i(\rho_{p,i}\dot{p}_g+\rho_{h,i}\dot{h}_i)=0')
            eq('폐루프 정상 조건 설정',r'p_g=6.3373\times10^6\ \mathrm{Pa},\quad p_{230}=p_g')
            eq('노심 단독 압력 경계',r'\dot{p}_g+\frac{p_g-6.39\times10^6}{1\ \mathrm{s}}=0')
            eq('재고와 내부에너지 진단',r'M_{\mathrm{He}}=\sum_i\rho_iV_i,\quad U_{\mathrm{He}}=\sum_iV_i(\rho_i h_i-p_g)')
            r['connections']=['모든 동적 He 셀과 공유. 별도 체적 없음.','폐루프: 하부 플레넘 230이 단일 소유.','노심 단독: bc_p_sys가 소유.']
            r['notes'].append('총질량 합은 국부 질량식에서 유도되는 진단이다. 추가 독립 residual로 넣지 않는다. 정체 공간의 추정 질량은 동적 보존에서 제외한다.')
            src('EOS','BC_PSYS','CLOSE','INVENTORY')
        else:
            r['equations']=[dict(label='현재 처리',text='S0에서 사용하지 않음. 독립 상태·residual·열경로를 조립하지 않는다.',latex=[])]
            r['variables']=['현재 계산 변수 없음. 설정값은 향후 확장·문헌 대조용이다.']
            if nid.startswith('HS-'):
                r['connections']=[f"설계 안쪽: {cfg.get('inner')}\n설계 바깥쪽: {cfg.get('outer')}"]
            r['notes']=r['notes'][:1]
        r['sources'].append(n['config'])
        if nid in ('310','320','500','HS-12'):
            r['variables'].append('관 외면 전열면적 A [m²]: i=0은 396.883, i=1–8은 각 452.89. 유로 단면적과 구분한다.')
        if nid in ('100','110','120','130','140','150','200','210','220','230','240','300','310','320','330','340','350'):
            r['variables'].append('ε_m=10⁻⁴|ṁ_nom| [kg/s]. 경로별 정격유량으로 고정한 역류 평활 폭이다.')
        r['notes']=[note for note in r['notes'] if note]
        r['equation_count']=sum(len(e['latex']) for e in r['equations'])
        records.append(r)
    assert len(records)==40 and {r['id'] for r in records}==set(nodes)
    covered_grids={grid_id for r in records for grid_id in r['grid_ids']}
    assert covered_grids==set(by_grid), 'Missing grid cells or shared faces'
    required_states={v['ID'] for v in data['variables'] if v['condition']=='system_loop' and v['phase']=='정상'
                     and v['kind'] in ('미분 상태','대수 상태')}
    assert required_states<={key for r in records for key in r['state_keys']}, 'Missing runtime states'
    return records


def set_font(run,size=10,bold=False):
    run.font.name='맑은 고딕'; run.font.size=Pt(size); run.font.bold=bold
    run.font.color.rgb=RGBColor(0,0,0)
    fonts=run._element.get_or_add_rPr().get_or_add_rFonts()
    fonts.set(qn('w:eastAsia'),'맑은 고딕'); fonts.set(qn('w:ascii'),'Arial'); fonts.set(qn('w:hAnsi'),'Arial')


def para(cell,text='',size=10,bold=False):
    p=cell.paragraphs[0] if len(cell.paragraphs)==1 and not cell.paragraphs[0].text and not len(cell.paragraphs[0]._p.findall(qn('m:oMath'))) else cell.add_paragraph()
    p.paragraph_format.space_before=Pt(0); p.paragraph_format.space_after=Pt(2)
    p.paragraph_format.line_spacing=1.0
    p.paragraph_format.keep_with_next=False; p.paragraph_format.widow_control=False
    if text: set_font(p.add_run(text),size,bold)
    return p


def equation(cell,latex):
    p=para(cell)
    p.paragraph_format.space_after=Pt(0)
    omml=to_omml(latex)
    for mr in omml.findall('.//{%s}r'%OMML):
        # Native math font/size, preserving the structural fraction and script nodes.
        wr=OxmlElement('w:rPr')
        fonts=OxmlElement('w:rFonts'); fonts.set(qn('w:ascii'),'Cambria Math'); fonts.set(qn('w:hAnsi'),'Cambria Math'); wr.append(fonts)
        sz=OxmlElement('w:sz'); sz.set(qn('w:val'),'21'); wr.append(sz)
        mr.insert(0,wr)
    p._p.append(omml)


def shade(cell,color):
    e=OxmlElement('w:shd');e.set(qn('w:fill'),color);cell._tc.get_or_add_tcPr().append(e)


def build_document(records,data,path):
    doc=Document()
    sec=doc.sections[0]
    sec.orientation=WD_ORIENT.LANDSCAPE
    sec.page_width=Mm(420);sec.page_height=Mm(297)
    sec.top_margin=Mm(12);sec.bottom_margin=Mm(12);sec.left_margin=Mm(12);sec.right_margin=Mm(12)
    sec.header_distance=Mm(5);sec.footer_distance=Mm(5)
    style=doc.styles['Normal'];style.font.name='맑은 고딕';style.font.size=Pt(10)
    style.paragraph_format.space_after=Pt(3)
    doc.styles['Title'].font.color.rgb=RGBColor(0,0,0)
    doc.styles['Title'].font.size=Pt(18)
    title_props=doc.styles['Title'].element.find(qn('w:pPr'))
    if title_props is not None:
        for border in title_props.findall(qn('w:pBdr')):title_props.remove(border)
    title=doc.add_paragraph('HTGR 모델 노드 통합 점검표','Title')
    title.paragraph_format.space_after=Pt(5)
    title_props=title._p.get_or_add_pPr()
    for border in title_props.findall(qn('w:pBdr')):title_props.remove(border)
    p=doc.add_paragraph('설정 노드 25개와 열구조체 14개 및 공유 압력 1개를 실제 S0 구현과 대조한다. '
                        '각 노드의 연결과 변수 및 계산식을 같은 행에 수록했다. 모든 수식은 편집 가능한 Word 수식이다.')
    for run in p.runs:set_font(run,10)
    p=doc.add_paragraph('기호: i는 셀, j는 면, 점은 시간미분, h는 cell enthalpy [J/kg], p_g는 공유 EOS 압력이다. '
                        '포트 m은 장치 유입이 양수이며, 유로 면 ṁ은 배열 순방향이 양수다. '
                        '셀 배열은 기재한 순서로 읽는다. HS-08은 HS-01과 HS-02의 비연료 셀을 중복 표시한 것이다.')
    for run in p.runs:set_font(run,9)
    table=doc.add_table(rows=1,cols=6)
    table.alignment=WD_TABLE_ALIGNMENT.CENTER;table.autofit=False
    widths=[20,45,76,105,100,50]
    for c,w in zip(table.columns,widths):c.width=Mm(w)
    props=table._tbl.tblPr
    table_width=props.find(qn('w:tblW'))
    table_width.set(qn('w:type'),'dxa');table_width.set(qn('w:w'),str(sum(Mm(w).twips for w in widths)))
    border=OxmlElement('w:tblBorders')
    for side in ('top','left','bottom','right','insideH','insideV'):
        b=OxmlElement('w:'+side);b.set(qn('w:val'),'single');b.set(qn('w:sz'),'4');b.set(qn('w:color'),'D9D9D9');border.append(b)
    props.append(border)
    margins=OxmlElement('w:tblCellMar')
    for side in ('top','left','bottom','right'):
        e=OxmlElement('w:'+side);e.set(qn('w:w'),'85');e.set(qn('w:type'),'dxa');margins.append(e)
    props.append(margins)
    header=table.rows[0]
    trpr=header._tr.get_or_add_trPr();repeat=OxmlElement('w:tblHeader');trpr.append(repeat)
    for c,w,label in zip(header.cells,widths,['노드','연결과 계산 범위','변수와 셀 형상','보존식·열교환·접속식','물성·전도·상관식','조건과 점검 사항']):
        c.width=Mm(w)
        shade(c,'E8EEF4');para(c,label,11,True);c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
    for index,record in enumerate(records):
        row=table.add_row();cant=OxmlElement('w:cantSplit');row._tr.get_or_add_trPr().append(cant)
        for cell,w in zip(row.cells,widths):
            cell.width=Mm(w);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            if index%2:shade(cell,'F5F7FA')
        a,b,c,d,e,f=row.cells
        para(a,record['id'],10 if record['id']=='GLOBAL' else 12,True);para(a,NAMES[record['id']],10,True)
        for value in record['connections'] or ['별도 접속 없음.']:para(b,value,10)
        para(b,record['status'],9)
        for value in record['variables']:para(c,value,9.2)
        for block in record['equations']:
            target=e if block['label'] in CORRELATION_LABELS else d
            para(target,block['label'],10,True)
            if block.get('text'):para(target,block['text'],10)
            for latex in block['latex']:equation(target,latex)
        for value in record['notes'][1:]:para(f,value,9.2)
        para(f,'구현 근거',9,True)
        for value in record['sources']:
            para(f,re.sub(r'([/.:_])',lambda m:m[0]+'\u200b',value.replace('::',' · ')),8)
        para(f,'점검 결과\n\n메모\n',9,True)
    p=sec.footer.paragraphs[0];p.alignment=WD_ALIGN_PARAGRAPH.RIGHT
    set_font(p.add_run('HTGR 노드 점검  '),8)
    f=OxmlElement('w:fldSimple');f.set(qn('w:instr'),'PAGE');p._p.append(f)
    props=doc.settings.element
    math=OxmlElement('m:mathPr');font=OxmlElement('m:mathFont');font.set(qn('m:val'),'Cambria Math');math.append(font);props.append(math)
    doc.core_properties.title='HTGR 모델 노드 통합 점검표'
    doc.core_properties.subject='S0 노드별 연결 변수 방정식 검토'
    doc.core_properties.author=''
    doc.core_properties.comments=''
    path.parent.mkdir(parents=True,exist_ok=True);doc.save(path)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=ROOT/'outputs/model_atlas/model_atlas.json')
    p.add_argument('--output',type=Path,default=OUT/'HTGR_모델_노드_통합점검.docx')
    args=p.parse_args()
    data=json.loads(args.input.read_text(encoding='utf-8'))
    for file,digest in data['sources'].items():
        if hashlib.sha256((ROOT/file).read_bytes()).hexdigest()!=digest:raise ValueError('Regenerate model_atlas.json: '+file)
    records=make_records(data)
    # Fail before writing if a formula cannot be represented as native editable math.
    for r in records:
        for e in r['equations']:
            for formula in e['latex']:
                try:to_omml(formula)
                except Exception as error:raise ValueError(f"{r['id']} {e['label']}: {formula}") from error
    build_document(records,data,args.output)
    args.output.with_suffix('.json').write_text(json.dumps(dict(records=records,source_generated_utc=data['generated_utc'],sources=data['sources']),ensure_ascii=False,indent=2),encoding='utf-8')
    print(args.output)
    print('nodes',len(records),'native equations',sum(r['equation_count'] for r in records),'max per node',max(r['equation_count'] for r in records))


if __name__=='__main__':main()
