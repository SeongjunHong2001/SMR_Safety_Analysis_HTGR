"""유체 관성 연결 (Role 5): 독립 루프마다 루프 유량 상태 하나 (conditions.<c>.fluid_inertia: true).

저마하수 DAE에서 면 유량을 모두 미분 상태로 두면 (기존 delta_inert) 체적 질량식이 미분 상태끼리를 묶어 지수 2가 된다.
그래서 관성은 계통 그래프의 독립 루프 수만큼만 미분 상태로 둔다.
    그래프   꼭짓점 = 체적(플레넘) + 압력 경계(ground), 변 = 두 체적 사이 장치 사슬 (배관·순환기·밸브·노심 유로·SG He 측)
             노심은 유로마다 변 하나 (병렬). 유량 지정 사슬(유량 지정 순환기, 입구 유량 경계)은 자유 유량이 없어 뺀다.
    루프     남은 그래프의 생성 숲(spanning forest)에 들지 않은 변(cotree) k마다 루프 유량 q_k (differential).
             q_k − ṁ_ref,k = 0 (ref = 그 변 첫 장치의 입구 면 유량, 대수 면 유량을 미분 상태에 묶음).
    운동량   변 e의 모든 면: (l/A)_j Σ_k B_ke q̇_k 를 더한다. B_ke = 루프 k가 변 e를 지나는 방향 (±1, 0).
             저마하수 근사: 한 변 안 면들의 가속도는 같다 (압축성에 의한 면 유량 차이의 가속도는 무시).
    결과     지수 1 유지. 일치 초기화는 q를 정상해 면 유량으로 고정하고 압력·나머지 유량·q̇를 푼다.
트리에만 속한 변(루프 없음)은 관성항이 없다 (유량이 질량 수지와 지정 유량으로 정해짐) [문서화된 근사].
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from interfaces.component import Component


@dataclass
class Edge:
    start: str
    end: str
    chain: list                     # [(unit key, channel label | None)]
    prescribed: bool = False
    loops: list = field(default_factory=list)       # [(q key, sign)]


class InertiaLoops(Component):
    name = "inertia"

    def __init__(self, refs, initial):
        """refs: [(상태 키, 인덱스|None, 부호)] — q_k = 부호 × y[ref]."""
        self.refs = list(refs)
        self.q0 = [float(v) for v in initial]

    def q_key(self, k):
        return f"inertia.q{k}"

    def register(self, registry):
        for k, q0 in enumerate(self.q0):
            registry.register(self.q_key(k), kind="differential", unit="kg/s", initial=q0, scale=max(abs(q0), 1.0))

    def _ref(self, y, context, k):
        key, idx, sign = self.refs[k]
        v = np.asarray(context.get(y, key), dtype=float)
        return sign * float(v.ravel()[idx] if idx is not None else v)

    def residual(self, t, y, ydot, context):
        return np.array([float(context.get(y, self.q_key(k))) - self._ref(y, context, k) for k in range(len(self.refs))])

    def residual_ids(self):
        return tuple(f"inertia.link[{k}]" for k in range(len(self.refs)))

    def residual_scales(self):
        return np.array([max(abs(q), 1.0) * 1e-6 for q in self.q0])

    def outputs(self, t, y, context):
        return {f"inertia.q{k}": float(context.get(y, self.q_key(k))) for k in range(len(self.refs))}


def build_edges(units, conns, ctx):
    """체적 사이 장치 사슬 → 변 목록."""
    by_name = {c.name: c for c in conns}
    edges = []
    vols = [k for k, u in units.items() if u.has_volume]
    channels = [ch.label for ch in ctx.parts["fluid"].channels] if "fluid" in ctx.parts else []

    def walk(first_key, start):
        chain, key = [], first_key
        if start in ctx.valve_parts:
            chain.append((f"{start}_valve", None))
        while key is not None and not units[key].has_volume:
            chain.append((key, None))
            key = by_name[units[key].outlets[0]].downstream
        return chain, key if key is not None else "ground"

    for v in vols:
        for c_name in units[v].outlets:
            chain, end = walk(by_name[c_name].downstream, v)
            if any(k == "core" for k, _ in chain):
                for lab in channels:
                    edges.append(Edge(v, end, [(k, lab if k == "core" else None) for k, _ in chain]))
            else:
                edges.append(Edge(v, end, chain))
    for e in edges:
        for key, _ in e.chain:
            comp = ctx.parts.get(key) or ctx.comps.get(key)
            if getattr(comp, "mode", None) == "prescribed_flow":
                e.prescribed = True
    return edges


def _ref_for(ctx, key, label):
    comp = ctx.parts.get(key) or ctx.comps.get(key)
    if key == "core":
        fluid = ctx.parts["fluid"]
        ch = next(c for c in fluid.channels if c.label == label)
        return fluid._ck(ch, "m_dot_fluid_face"), 0, 1.0
    if key == "sg":
        return ctx.parts["sg_he"].pipe.key("m_dot_fluid_face"), 0, 1.0
    if hasattr(comp, "_pk") and getattr(comp, "n", None) is not None and hasattr(comp, "dz"):
        return comp.key("m_dot_fluid_face"), 0, 1.0
    return comp.key("helium_inlet.m_dot"), None, 1.0


def attach_inertia(ctx, units, conns, y_guess_flow):
    """그래프를 만들고 루프 유량 Component를 돌려준다 (루프가 없으면 None)."""
    edges = build_edges(units, conns, ctx)
    free = [e for e in edges if not e.prescribed]
    parent = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    tree, cotree = [], []
    for e in free:
        ra, rb = find(e.start), find(e.end)
        if ra == rb:
            cotree.append(e)
        else:
            parent[ra] = rb
            tree.append(e)
    adj = {}
    for e in tree:
        adj.setdefault(e.start, []).append((e.end, e, 1.0))
        adj.setdefault(e.end, []).append((e.start, e, -1.0))

    def tree_path(a, b):
        """a → b 트리 경로의 [(변, 방향 부호)]."""
        prev = {a: None}
        queue = [a]
        while queue:
            u = queue.pop(0)
            if u == b:
                break
            for w, e, sgn in adj.get(u, []):
                if w not in prev:
                    prev[w] = (u, e, sgn)
                    queue.append(w)
        path, u = [], b
        while prev.get(u) is not None:
            pu, e, sgn = prev[u]
            path.append((e, sgn))
            u = pu
        return path[::-1]

    refs, q0 = [], []
    for k, e in enumerate(cotree):
        key, label = e.chain[0] if e.chain else (None, None)
        if key is None:
            continue
        refs.append(_ref_for(ctx, key, label))
        q0.append(float(y_guess_flow(key, label)))
        qk = f"inertia.q{len(refs) - 1}"
        e.loops.append((qk, 1.0))
        for te, sgn in tree_path(e.end, e.start):
            te.loops.append((qk, sgn))
    if not refs:
        return None, edges
    for e in edges:
        if not e.loops:
            continue
        for key, label in e.chain:
            comp = ctx.parts.get(key) or ctx.comps.get(key)
            if key == "core":
                fl = ctx.parts["fluid"]
                fl.inertia_loops = dict(fl.inertia_loops or {})
                fl.inertia_loops[label] = list(e.loops)
            elif key == "sg":
                ctx.parts["sg_he"].pipe.inertia_loops = list(e.loops)
            elif hasattr(comp, "inertia_loops"):
                comp.inertia_loops = list(e.loops)
    return InertiaLoops(refs, q0), edges
