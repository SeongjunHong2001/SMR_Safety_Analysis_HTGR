"""입력 덱으로 계통을 짓고 시간을 진행한다."""
import numpy as np

from .core import Fuel, Power
from .deck import read_deck
from .loop import Loop

K_FUEL, K_CLAD, RC_FUEL = 20.0, 25.0, 15800.0 * 170.0   # 연료·피복


def chopped_cosine(n, ext=1.3):
    """축 방향 출력 몫(합 1). ext = 외삽 높이 / 노심 높이."""
    z = np.linspace(-0.5, 0.5, n + 1) / ext
    s = np.sin(np.pi * z)
    return np.diff(s) / (s[-1] - s[0])


class Simulation:
    def __init__(self, path):
        lp, f = Loop(), {}
        for kind, name, c in read_deck(path):
            f[kind, name] = c
            if kind == "volume":
                lp.add_volume(name, c["V"], c["A"], c["z"], c["T"])
            elif kind == "pipe":
                lp.add_pipe(name, int(c["n"]), c["A"], c["L"],
                            c["z0"], c["dz"], c["T"])
        self.loop = lp
        self.build(f)
        self.t = 0.0
        self.power = self.kin.q0
        self.kin_on, self.trip = False, None

    def cells(self, name):
        """관 이름 → 칸 번호 목록(체적이면 하나)."""
        lp = self.loop
        return [i for i, n in enumerate(lp.names)
                if n == name or n.startswith(name + "-")]

    def build(self, f):
        lp = self.loop
        lp.freeze(0.0)
        n = len(lp.V)
        self.ua, self.t_out = np.zeros(n), np.zeros(n)
        for (kind, name), c in f.items():
            if kind in ("junction", "pump"):
                lp.K[self.cells(c["from"])[-1]] += c.get("K", 0.0)
            if kind == "pump":
                self.dp0, self.tau, lp.m = c["dp0"], c["tau"], c["m"]
            if kind in ("sink", "wall"):
                cl = self.cells(c["vol"])
                self.ua[cl] = c["ua"] / len(cl)
                self.t_out[cl] = c["tout"]
            if kind == "fuel":
                self.fuel = self.make_fuel(c)
            if kind == "kinetics":
                self.kin = Power(c["q0"], (c["af"], c["ac"], c["ag"]))
                self.inlet = self.cells(c["inlet"])[0]

    def make_fuel(self, c):
        """연료봉 N 개를 칸마다 '연료 온도 하나'로 묶는다."""
        cl = self.cells(c["vol"])
        rf, rc, h = c["rf"], c["rc"], c["h"]
        length = c["rods"] * c["height"] / len(cl)  # 칸당 봉 길이 합
        r_line = (1 / (8 * np.pi * K_FUEL)               # 연료 안
                  + np.log(rc / rf) / (2 * np.pi * K_CLAD)   # 피복
                  + 1 / (2 * np.pi * rc * h))            # 막
        fu = Fuel(cl, chopped_cosine(len(cl)),
                  RC_FUEL * np.pi * rf**2 * length, r_line / length)
        fu.Tf = self.loop.T[cl].copy()
        fu.r_line, fu.length = r_line, length
        return fu

    def temps(self):
        """되먹임 온도: 연료 평균, 노심 냉각재 평균, 입구."""
        fu, lp = self.fuel, self.loop
        return np.array([np.dot(fu.share, fu.Tf),
                         lp.T[fu.cells].mean(), lp.T[self.inlet]])

    def pump_head(self, t):
        """펌프 수두(Pa). 정지 뒤 회전수 1/(1+t/τ), 수두 ∝ 회전수²."""
        if self.trip is None or t < self.trip:
            return self.dp0
        return self.dp0 / (1 + (t - self.trip) / self.tau) ** 2

    def step(self, dt):
        """한 걸음: 출력 → 연료 → 유량 → 칸 온도."""
        lp, t = self.loop, self.t + dt
        if self.kin_on:
            self.power = self.kin.step(dt, t, self.temps())
        lp.Q[:] = 0.0
        lp.Q[self.fuel.cells] = self.fuel.step(dt, self.power,
                                               lp.T[self.fuel.cells])
        lp.step_flow(dt, self.pump_head(t))
        if getattr(self, "lose_sink", None):           # ULOHS: UA → 0
            k = max(0.0, 1.0 - t / self.lose_sink)
            sink = self.t_out > 100
            self.ua[sink] = self.ua_sink0[sink] * k
        lp.step_energy(dt, self.ua, self.t_out)
        self.t = t

    def run(self, t_end, dt, probe=None):
        """t_end 까지 같은 간격 dt 로 진행. probe(sim) 값을 모은다."""
        out = [probe(self)] if probe else []
        while self.t < t_end - 1e-9:
            self.step(min(dt, t_end - self.t))
            if probe:
                out.append(probe(self))
        return np.array(out)


def steady(sim, t_end=4000.0, m_target=152.0, t_inlet=355.0):
    """출력 고정으로 돌리며 펌프 수두와 2차측 온도를 맞춘다."""
    lp = sim.loop
    sink = sim.t_out > 100                 # 열교환기 칸(외기 칸 제외)
    for _ in range(int(t_end / 20)):
        sim.run(sim.t + 20.0, 1.0)
        sim.dp0 *= (m_target / lp.m) ** 2              # 유량 맞추기
        sim.t_out[sink] += 0.3 * (
            t_inlet - lp.T[sim.inlet])  # 입구 온도 맞추기
    sim.kin.ref = sim.temps()                          # 되먹임 기준
    sim.t, sim.kin_on = 0.0, True


def ramp(t, t0, t1, v):
    """t0 에서 t1 까지 0 → v, 그 뒤 v."""
    return v * min(max((t - t0) / (t1 - t0), 0.0), 1.0)


def accident(sim, name):
    """사고 조건: plof · ulof · utop · ulohs."""
    if name in ("plof", "ulof"):
        sim.trip = 0.0                                 # 펌프 정지
    if name == "plof":
        sim.kin.rho_ext = lambda t: ramp(t, 0.5, 1.5, -1650.0)
    if name == "utop":
        sim.kin.rho_ext = lambda t: ramp(t, 0.0, 10.0, 99.0)
    if name == "ulohs":  # 2차측 열 제거 끊김
        sim.ua_sink0 = sim.ua.copy()
        sim.lose_sink = 10.0


def probe(sim, f_hot=1.27, g_hot=1.25):
    """[t, P/P0, 유량비, 입구, 평균 출구, 고온 출구, 연료 최고].

    고온 채널: 봉 출력이 평균의 f_hot 배, 봉당 유량이 g_hot 배.
    """
    lp, fu = sim.loop, sim.fuel
    t_in, t_out = lp.T[fu.cells[0] - 1], lp.T[fu.cells[-1]]
    t_hot = t_in + f_hot / g_hot * (t_out - t_in)
    return [sim.t, sim.power / sim.kin.q0, lp.m / 152.0, t_in, t_out,
            t_hot, float(fu.Tf.max())]
