"""판정용 고온 봉 온도 — 평균 봉의 계산값을 F 와 g 로 키운다."""
import numpy as np

from minilite.sim import K_CLAD, K_FUEL

LIMIT_BOIL, LIMIT_CLAD = 883.0, 700.0   # 비등점, 공정반응 하한 °C


def hot(sim, f=1.27, g=1.25, rf=3.9e-3, rc=5.0e-3, h=9.0e4):
    """[고온 출구, 고온 피복 안쪽 최고, 고온 연료 중심 최고] (°C).

    f: 고온 봉 출력 / 평균 봉 출력, g: 고온 봉 유량 / 평균 봉 유량.
    """
    lp, fu = sim.loop, sim.fuel
    t_in = lp.T[fu.cells[0] - 1]
    tc = lp.T[fu.cells]                       # 평균 채널 냉각재
    t_hot = t_in + f / g * (tc - t_in)        # 고온 채널 냉각재
    dt_f = f * (fu.Tf - tc)                   # 연료 평균 - 냉각재
    r_out = np.log(rc / rf) / (2 * np.pi * K_CLAD) \
        + 1 / (2 * np.pi * rc * h)            # 피복 + 막 (m K/W)
    r_in = 1 / (8 * np.pi * K_FUEL)           # 연료 평균 → 중심
    clad = t_hot + dt_f * r_out / fu.r_line
    center = t_hot + dt_f * (1 + r_in / fu.r_line)
    return [float(t_hot[-1]), float(clad.max()), float(center.max())]
