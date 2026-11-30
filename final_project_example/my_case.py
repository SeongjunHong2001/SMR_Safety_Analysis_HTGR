"""입력 덱 하나로 정상 상태와 사고를 돌리고 그래프를 저장한다.

사용: python my_case.py <입력 덱> <사고>
예:   python my_case.py sfr30.inp ulof
사고: plof · ulof · utop · ulohs
"""
import sys

import matplotlib.pyplot as plt
from matplotlib import font_manager

from minilite.sim import Simulation, accident, probe, steady

have = {f.name for f in font_manager.fontManager.ttflist}
KOREAN = ("Malgun Gothic", "AppleGothic", "NanumGothic", "Pretendard")
for fam in KOREAN:
    if fam in have:                           # 설치된 한글 글꼴 하나
        plt.rcParams["font.family"] = fam
        break
plt.rcParams["axes.unicode_minus"] = False

deck, name = sys.argv[1], sys.argv[2]
sim = Simulation(deck)
steady(sim)                                   # 정상 상태 만들기
r0 = probe(sim)
print(f"{deck}: 칸 {len(sim.loop.V)}개, 유량 {r0[2] * 152:.1f} kg/s,"
      f" 출구 {r0[4]:.1f} °C")
accident(sim, name)                           # 사고 시작
r = sim.run(600.0, 0.1, probe)                # 600 s, 간격 0.1 s
i = r[:, 5].argmax()
print(f"{name}: 고온 출구 최고 {r[i, 5]:.1f} °C ({r[i, 0]:.0f} s),"
      f" 연료 최고 {r[:, 6].max():.1f} °C")
fig, ax = plt.subplots(3, 1, figsize=(6, 7), sharex=True)
cols = ((1, "출력 P/P0"), (2, "유량비"), (5, "고온 출구 (°C)"))
for a, (k, lab) in zip(ax, cols):
    a.plot(r[:, 0], r[:, k])
    a.set_ylabel(lab)
ax[-1].set_xlabel("시간 (s)")
out = f"outputs/case_{deck.split('.')[0]}_{name}.png"
fig.savefig(out, dpi=120)
print("그림:", out)
