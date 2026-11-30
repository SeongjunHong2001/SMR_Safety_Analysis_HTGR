"""사고 4종을 계산해 판정 기준과 비교한다. → outputs/scen.npz"""
import copy

import numpy as np

from judge import LIMIT_BOIL, LIMIT_CLAD, hot
from minilite.sim import Simulation, accident, probe, steady

base = Simulation("sfr30.inp")
steady(base)
save = {}
print("사고   P최고  고온출구 (시각)  피복   연료중심  여유(K)")
for name in ("plof", "ulof", "utop", "ulohs"):
    sim = copy.deepcopy(base)
    accident(sim, name)

    def watch(s):                             # 관측값 + 고온 봉 판정
        return probe(s) + hot(s)
    r = sim.run(600.0, 0.1, watch)            # 11장 B4 로 정한 간격
    i = r[:, 7].argmax()
    print(f"{name:5s} {r[:, 1].max():5.2f}  {r[i, 7]:6.1f}"
          f" ({r[i, 0]:4.0f} s)  {r[:, 8].max():6.1f}"
          f"  {r[:, 9].max():6.1f}"
          f"  {LIMIT_BOIL - r[i, 7]:4.0f} / "
          f"{LIMIT_CLAD - r[:, 8].max():4.0f}")
    save[name] = r
np.savez("outputs/scen.npz", **save)
