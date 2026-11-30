import numpy as np

from minilite.loop import rho
from minilite.sim import Simulation, steady

sim = Simulation("sfr30.inp")
steady(sim)
lp = sim.loop
a_j = np.minimum(lp.A, np.roll(lp.A, -1))     # 접합부 단면적
loss = lp.K / (2 * rho(lp.T) * a_j**2) * lp.m**2
jn = {"LP": "JIN", "CORE-5": "JOUT", "HP": "JPX", "PX-6": "JCP"}
for i in np.nonzero(lp.K)[0]:
    name = jn[lp.names[i]]
    print(f"{name:5s} K {lp.K[i]:4.1f}  단면 {a_j[i]:.4f} m2"
          f"  손실 {loss[i] / 1e3:6.2f} kPa")
print(f"펌프 수두 {sim.dp0 / 1e3:6.2f} kPa,"
      f" 부력 {lp.buoyancy() / 1e3:5.2f} kPa,"
      f" 손실 합 {loss.sum() / 1e3:6.2f} kPa")
net = sim.dp0 + lp.buoyancy() - loss.sum()
print(f"펌프 + 부력 - 손실 = {net:.1f} Pa")
