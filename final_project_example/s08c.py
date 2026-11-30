from minilite.sim import Simulation

sim = Simulation("sfr30.inp")
fu = sim.fuel
print("칸      출력 몫   C (kJ/K)   R (K/W)    τ (s)")
for k, i in enumerate(fu.cells):
    print(f"{sim.loop.names[i]:6s}  {fu.share[k]:.3f}   "
          f"{fu.c / 1e3:8.1f}   {fu.r:.2e}  {fu.c * fu.r:5.2f}")
print(f"몫의 합 {fu.share.sum():.3f}")
