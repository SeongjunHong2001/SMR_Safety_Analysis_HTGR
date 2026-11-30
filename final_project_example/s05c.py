from minilite.sim import Simulation

sim = Simulation("sfr30.inp")
lp = sim.loop
print(" i  이름      V(m3)   A(m2)   z(m)   T(°C)  위  K")
for i, n in enumerate(lp.names):
    print(f"{i:2d}  {n:7s} {lp.V[i]:7.3f} {lp.A[i]:7.4f}"
          f" {lp.z[i]:6.2f} {lp.T[i]:7.1f}"
          f" {lp.up[i]:3d} {lp.K[i]:4.1f}")
print(f"루프 관성 I = {lp.inertia:.1f} 1/m")
