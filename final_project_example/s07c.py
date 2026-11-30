from minilite.sim import Simulation, steady

print(" 출력(MW)  유량(kg/s)  노심 ΔT(K)  유량비  (출력비)^(1/3)")
m_ref = None
for p in (0.3, 0.6, 1.2, 2.4):
    sim = Simulation("sfr30.inp")
    steady(sim)
    sim.kin_on, sim.power, sim.dp0 = False, p * 1e6, 0.0   # 펌프 없음
    sim.run(20000.0, 0.5)
    lp, c = sim.loop, sim.fuel.cells
    rise = lp.T[c[-1]] - lp.T[c[0] - 1]
    m_ref = m_ref or lp.m
    print(f"{p:8.1f}  {lp.m:10.2f}  {rise:10.1f}  {lp.m / m_ref:6.3f}"
          f"  {(p / 0.3) ** (1 / 3):8.3f}")
