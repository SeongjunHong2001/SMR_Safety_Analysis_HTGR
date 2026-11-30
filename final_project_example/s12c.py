from minilite.sim import Simulation, accident, steady

sim = Simulation("sfr30.inp")
steady(sim)
accident(sim, "ulohs")                # 2차측 열 제거가 10 s 에 끊김
lp, rv = sim.loop, sim.t_out < 100          # RV(용기 벽) 칸
sim.run(600.0, 0.1)
print(" 시각   P/P0    입구   출구   RV 제열(kW)")
for hr in (1, 6, 12, 24, 48):
    sim.run(hr * 3600.0, 0.5)               # 느린 구간: 간격 0.5 s
    q_rv = (sim.ua * (lp.T - sim.t_out))[rv].sum()
    t_in, t_out = lp.T[sim.inlet], lp.T[sim.fuel.cells[-1]]
    print(f"{hr:3d} h  {sim.power / sim.kin.q0:.4f}  {t_in:5.1f}"
          f"  {t_out:5.1f}  {q_rv / 1e3:7.1f}")
