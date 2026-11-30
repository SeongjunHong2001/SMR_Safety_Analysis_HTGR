from minilite.loop import CP
from minilite.sim import Simulation, steady

sim = Simulation("sfr30.inp")
steady(sim)                                   # 출력 30 MW 고정
lp, cells = sim.loop, sim.fuel.cells
t_in, t_out = lp.T[cells[0] - 1], lp.T[cells[-1]]
q_core = lp.Q[cells].sum()                    # 연료봉이 준 열 (W)
dt_code = t_out - t_in
dt_hand = q_core / (lp.m * CP)                # 손계산: Q = m cp ΔT
print(f"노심 유량 {lp.m:.2f} kg/s, 받은 열 {q_core / 1e6:.4f} MW")
print(f"온도 상승: 코드 {dt_code:.3f} K, 손계산 {dt_hand:.3f} K")
print(f"차이 {dt_code / dt_hand - 1:+.1e}")
q_ihx = (sim.ua * (lp.T - sim.t_out))[sim.t_out > 100].sum()
q_rv = (sim.ua * (lp.T - sim.t_out))[sim.t_out < 100].sum()
print(f"열 수지: 노심 {q_core / 1e6:.4f} = IHX {q_ihx / 1e6:.4f}"
      f" + RV {q_rv / 1e6:.4f} MW")
