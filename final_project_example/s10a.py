from minilite.sim import Simulation, steady

sim = Simulation("sfr30.inp")            # 카드 → 칸 14개
lp = sim.loop
print(f"칸 {len(lp.V)}개, 루프 관성 I = {lp.inertia:.1f} 1/m")
steady(sim)                              # 4000 s, 20 s 마다 제어
print(f"유량 {lp.m:.2f} kg/s, 펌프 수두 {sim.dp0 / 1e3:.1f} kPa")
print(f"2차측 온도 {sim.t_out[lp.idx['PX-1']]:.1f} °C")
print("칸       T (°C)")
for n in ("LP", "CORE-1", "CORE-3", "CORE-5", "HP", "PX-3", "CP"):
    print(f"{n:7s} {lp.T[lp.idx[n]]:7.2f}")
print(f"연료 최고 {sim.fuel.Tf.max():.1f} °C")
