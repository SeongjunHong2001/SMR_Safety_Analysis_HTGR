"""새 사고 만들기: 펌프가 서고, 제어봉이 늦게(5 s 뒤) 들어간다."""
from minilite.sim import Simulation, probe, ramp, steady

for t_rod in (0.5, 5.0, 20.0):       # 제어봉이 들기 시작하는 시각(s)
    sim = Simulation("sfr30.inp")
    steady(sim)
    sim.trip = 0.0                            # ① 펌프 정지
    sim.kin.rho_ext = lambda t, a=t_rod: ramp(t, a, a + 1.0, -1650.0)
    r = sim.run(300.0, 0.1, probe)            # ② 300 s 계산
    i = r[:, 5].argmax()
    print(f"제어봉 {t_rod:4.1f} s: 고온 출구 최고 {r[i, 5]:.1f} °C"
          f" ({r[i, 0]:.0f} s)")
