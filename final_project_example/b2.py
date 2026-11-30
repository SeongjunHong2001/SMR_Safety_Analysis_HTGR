from minilite.loop import CP, G, rho
from minilite.sim import Simulation

K, A, DH = 40.0, 0.01, 4.0              # K 합, 단면적, 높이 차(m)
print(" Q (kW)  코드 m   손계산 m  (kg/s)  차이")
for q in (25e3, 50e3, 100e3, 200e3):
    sim = Simulation("nc.inp")
    sim.power = q                       # 동특성 끔: 출력 고정
    sim.run(4000.0, 0.5)
    lp = sim.loop
    tm = lp.T.mean()                    # 루프 평균 온도
    r = rho(tm)
    beta = 0.235 / r                    # 열팽창계수 = -(dρ/dT)/ρ
    m_hand = (2 * r**2 * A**2 * G * beta * DH * q
              / (CP * K)) ** (1 / 3)
    print(f"{q / 1e3:6.0f}  {lp.m:7.3f}  {m_hand:8.3f}"
          f"          {lp.m / m_hand - 1:+.1%}")
# 차이의 원인: 냉각부가 열을 빼는 높이(열중심)
cl = sim.cells("CL")
q_out = sim.ua[cl] * (lp.T[cl] - sim.t_out[cl])   # 칸별 냉각 (W)
z_c = (q_out * lp.z[cl]).sum() / q_out.sum()
print(f"냉각부 열중심 {z_c:.3f} m (가정 4.5 m)"
      f" → 높이 차 {z_c - 0.5:.3f} m")
m_fix = m_hand * ((z_c - 0.5) / DH) ** (1 / 3)
print(f"보정한 손계산 {m_fix:.3f} kg/s"
      f" (200 kW)")
