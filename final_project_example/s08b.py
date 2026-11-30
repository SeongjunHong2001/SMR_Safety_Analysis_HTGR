import numpy as np

from minilite.core import Fuel

# 봉 1 m 를 칸 하나로: 열용량 C (J/K), 저항 R (K/W)
c = 15800.0 * 170.0 * np.pi * 3.9e-3**2
r = 0.00392
fu = Fuel([0], np.array([1.0]), c, r)
t0, t1 = 450.0 + 1.0e4 * r, 450.0 + 1.2e4 * r   # 10 → 12 kW/m
fu.Tf = np.array([t0])
print(f"C = {c:.1f} J/K, R = {r} K/W, τ = RC = {r * c:.2f} s")
dt, t, rows = 0.01, 0.0, [(0.0, t0)]
while t < 3.0 - 1e-9:                        # 12 kW/m 로 계단
    fu.step(dt, 1.2e4, np.array([450.0]))
    t += dt
    rows.append((t, fu.Tf[0]))
t_, tf = np.array(rows).T
rise = (tf - t0) / (t1 - t0)
print(f"연료 평균 {t0:.1f} → {t1:.1f} °C")
print(f"63 % 도달 {np.interp(0.632, rise, t_):.2f} s")
