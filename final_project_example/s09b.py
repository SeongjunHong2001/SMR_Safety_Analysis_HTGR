import numpy as np

from minilite.core import E_D, Power

kin = Power(30.0e6, (0.0, 0.0, 0.0))
kin.ref = np.zeros(3)
kin.rho_ext = lambda t: -1650.0          # 제어봉: -5 $
t, dt = 0.0, 1.0e-3
print("  t (s)   P/P0     n      붕괴열  Way–Wigner")
for tp in (1.0, 10.0, 100.0, 1000.0, 3600.0):
    while t < tp - 1e-9:
        h = min(dt, tp - t)
        p = kin.step(h, t + h, np.zeros(3))
        t += h
        dt = min(5.0, 1.02 * dt)          # 간격을 서서히 키움
    d = p / kin.q0 - (1 - E_D.sum()) * kin.n
    ww = 0.0622 * (tp**-0.2 - (tp + 1e8) ** -0.2)
    print(f"{tp:7.0f}  {p / kin.q0:.4f}  {kin.n:.4f}  {d:.4f}"
          f"  {ww:.4f}")
