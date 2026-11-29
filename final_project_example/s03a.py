import numpy as np

t = np.array([1.0, 10.0, 100.0, 1000.0, 3600.0, 86400.0])  # s
frac = 0.0622 * (t**-0.2 - (t + 1.0e8)**-0.2)   # Way–Wigner
q_kw = 30.0e6 * frac / 1000.0
for ti, qi in zip(t, q_kw):
    print(f"{ti:8.0f} s  {qi:7.1f} kW")
tt = np.linspace(1.0, 3600.0, 3600)
e = np.trapezoid(30.0e6 * 0.0622 * (tt**-0.2 - (tt + 1e8)**-0.2), tt)
print(f"첫 1시간 붕괴열 에너지 {e / 1e9:.2f} GJ")
