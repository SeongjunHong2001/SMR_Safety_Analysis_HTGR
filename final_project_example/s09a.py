import numpy as np

from minilite.core import BETA, GEN, LAM, Power

kin = Power(30.0e6, (0.0, 0.0, 0.0))     # 되먹임 끔
kin.ref = np.zeros(3)
kin.rho_ext = lambda t: 50.0             # +50 pcm 계단
t, dt, out = 0.0, 1.0e-3, {}
while t < 100.0 - 1e-9:
    kin.step(dt, t + dt, np.zeros(3))
    t += dt
    for tp in (0.1, 1.0, 50.0, 100.0):
        if abs(t - tp) < dt / 2:
            out[tp] = kin.n
rho = 50e-5
print(f"즉발 도약 β/(β-ρ) = {BETA / (BETA - rho):.4f}")
for tp, n in out.items():
    print(f"  t = {tp:5.1f} s   n = {n:.4f}")
# 1군 역시간 방정식 Λω² + (Λλ + β - ρ)ω - ρλ = 0 의 양의 근
w = np.roots([GEN, GEN * LAM + BETA - rho, -rho * LAM]).max()
print(f"안정 주기 1/ω = {1 / w:.1f} s, 코드 "
      f"{50 / np.log(out[100.0] / out[50.0]):.1f} s")
