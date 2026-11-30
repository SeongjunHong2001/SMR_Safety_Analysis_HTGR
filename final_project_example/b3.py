import numpy as np

from minilite.core import BETA, GEN, LAM, Power

rho = 50e-5                                  # +50 pcm 계단
p = Power(30e6, (0.0, 0.0, 0.0))             # 되먹임 없음
p.ref, p.rho_ext = np.zeros(3), lambda t: 50.0
t, dt, out = 0.0, 1e-3, {}
while t < 100.0 - 1e-9:
    p.step(dt, t + dt, np.zeros(3))
    t += dt
    for tp in (0.1, 50.0, 100.0):
        if abs(t - tp) < dt / 2:
            out[tp] = p.n
print(f"즉발 도약: 코드 {out[0.1]:.4f}, 손계산 β/(β-ρ) "
      f"{BETA / (BETA - rho):.4f}")
# 안정 주기: Λω² + (Λλ + β - ρ)ω - ρλ = 0 의 양의 근
a, b, c = GEN, GEN * LAM + BETA - rho, -rho * LAM
w = (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a)
w_code = np.log(out[100.0] / out[50.0]) / 50.0
print(f"안정 주기: 코드 {1 / w_code:.2f} s, 손계산 {1 / w:.2f} s")
