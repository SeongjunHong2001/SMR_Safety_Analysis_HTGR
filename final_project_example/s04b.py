import numpy as np

c, q, ua, t_air, t0 = 47.2e6, 0.30e6, 461.5, 30.0, 355.0
t_end = 72 * 3600.0
t_eq, tau = t_air + q / ua, c / ua            # 평형 온도, 시간상수
exact = t_eq + (t0 - t_eq) * np.exp(-t_end / tau)
for dt in [14400.0, 7200.0, 3600.0, 1800.0]:
    T = t0
    for _ in range(int(t_end / dt)):
        T = T + dt * (q - ua * (T - t_air)) / c
    print(f"dt {dt:7.0f} s  T {T:.4f}  오차 {T - exact:+.4f} K")
print(f"해석해 {exact:.4f}  T_eq {t_eq:.1f}  tau {tau / 3600:.1f} h")
