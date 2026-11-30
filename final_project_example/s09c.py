import numpy as np

alpha = np.array([-0.6, -0.3, -0.5])     # pcm/K: 연료, 냉각재, 입구
names = ["연료 평균", "노심 냉각재", "입구(지지판)"]
d_t = np.array([30.0, 15.0, 10.0])       # 온도 상승 예 (K)
parts = alpha * d_t
for nm, a, dt, p in zip(names, alpha, d_t, parts):
    print(f"{nm:8s} {a:+.1f} pcm/K × {dt:4.1f} K = {p:+6.1f} pcm")
print(f"합 {parts.sum():+.1f} pcm = {parts.sum() / 330:+.3f} $")
