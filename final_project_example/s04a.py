c = 47.2e6           # 1차 풀 나트륨 열용량 (J/K)
q = 0.30e6           # 열원 (W) — 정지 1시간 뒤 붕괴열 수준
ua = 461.5           # RVACS 열컨덕턴스 (W/K)
t_air = 30.0         # 외기 (°C)
T, t, dt = 355.0, 0.0, 3600.0      # 온도 (°C), 시각 (s), 간격 (s)
while t < 72 * 3600.0:
    dTdt = (q - ua * (T - t_air)) / c
    T = T + dt * dTdt              # 전진 오일러 한 걸음
    t = t + dt
print(f"72 h 뒤 풀 온도 {T:.2f} °C")
