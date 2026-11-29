from minilite.loop import CP, rho

# 칸 하나(CORE-3): 위 칸에서 412.81 °C 가 들어오고 7.678 MW 를 받는다.
m, t_up, q = 152.0, 412.81, 7.678e6
mass = rho(450.0) * 0.0554 * 0.5               # 칸 질량 (kg)
print(f"칸 질량 {mass:.1f} kg, 머무는 시간 {mass / m:.3f} s")
for dt in (0.05, 0.5):
    te = ti = t_up                              # 처음: 들어오는 온도
    for _ in range(round(5.0 / dt)):            # 5 초
        # 전진(양해): 지금 온도로 변화율을 계산
        te = te + dt * (m * CP * (t_up - te) + q) / (mass * CP)
        # 후진(음해): 다음 온도로 변화율을 계산 → 한 줄 식으로 풂
        ti = (mass * CP / dt * ti + m * CP * t_up + q) \
            / (mass * CP / dt + m * CP)
    print(f"dt = {dt:4.2f} s  전진 {te:12.2f}  후진 {ti:8.2f} °C")
print(f"정답(정상) {t_up + q / (m * CP):.2f} °C")
