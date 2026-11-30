c, q, ua, t_air = 47.2e6, 0.30e6, 461.5, 30.0
tau = c / ua                                 # 시간상수 (s)
print(f"시간상수 {tau / 3600:.1f} h,  2배 {2 * tau / 3600:.1f} h")
for dt_h in (20.0, 60.0, 80.0):
    dt = dt_h * 3600.0
    tf = tb = 355.0                          # 전진, 후진
    for _ in range(int(720 / dt_h)):         # 720 h 까지
        tf = tf + dt * (q - ua * (tf - t_air)) / c
        tb = (tb + dt * (q + ua * t_air) / c) / (1 + dt * ua / c)
    print(f"dt {dt_h:4.0f} h  전진 {tf:12.1f}  후진 {tb:7.1f} °C")
print(f"평형 온도 {t_air + q / ua:.1f} °C")
