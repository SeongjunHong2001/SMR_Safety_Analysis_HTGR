temps = [100.0, 355.0, 400.0, 510.0, 883.0]   # °C
for t in temps:
    rho = 1014.0 - 0.235 * (t + 273.15)       # 식의 T 는 켈빈
    print(t, round(rho, 1))
print("개수:", len(temps), " 첫 값:", temps[0], " 끝 값:", temps[-1])
