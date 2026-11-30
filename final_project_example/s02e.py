def rho_na(t_c):
    """나트륨 밀도 선형식 (kg/m3). t_c 는 °C."""
    return 1014.0 - 0.235 * (t_c + 273.15)


def phase(t_c):                  # 대기압에서 나트륨의 상태
    if t_c < 97.8:
        return "고체"
    elif t_c >= 883.0:
        return "기체"
    return "액체"


for t in [50.0, 355.0, 510.0, 900.0]:
    print(f"{t:6.1f} °C  {rho_na(t):6.1f} kg/m3  {phase(t)}")
