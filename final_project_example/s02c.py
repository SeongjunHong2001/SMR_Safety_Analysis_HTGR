n_pin = 1200                       # 정수 int
h_core = 2.5                       # 실수 float
name = "THINK-SFR30"               # 문자열 str
qlin = 30.0e6 / (n_pin * h_core)   # 평균 선출력 (W/m)
print(name, type(n_pin), type(h_core), type(name))
print(f"평균 선출력 {qlin / 1000:.1f} kW/m")
print(2 ** 10, 7 / 2, 7 // 2, 7 % 2)
