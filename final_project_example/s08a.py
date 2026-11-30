import numpy as np

q, t_cool = 1.0e4, 450.0             # 선출력 (W/m), 냉각재 (°C)
rf, rc, h = 3.9e-3, 5.0e-3, 9.0e4    # 연료 반경, 피복 바깥 (m), 막 h
k_fuel, k_clad = 20.0, 25.0          # 열전도도 (W/(m K))
steps = [("막", 1 / (2 * np.pi * rc * h)),
         ("피복", np.log(rc / rf) / (2 * np.pi * k_clad)),
         ("연료 안(평균까지)", 1 / (8 * np.pi * k_fuel))]
t = t_cool
print(f"냉각재          {t:7.1f} °C")
for name, r in steps:                # 바깥에서 안으로 올라간다
    t += q * r
    print(f"+ {name:12s} {q * r:5.1f} K → {t:7.1f} °C")
print(f"연료 중심       {t + q / (8 * np.pi * k_fuel):7.1f} °C")
print(f"저항 합 {sum(r for _, r in steps):.5f} m K/W")
