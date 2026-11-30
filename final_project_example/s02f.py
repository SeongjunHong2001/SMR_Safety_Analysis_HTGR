design = {"q0": 30.0e6, "t_in": 355.0, "t_out": 510.0}
loads = [1.0, 0.75, 0.5, 0.25]        # 출력 비율 (-)
flows = []                            # 빈 리스트
for f in loads:
    q = design["q0"] * f
    dt = design["t_out"] - design["t_in"]
    flows.append(q / (1270.0 * dt))   # 리스트 끝에 붙인다
for f, m in zip(loads, flows):
    print(f"출력 {f:4.0%}  유량 {m:6.1f} kg/s")
