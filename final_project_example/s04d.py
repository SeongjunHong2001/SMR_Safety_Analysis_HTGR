import numpy as np

c, ua, t_air = 47.2e6, 461.5, 30.0
dt, T, t = 60.0, 355.0, 1.0
hist = []
while t < 72 * 3600.0:
    q1 = 30.0e6 * 0.0622 * ((t + dt)**-0.2 - (t + dt + 1e8)**-0.2)
    T = (T + dt * (q1 + ua * t_air) / c) / (1.0 + dt * ua / c)
    t = t + dt
    hist.append((t, T))
hist = np.array(hist)
i = np.argmax(hist[:, 1])
print(f"최고 {hist[i, 1]:.1f} °C at {hist[i, 0] / 3600:.1f} h")
print(f"72 h 뒤 {hist[-1, 1]:.1f} °C")
