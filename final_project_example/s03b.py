import matplotlib.pyplot as plt
import numpy as np

t = np.logspace(0, 6, 200)                       # 1 s ~ 1e6 s
frac = 0.0622 * (t**-0.2 - (t + 1.0e8)**-0.2)
fig, ax = plt.subplots(figsize=(6, 4))
ax.loglog(t, frac * 100, lw=2)
ax.set_xlabel("time after shutdown (s)")
ax.set_ylabel("decay heat (% of full power)")
ax.grid(True, which="both", alpha=0.3)
fig.savefig("outputs/s03b.png", dpi=150)
print("저장: outputs/s03b.png")
