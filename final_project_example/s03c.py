import numpy as np

from minilite.core import E_D, LAM_D

t = np.logspace(0, np.log10(3e5), 300)          # 1 s ~ 3.5 일
ww = 0.0622 * (t**-0.2 - (t + 1.0e8)**-0.2)     # Way–Wigner
bucket = np.exp(-np.outer(t, LAM_D)) @ E_D      # 물통 세 개의 합
err = bucket / ww - 1.0
print("물통 붕괴상수 (1/s):", LAM_D)
print("물통 몫 (-):", E_D, " 합", round(E_D.sum(), 4))
for tt in (1.0, 100.0, 3600.0, 86400.0):
    b = np.exp(-LAM_D * tt) @ E_D
    w = 0.0622 * (tt**-0.2 - (tt + 1.0e8)**-0.2)
    print(f"{tt:8.0f} s  물통 {b:.5f}  Way–Wigner {w:.5f}")
print(f"최대 상대 오차 {np.abs(err).max():.0%}")
