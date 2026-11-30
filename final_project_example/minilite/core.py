"""노심: 연료봉(칸마다 연료 온도 하나)과 출력(지발중성자 1군)."""
import numpy as np

BETA, GEN, LAM = 330e-5, 4.0e-7, 0.08      # β (-), Λ (s), λ (1/s)
LAM_D = np.array([5e-2, 5e-4, 3e-6])       # 붕괴열 물통 (1/s)
E_D = np.array([0.03217, 0.01401, 0.00712])  # 물통 몫 (-)


class Fuel:
    """칸마다 연료 평균 온도 하나. 열은 저항 R 을 지나 냉각재로."""

    def __init__(self, cells, share, c_fuel, r_fuel):
        self.cells = cells            # 냉각재 칸 번호
        self.share = share            # 칸별 출력 몫 (합 1)
        self.c = c_fuel               # 칸 하나의 열용량 (J/K)
        self.r = r_fuel               # 연료 평균 → 냉각재 저항 (K/W)
        self.Tf = None

    def step(self, dt, power, t_cool):
        """C dTf/dt = q - (Tf - Tc)/R 음해 한 걸음. 냉각재 열 반환."""
        q = power * self.share
        self.Tf = ((self.c / dt) * self.Tf + q + t_cool / self.r) \
            / (self.c / dt + 1.0 / self.r)
        return (self.Tf - t_cool) / self.r


class Power:
    """점동특성 1군 + 붕괴열 3물통 + 온도 되먹임 3경로."""

    def __init__(self, q0, alpha):
        self.q0, self.alpha = q0, np.array(alpha)   # W, pcm/K
        self.n, self.c = 1.0, BETA / (GEN * LAM)
        self.h = E_D.copy()
        self.ref = None                       # 기준 온도 3개
        self.rho_ext = lambda t: 0.0          # 외부 반응도 (pcm)

    def step(self, dt, t, temps):
        """반응도를 정하고 n, c, 붕괴열을 음해로 한 걸음."""
        rho = (np.dot(self.alpha, temps - self.ref)
               + self.rho_ext(t)) * 1e-5
        a = np.array([[1 / dt - (rho - BETA) / GEN, -LAM],
                      [-BETA / GEN, 1 / dt + LAM]])
        rhs = [self.n / dt, self.c / dt]
        self.n, self.c = np.linalg.solve(a, rhs)
        g = dt * LAM_D
        self.h = (self.h + g * E_D * self.n) / (1 + g)
        return self.q0 * ((1 - E_D.sum()) * self.n + self.h.sum())
