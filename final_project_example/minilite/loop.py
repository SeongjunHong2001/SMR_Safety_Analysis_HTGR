"""루프 하나: 체적(칸)의 에너지식과 루프 유량의 운동량식."""
import numpy as np

G = 9.81                      # 중력 가속도 (m/s2)
CP = 1270.0                   # 나트륨 비열 (J/(kg K)), 일정
T_BOIL = 883.0                # 대기압 비등점 (°C)


def rho(t):
    """나트륨 밀도 (kg/m3) — 직선식 1014 - 0.235 T(K), t 는 °C."""
    return 1014.0 - 0.235 * (np.asarray(t) + 273.15)


class Loop:
    """체적을 흐름 순서로 잇고 마지막 체적이 첫 체적으로 돌아온다."""

    def __init__(self):
        self.names, self.V, self.A = [], [], []
        self.z, self.T = [], []
        self.K, self.pump = [], None  # 칸 i 에서 나가는 접합부의 K

    def add_volume(self, name, V, A, z, T):
        self.names += [name]
        self.V += [V]
        self.A += [A]
        self.z += [z]
        self.T += [T]
        self.K += [0.0]

    def add_pipe(self, name, n, A, L, z0, dz, T):
        """관을 n 칸으로 나눈다. T=(입구, 출구) 면 선형 분포."""
        t_in, t_out = T if isinstance(T, tuple) else (T, T)
        for k in range(n):
            f = (k + 0.5) / n
            self.add_volume(f"{name}-{k + 1}", A * L / n, A,
                            z0 + f * dz, t_in + f * (t_out - t_in))

    def freeze(self, m):
        """목록을 배열로 바꾸고 루프 관성 I = Σ (칸 길이 / 단면적)."""
        for key in ("V", "A", "z", "T", "K"):
            setattr(self, key, np.array(getattr(self, key), float))
        self.idx = {n: i for i, n in enumerate(self.names)}
        self.up = np.roll(np.arange(len(self.V)), 1)    # 위쪽 칸 번호
        self.inertia = float(np.sum(self.V / self.A**2))
        self.m = m  # 루프 유량 (kg/s)
        self.Q = np.zeros(len(self.V))                  # 받은 열 (W)

    def buoyancy(self):
        """부력 (Pa) = - Σ ρ g Δz, 칸 중심에서 다음 칸 중심까지."""
        dz = np.roll(self.z, -1) - self.z
        r = 0.5 * (rho(self.T) + rho(np.roll(self.T, -1)))
        return float(-np.sum(r * G * dz))

    def step_flow(self, dt, dp_pump):
        """I dm/dt = 펌프 + 부력 - R m|m| 을 음해로 한 걸음."""
        a_j = np.minimum(self.A, np.roll(self.A, -1))  # 접합부 단면적
        r = np.sum(self.K / (2 * rho(self.T) * a_j**2))
        d = self.inertia / dt + r * abs(self.m)
        self.m = (self.inertia / dt * self.m + dp_pump
                  + self.buoyancy()) / d

    def step_energy(self, dt, ua, t_out):
        """칸마다 M cp dT/dt = m cp (T_up - T) + Q - UA (T - T_out).

        ua · t_out: 칸마다 바깥(열교환기 · 외기)과의 열전달.
        """
        n = len(self.V)
        mc = rho(self.T) * self.V * CP
        w = abs(self.m) * CP
        a = np.diag(mc / dt + w + ua)
        up = self.up if self.m >= 0 else np.roll(np.arange(n), -1)
        a[np.arange(n), up] -= w               # 위쪽 칸에서 들어옴
        b = mc / dt * self.T + self.Q + ua * t_out
        self.T = np.linalg.solve(a, b)
