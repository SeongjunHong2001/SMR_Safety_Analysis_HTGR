from minilite.sim import Simulation, steady

print(" t(s)   유량 dt=1 s   유량 dt=0.5 s   (kg/s, 0.6 MW)")
sims = {}
for dt in (1.0, 0.5):
    sim = Simulation("sfr30.inp")
    steady(sim)
    sim.kin_on, sim.power, sim.dp0 = False, 0.6e6, 0.0
    sims[dt] = sim
for t in (20, 50, 100, 150, 200, 300, 400):
    for dt, sim in sims.items():
        sim.run(t, dt)
    m1, m2 = sims[1.0].loop.m, sims[0.5].loop.m
    print(f"{t:5d}  {m1:11.2f}  {m2:13.2f}")
