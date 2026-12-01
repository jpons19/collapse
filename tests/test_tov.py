"""Estabilidad de una estrella TOV (politropo Gamma=2, K=100, rho_c=1.28e-3 en M_sun=1).

Como script:  python -m tests.test_tov [--n 200] [--tend_ms 5] [--plot]
Con pytest:   pytest tests/test_tov.py

La densidad central debe oscilar con amplitud pequena alrededor del valor inicial
(modos radiales F = 1.44 kHz, H1 = 3.96 kHz, ... de Font et al. 2002), sin deriva
secular, y la masa barionica debe conservarse a precision de maquina.
"""
import argparse
import time

import numpy as np

from pycollapse import units
from pycollapse.eos import PolytropeEOS
from pycollapse.grid import Grid
from pycollapse.initial import solve_tov, map_tov
from pycollapse.solver import Simulation


def run(n=200, rmax=20.0, tend_ms=5.0, limiter="mc", plot=False, quiet=False,
        riemann="hllc", rk_order=2, cfl=0.8, recon="eps"):
    L = units.MSUN_KM                       # 1 M_sun en km
    K = 100.0 * L**2                        # Gamma=2: K tiene dimension de longitud^2
    gamma = 2.0
    rho_c = 1.28e-3 / L**2
    tov = solve_tov(K, gamma, rho_c, dr=1e-3)
    if not quiet:
        print(f"TOV: M = {tov['M'] / L:.4f} M_sun, R = {tov['R']:.3f} km")

    grid = Grid.uniform(n, rmax)
    rho_atm = 1e-10 * rho_c
    rho, inside = map_tov(grid, tov, rho_atm)
    eos = PolytropeEOS(K, gamma)
    eps = eos.eps_cold(rho)
    sim = Simulation(grid, eos, rho, np.zeros(n), eps, np.full(n, 0.5),
                     limiter=limiter, outer_bc="outflow", rho_atm=rho_atm,
                     atm_factor=100.0, riemann=riemann, rk_order=rk_order, cfl=cfl, recon=recon)

    t_end = tend_ms / units.MS_PER_KM
    hist = []
    t0 = time.time()
    while sim.t < t_end:
        sim.step()
        if sim.step_count % 10 == 0:
            d = sim.diagnostics()
            hist.append((d["t_ms"], sim.rho[grid.i0] / rho_c, d["M_bar"], d["vmax"], d["vmin"]))
    h = np.array(hist)
    dev = h[:, 1] - 1.0
    if not quiet:
        print(f"n={n}  pasos={sim.step_count}  cpu={time.time() - t0:.1f}s")
        print(f"  rho_c/rho_c0: min={h[:, 1].min():.5f} max={h[:, 1].max():.5f} "
              f"final={h[-1, 1]:.5f}")
        print(f"  M_bar: inicial={h[0, 2]:.6f} final={h[-1, 2]:.6f}")
        print(f"  |v|max = {np.abs(h[:, 3:]).max():.2e}")
        print(f"  alpha_c = {sim.alpha[grid.i0]:.4f}")
    if plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6, 3.5))
        ax.plot(h[:, 0], h[:, 1])
        ax.set_xlabel("t [ms]")
        ax.set_ylabel(r"$\rho_c/\rho_{c,0}$")
        ax.set_title(f"TOV Gamma=2, n={n}")
        fig.tight_layout()
        fig.savefig(f"tov_n{n}.png", dpi=150)
    return h, sim, tov


def test_tov_stable():
    h, sim, tov = run(n=100, tend_ms=1.0, quiet=True)
    assert abs(tov["M"] / units.MSUN_KM - 1.400) < 2e-3           # masa gravitatoria TOV
    assert abs(h[0, 2] - 1.506) < 2e-3                             # masa barionica
    assert np.abs(h[:, 1] - 1.0).max() < 1.5e-2                    # rho_c estable
    assert abs(h[-1, 2] / h[0, 2] - 1.0) < 1e-10                   # conservacion de masa
    assert sim.c2p_failures == 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--rmax", type=float, default=20.0)
    ap.add_argument("--tend_ms", type=float, default=5.0)
    ap.add_argument("--limiter", default="mc", choices=["minmod", "vanleer", "mc", "ppm"])
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()
    run(a.n, a.rmax, a.tend_ms, a.limiter, a.plot)
