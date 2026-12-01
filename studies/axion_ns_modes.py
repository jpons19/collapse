"""Modos radiales de una estrella de neutrones con condensado axionico, por evolucion no lineal.

    python -m studies.axion_ns_modes --star noaxion --tend_ms 10 --out ns_noaxion.npz
    python -m studies.axion_ns_modes --star nua6    --tend_ms 10 --out ns_nua6.npz

Datos iniciales: estrella BSk26 de S1 (workshop_fisica/axion_ns, data/axion/star_*.csv), con una
pequena perturbacion de velocidad v = A (r/R) dentro de la estrella y, opcionalmente, un pulso en
Pi. Se evoluciona con hidrodinamica + Klein-Gordon no lineales acoplados (pycollapse) y se guarda la
historia de rho_c, theta_c, etc. para extraer las frecuencias por FFT (--analyze).
"""
import argparse
import json
import os
import time

import numpy as np

from pycollapse import units
from pycollapse.axion import AxionField, AxionModel, load_s1_star
from pycollapse.eos.coldtable import ColdTableEOS
from pycollapse.grid import Grid
from pycollapse.solver import Simulation

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data", "axion")


def build(a):
    eos = ColdTableEOS(os.path.join(DATA, "eos_bsk26.csv"), gamma_th=a.gamma_th)
    with open(os.path.join(DATA, f"star_{a.star}.meta.json")) as fh:
        meta = json.load(fh)["parameters"]
    nu = meta["nu_a_kHz"]
    model = AxionModel(nu) if nu else None
    R = meta["R_km"]
    rmax = a.rmax if a.rmax else (R + 20.0 if model is None else meta["r_end_km"] + a.sponge_km)
    grid = Grid.uniform_geometric(a.r_uniform or R + 1.5, a.dr, rmax, a.n_out)
    rho_c = eos.pressure_to_rho(np.array([meta["p0_MeV_fm3"] * 1.3238333135663823e-06]))[0]
    rho_atm = a.atm * rho_c
    rho, eps, theta, Rt = load_s1_star(os.path.join(DATA, f"star_{a.star}.csv"), eos, model, grid, rho_atm)
    r = grid.r[grid.phys]
    v = np.where(r < Rt, a.vamp * r / Rt, 0.0)
    ax = None
    if model is not None:
        pi0 = a.piamp * np.exp(-((r - a.pi_r) / a.pi_w)**2) if a.piamp else None
        r_end = meta["r_end_km"]
        ax = AxionField(model, grid, theta, pi0, sponge=(r_end, rmax, a.sigma))
    sim = Simulation(grid, eos, rho, v, eps, np.full(grid.n, 0.5), limiter=a.limiter,
                     riemann="hllc", rk_order=a.rk, cfl=a.cfl, outer_bc="outflow",
                     rho_atm=rho_atm, atm_factor=a.atm_factor, axion=ax)
    info = dict(star=a.star, nu_a=nu, R=R, M=meta["M_msun"], ncell=grid.n, rmax=rmax,
                dr_min=float(grid.dr[grid.phys].min()))
    return sim, info


def evolve(sim, tend_ms, every=1, quiet=False):
    g = sim.g
    i_half = g.i0 + int(np.argmin(np.abs(g.r[g.phys] - 0.5 * g.r[g.phys][np.argmax(sim.rho[g.phys] < 1e-3 * sim.rho[g.i0])])))
    i_R = g.i0 + int(np.argmax(sim.rho[g.phys] < 1e-6 * sim.rho[g.i0]))
    hist = []
    t_end = tend_ms / units.MS_PER_KM
    cpu0 = time.time()
    while sim.t < t_end:
        sim.step()
        if sim.step_count % every == 0:
            d = sim.diagnostics()
            th_R = sim.theta[i_R] if sim.axion is not None else 0.0
            hist.append([d["t_ms"], d["rho_c"], sim.v[i_half], d["theta_c"], th_R, d["M_grav"],
                         d["M_bar"], d["alpha_c"]])
        if not quiet and sim.step_count % 5000 == 0:
            print(f"paso {sim.step_count:7d} t={units.time_to_ms(sim.t):7.3f} ms  rho_c={sim.rho[g.i0]:.6e}  "
                  f"theta_c={hist[-1][3]:.6f}  Mg={hist[-1][5]:.6f}  cpu={time.time() - cpu0:.0f}s", flush=True)
    return np.array(hist), time.time() - cpu0


def spectrum(t_ms, y, pad=8):
    """Espectro de y(t) (ventana de Hann, relleno con ceros). Frecuencias en kHz."""
    t = np.asarray(t_ms)
    tu = np.linspace(t[0], t[-1], len(t))
    yu = np.interp(tu, t, y)
    yu = (yu - yu.mean()) * np.hanning(len(yu))
    N = pad * len(yu)
    F = np.abs(np.fft.rfft(yu, N))
    f = np.fft.rfftfreq(N, tu[1] - tu[0])
    return f, F


def peaks(f, F, fmin=0.5, fmax=20.0, k=6, rel=1e-3):
    m = (f > fmin) & (f < fmax)
    idx = np.where(m[1:-1] & (F[1:-1] > F[:-2]) & (F[1:-1] > F[2:]) & (F[1:-1] > rel * F[m].max()))[0] + 1
    idx = idx[np.argsort(-F[idx])][:k]
    out = []
    for i in sorted(idx):
        a, b, c = np.log(F[i - 1]), np.log(F[i]), np.log(F[i + 1])
        dx = 0.5 * (a - c) / (a - 2 * b + c)                  # interpolacion parabolica del pico
        out.append((f[i] + dx * (f[1] - f[0]), F[i] / F[m].max()))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--star", default="noaxion", help="noaxion o nua6 (tablas de data/axion)")
    ap.add_argument("--dr", type=float, default=0.1, help="dr en la zona uniforme [km]")
    ap.add_argument("--r_uniform", type=float, default=None, help="radio de la zona uniforme [km]")
    ap.add_argument("--n_out", type=int, default=150, help="celdas geometricas exteriores")
    ap.add_argument("--rmax", type=float, default=None)
    ap.add_argument("--sponge_km", type=float, default=150.0, help="anchura de la esponja [km]")
    ap.add_argument("--sigma", type=float, default=0.05, help="amortiguamiento maximo [1/km]")
    ap.add_argument("--vamp", type=float, default=1e-3, help="amplitud de v = A r/R")
    ap.add_argument("--piamp", type=float, default=0.0, help="pulso inicial en Pi")
    ap.add_argument("--pi_r", type=float, default=5.0)
    ap.add_argument("--pi_w", type=float, default=2.0)
    ap.add_argument("--atm", type=float, default=1e-9, help="densidad de la atmosfera / rho_c")
    ap.add_argument("--atm_factor", type=float, default=100.0,
                    help="celdas con rho < atm_factor * rho_atm pasan a atmosfera en reposo")
    ap.add_argument("--gamma_th", type=float, default=2.0)
    ap.add_argument("--limiter", default="mc")
    ap.add_argument("--rk", type=int, default=3)
    ap.add_argument("--cfl", type=float, default=0.6)
    ap.add_argument("--tend_ms", type=float, default=10.0)
    ap.add_argument("--out", default="ns_modes.npz")
    a = ap.parse_args()
    sim, info = build(a)
    print(info, flush=True)
    hist, cpu = evolve(sim, a.tend_ms)
    np.savez(a.out, hist=hist, info=json.dumps(info), args=json.dumps(vars(a)))
    print(f"guardado {a.out}: {len(hist)} pasos, cpu = {cpu:.0f} s")
    for col, name in ((1, "rho_c"), (2, "v(R/2)"), (3, "theta_c")):
        if np.ptp(hist[:, col]) > 0:
            f, F = spectrum(hist[:, 0], hist[:, col])
            print(f"picos de {name} [kHz]:", ", ".join(f"{x:.3f} ({w:.2g})" for x, w in peaks(f, F)))


if __name__ == "__main__":
    main()
