"""Programa principal: colapso de nucleo y rebote.

Ejemplos (desde la raiz del repositorio):

  # Referencia basica: politropo Gamma=4/3 (rho_c = 1e10 g/cc) con EOS hibrida
  python run_collapse.py

  # Perfil inicial data/sn00000 con EOS hibrida (eps = eps_cold)
  python run_collapse.py --model sn00000

  # Perfil inicial data/sn00000 con LS180 tabulada, desleptonizacion Ye(rho) y
  # presion de neutrinos atrapados
  python run_collapse.py --model sn00000 --eos ls180 --yeofrho --nu_pressure

La salida es un .npz con:
  hist      : una fila por paso, columnas HIST_COLUMNS
  t_bounce  : instante del rebote [ms] (maximo global de rho_c), NaN si no hubo rebote
  snap_*    : instantaneas (t, r, rf, rho, v, eps, ye, p, m, alpha, X, T) en unidades
              geometricas (km), una fila por instantanea
"""
import argparse
import os
import time

import numpy as np

from . import units
from .deleptonization import YeOfRho
from .eos import HybridEOS
from .grid import Grid
from .initial import map_tov, read_fortran_model, read_rapid_temperature, solve_tov
from .solver import Simulation

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
EOS_TABLES = {"ls180": os.path.join(ROOT, "eostables",
                                    "LS180_234r_136t_50y_analmu_20091212_SVNr26.h5")}
HIST_COLUMNS = ("t_ms", "rho_c", "vmin", "vmax", "M_grav", "M_bar", "alpha_c", "ye_c",
                "pnu_ratio_c")


def _model_path(name):
    """'sn00000' -> data/sn00000 si no existe como ruta."""
    if os.path.exists(name):
        return name
    p = os.path.join(DATA, name)
    if os.path.exists(p):
        return p
    raise SystemExit(f"no encuentro el modelo inicial '{name}' (ni en {DATA})")


def _numerics(args):
    return dict(limiter=args.limiter, cfl=args.cfl, riemann=args.riemann, rk_order=args.rk,
                recon=args.recon, ppm_flatten=not args.no_flatten)


def build(args):
    """Construye la Simulation a partir de los argumentos de la linea de comandos."""
    if args.eos != "hybrid":
        return _build_table(args)
    eos = HybridEOS(K1_cgs=args.K1, gamma1=args.gamma1, gamma2=args.gamma2,
                    gamma_th=args.gamma_th, rho_nuc_cgs=args.rho_nuc, smooth=args.smooth)
    if args.model == "polytrope":
        K = units.K_from_cgs(args.K1, 4.0 / 3.0)
        rho_c = units.rho_from_cgs(args.rho_c)
        tov = solve_tov(K, 4.0 / 3.0, rho_c, dr=1e-2)
        print(f"Modelo inicial: politropo Gamma=4/3, M = {units.mass_to_msun(tov['M']):.4f} M_sun, "
              f"R = {tov['R']:.1f} km")
        grid = Grid.geometric(args.n, args.rmax_factor * tov["R"], args.dr0)
        rho_atm = args.atm * rho_c
        rho, _ = map_tov(grid, tov, rho_atm)
        ye = np.full(grid.n, 0.5)
        v = np.zeros(grid.n)
        outer, atm = "outflow", rho_atm
    else:
        mod = read_fortran_model(_model_path(args.model))
        grid = mod["grid"]
        rho, v, ye = mod["rho"], mod["v"], mod["ye"]
        outer, atm = "reflect", None
        print(f"Modelo inicial {args.model}: n={grid.n}, R={grid.rf[grid.i1]:.0f} km, "
              f"M={units.mass_to_msun(mod['m'][-1]):.4f} M_sun")
    # el colapso se induce reduciendo Gamma_1 con K fijo: eps = eps_cold(rho; Gamma_1)
    eps = eos.eps_cold(rho)
    return Simulation(grid, eos, rho, v, eps, ye, outer_bc=outer, rho_atm=atm,
                      atm_factor=100.0, **_numerics(args))


def _build_table(args):
    from .eos.table import TableEOS
    path = EOS_TABLES.get(args.eos.lower(), args.eos)
    if not os.path.exists(path):
        raise SystemExit(f"no encuentro la tabla {path}; descargala con "
                         f"python scripts/get_eos_table.py")
    eos = TableEOS(path)
    if args.model == "polytrope":
        raise SystemExit("con EOS tabulada usa un modelo snNNNNN (p. ej. --model sn00000)")
    mod = read_fortran_model(_model_path(args.model))
    grid = mod["grid"]
    T = read_rapid_temperature(_model_path(args.rapid), grid.n)
    eps, p, _ = eos.from_temperature(mod["rho"], T, mod["ye"])
    print(f"Modelo inicial {args.model} con {eos.name}: n={grid.n}, R={grid.rf[grid.i1]:.0f} km; "
          f"p_tabla/p_modelo en el centro = {p[0] / mod['p'][0]:.4f}")
    delep = (YeOfRho(entropy=not args.no_entropy, nu_pressure=args.nu_pressure)
             if args.yeofrho else None)
    return Simulation(grid, eos, mod["rho"], mod["v"], eps, mod["ye"], outer_bc="reflect",
                      deleptonization=delep, **_numerics(args))


def parser():
    ap = argparse.ArgumentParser(description="Colapso de nucleo estelar en RG (simetria esferica)")
    g = ap.add_argument_group("modelo y EOS")
    g.add_argument("--model", default="polytrope",
                   help="'polytrope' o un fichero snNNNNN (busca tambien en data/)")
    g.add_argument("--eos", default="hybrid",
                   help="'hybrid', 'ls180' o ruta a una tabla HDF5 de stellarcollapse.org")
    g.add_argument("--rapid", default="rapid.dat",
                   help="temperaturas iniciales para la EOS tabulada (busca tambien en data/)")
    g.add_argument("--n", type=int, default=400, help="celdas (solo modelo politropico)")
    g.add_argument("--dr0", type=float, default=0.3, help="dr central [km] (malla geometrica)")
    g.add_argument("--rmax_factor", type=float, default=1.2, help="radio de la malla / radio estelar")
    g.add_argument("--rho_c", type=float, default=1e10, help="densidad central inicial [g/cc]")
    g.add_argument("--atm", type=float, default=1e-10, help="densidad de la atmosfera / rho_c")
    h = ap.add_argument_group("EOS hibrida")
    h.add_argument("--K1", type=float, default=4.897e14, help="K de P = K rho^Gamma1 [cgs]")
    h.add_argument("--gamma1", type=float, default=1.31)
    h.add_argument("--gamma2", type=float, default=2.5)
    h.add_argument("--gamma_th", type=float, default=1.5)
    h.add_argument("--rho_nuc", type=float, default=2e14, help="[g/cc]")
    h.add_argument("--smooth", type=float, default=0.0,
                   help="anchura (en ln rho) de una transicion suave de Gamma; 0 = salto")
    d = ap.add_argument_group("desleptonizacion (EOS tabulada)")
    d.add_argument("--yeofrho", action="store_true",
                   help="Ye(rho) de Liebendoerfer (2005) hasta el rebote")
    d.add_argument("--nu_pressure", action="store_true",
                   help="presion de neutrinos atrapados (rho > 2e12 g/cc)")
    d.add_argument("--no_entropy", action="store_true",
                   help="desleptonizar a entropia constante (sin ds de los neutrinos que escapan)")
    n = ap.add_argument_group("metodo numerico")
    n.add_argument("--limiter", default="mc", choices=["minmod", "vanleer", "mc", "ppm", "none"])
    n.add_argument("--riemann", default="hllc", choices=["hlle", "hllc"])
    n.add_argument("--rk", type=int, default=2, choices=[1, 2, 3], help="orden del Runge-Kutta SSP")
    n.add_argument("--cfl", type=float, default=0.8)
    n.add_argument("--recon", default="eps", choices=["eps", "press"],
                   help="reconstruir eps, o p y obtener eps con la EOS (no recomendado con tablas)")
    n.add_argument("--no_flatten", action="store_true", help="PPM sin aplanamiento en choques")
    o = ap.add_argument_group("ejecucion y salida")
    o.add_argument("--tend_ms", type=float, default=400.0, help="tiempo maximo [ms]")
    o.add_argument("--post_bounce_ms", type=float, default=20.0,
                   help="parar este tiempo despues del rebote")
    o.add_argument("--snap_ms", type=float, default=1.0, help="intervalo entre instantaneas [ms]")
    o.add_argument("--out", default="collapse_out.npz")
    o.add_argument("--quiet", action="store_true")
    return ap


def run(sim, tend_ms=400.0, post_bounce_ms=20.0, snap_ms=1.0, rho_bounce_cgs=2e14, quiet=False):
    """Evoluciona sim hasta tend_ms o post_bounce_ms despues del rebote.

    Devuelve (hist, t_bounce, snaps). El rebote se detecta cuando rho_c, tras superar
    rho_bounce_cgs, cae un 10 % por debajo de su maximo; el t_bounce devuelto es el
    instante del maximo global de rho_c.
    """
    rho_b = units.rho_from_cgs(rho_bounce_cgs)
    t_end = tend_ms / units.MS_PER_KM
    hist, snaps = [], []
    next_snap = 0.0
    t_bounce = None
    rho_max = 0.0
    cpu0 = time.time()
    while sim.t < t_end:
        sim.step()
        d = sim.diagnostics()
        hist.append([d[k] for k in HIST_COLUMNS[:7]] + [sim.ye[sim.g.i0], sim.pnu_ratio_c])
        rc = sim.rho[sim.g.i0]
        if t_bounce is None and rc > rho_b:
            if rc > rho_max:
                rho_max = rc
            elif rc < 0.90 * rho_max:          # tras el rebote rho_c baja ~25 %
                t_bounce = hist[int(np.argmax(np.array(hist)[:, 1]))][0]
                if not quiet:
                    print(f"*** rebote en t ~ {t_bounce:.3f} ms", flush=True)
                t_end = min(t_end, (t_bounce + post_bounce_ms) / units.MS_PER_KM)
                if sim.deleptonization is not None:
                    sim.deleptonization.active = False      # Ye congelada tras el rebote
        if d["t_ms"] >= next_snap:
            snaps.append(sim.snapshot())
            next_snap = (np.floor(d["t_ms"] / snap_ms) + 1.0) * snap_ms
        if not quiet and sim.step_count % 2000 == 0:
            print(f"paso {sim.step_count:7d}  t={d['t_ms']:8.3f} ms  rho_c={d['rho_c']:.3e}  "
                  f"vmin={d['vmin']:+.3e}  vmax={d['vmax']:+.3e}  Mg={d['M_grav']:.4f}  "
                  f"alpha_c={d['alpha_c']:.3f}  c2p_fail={sim.c2p_failures}  "
                  f"cpu={time.time() - cpu0:.0f}s", flush=True)
    snaps.append(sim.snapshot())
    H = np.array(hist)
    if t_bounce is not None:
        t_bounce = H[int(np.argmax(H[:, 1])), 0]
    return H, t_bounce, snaps


def save(path, hist, t_bounce, snaps):
    keys = snaps[0].keys()
    np.savez(path, hist=hist, hist_columns=np.array(HIST_COLUMNS),
             t_bounce=t_bounce if t_bounce is not None else np.nan,
             **{f"snap_{k}": np.array([s[k] for s in snaps]) for k in keys})


def main(argv=None):
    args = parser().parse_args(argv)
    cpu0 = time.time()
    sim = build(args)
    hist, t_bounce, snaps = run(sim, args.tend_ms, args.post_bounce_ms, args.snap_ms,
                                args.rho_nuc, args.quiet)
    if t_bounce is not None:
        print(f"rebote: t_b = {t_bounce:.3f} ms, rho_c,max = {hist[:, 1].max():.3e} g/cc")
    else:
        print("sin rebote en el intervalo simulado")
    if args.recon == "press":
        print(f"reconstruccion en p: max |p(eps(p))/p - 1| = {sim.recon_err:.2e}, "
              f"interfaces con error > 1e-3: {sim.recon_bad} de {sim.recon_total}")
    save(args.out, hist, t_bounce, snaps)
    print(f"guardado {args.out}: {len(hist)} pasos, {len(snaps)} instantaneas, "
          f"cpu = {time.time() - cpu0:.1f} s")


if __name__ == "__main__":
    main()
