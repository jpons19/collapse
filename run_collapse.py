"""Colapso de nucleo con EOS hibrida (prueba 3) o desde un modelo snNNNNN del Fortran.

Ejemplos:
  # Politropo Gamma=4/3, rho_c=1e10 g/cc, colapso inducido con Gamma_1=1.31
  python run_collapse.py --model polytrope --gamma1 1.31 --tend_ms 200

  # Perfil del Fortran (sn00000), EOS hibrida con eps = eps_cold
  python run_collapse.py --model sn00000 --tend_ms 200

  # Perfil del Fortran con EOS tabulada (T inicial de rapid.dat, como INITEOS)
  python run_collapse.py --model sn00000 --eos eostables/LS180_234r_136t_50y_analmu_20091212_SVNr26.h5
"""
import argparse
import time

import numpy as np

from pycollapse import units
from pycollapse.eos import HybridEOS
from pycollapse.eos.table import TableEOS
from pycollapse.grid import Grid
from pycollapse.initial import solve_tov, map_tov, read_fortran_model
from pycollapse.solver import Simulation
from pycollapse.deleptonization import YeOfRho


def read_rapid_temperature(path, n):
    """Temperatura inicial [MeV] por celda: columna 5 de rapid.dat (ver eos.f/INITEOS)."""
    with open(path) as f:
        rows = [f.readline().replace("D", "E").split() for _ in range(n)]
    return np.array([float(r[4]) for r in rows])


def build(args):
    if args.eos != "hybrid":
        return build_table(args)
    eos = HybridEOS(K1_cgs=args.K1, gamma1=args.gamma1, gamma2=args.gamma2,
                    gamma_th=args.gamma_th, rho_nuc_cgs=args.rho_nuc,
                    smooth=args.smooth)
    if args.model == "polytrope":
        K = units.K_from_cgs(args.K1, 4.0 / 3.0)
        rho_c = units.rho_from_cgs(args.rho_c)
        tov = solve_tov(K, 4.0 / 3.0, rho_c, dr=1e-2)
        print(f"Modelo inicial: M = {units.mass_to_msun(tov['M']):.4f} M_sun, "
              f"R = {tov['R']:.1f} km")
        grid = Grid.geometric(args.n, args.rmax_factor * tov["R"], args.dr0)
        rho_atm = args.atm * rho_c
        rho, _ = map_tov(grid, tov, rho_atm)
        ye = np.full(grid.n, 0.5)
        v = np.zeros(grid.n)
        outer = "outflow"
    else:
        mod = read_fortran_model(args.model)
        grid = mod["grid"]
        rho, v, ye = mod["rho"], mod["v"], mod["ye"]
        rho_atm = None
        outer = "reflect"
        print(f"Modelo {args.model}: n={grid.n}, R={grid.rf[grid.i1]:.0f} km, "
              f"M={units.mass_to_msun(mod['m'][-1]):.4f} M_sun")
    # el colapso se induce reduciendo Gamma_1 con K fijo: eps = eps_cold(rho; Gamma_1)
    eps = eos.eps_cold(rho)
    sim = Simulation(grid, eos, rho, v, eps, ye, limiter=args.limiter, cfl=args.cfl,
                     riemann=args.riemann, rk_order=args.rk, recon=args.recon, ppm_flatten=not args.no_flatten, geom=args.geom, r_central=args.r_central, outer_bc=outer, rho_atm=rho_atm, atm_factor=100.0)
    return sim


def build_table(args):
    eos = TableEOS(args.eos)
    if args.model == "polytrope":
        raise SystemExit("con EOS tabulada usa un modelo snNNNNN")
    mod = read_fortran_model(args.model)
    grid = mod["grid"]
    T = read_rapid_temperature(args.rapid, grid.n)
    eps, p, _ = eos.from_temperature(mod["rho"], T, mod["ye"])
    print(f"Modelo {args.model} con {eos.name}: n={grid.n}, R={grid.rf[grid.i1]:.0f} km; "
          f"p_tabla/p_Fortran en el centro = {p[0] / mod['p'][0]:.4f}")
    return Simulation(grid, eos, mod["rho"], mod["v"], eps, mod["ye"], limiter=args.limiter,
                      cfl=args.cfl, riemann=args.riemann, rk_order=args.rk,
                      recon=args.recon, ppm_flatten=not args.no_flatten,
                      geom=args.geom, r_central=args.r_central, outer_bc="reflect",
                      deleptonization=YeOfRho(entropy=not args.no_entropy, nu_pressure=args.nu_pressure)
                      if args.yeofrho else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="polytrope", help="'polytrope' o ruta a un fichero snNNNNN")
    ap.add_argument("--eos", default="hybrid", help="'hybrid' o ruta a una tabla HDF5")
    ap.add_argument("--rapid", default="rapid.dat", help="temperaturas iniciales (EOS tabulada)")
    ap.add_argument("--n", type=int, default=400)
    ap.add_argument("--dr0", type=float, default=0.3, help="dr central [km] (malla geometrica)")
    ap.add_argument("--rmax_factor", type=float, default=1.2)
    ap.add_argument("--rho_c", type=float, default=1e10, help="g/cc")
    ap.add_argument("--K1", type=float, default=4.897e14, help="cgs")
    ap.add_argument("--gamma1", type=float, default=1.31)
    ap.add_argument("--gamma2", type=float, default=2.5)
    ap.add_argument("--gamma_th", type=float, default=1.5)
    ap.add_argument("--rho_nuc", type=float, default=2e14)
    ap.add_argument("--smooth", type=float, default=0.0,
                    help="anchura (en ln rho) de la transicion suave de Gamma; 0 = salto")
    ap.add_argument("--atm", type=float, default=1e-10)
    ap.add_argument("--limiter", default="mc", help="minmod, vanleer, mc o ppm")
    ap.add_argument("--cfl", type=float, default=0.8)
    ap.add_argument("--riemann", default="hllc", choices=["hlle", "hllc"])
    ap.add_argument("--rk", type=int, default=2, choices=[1, 2, 3])
    ap.add_argument("--yeofrho", action="store_true",
                    help="desleptonizacion Ye(rho) de Liebendoerfer (2005) hasta el rebote (EOS tabulada)")
    ap.add_argument("--nu_pressure", action="store_true",
                    help="con --yeofrho, incluir la presion de neutrinos atrapados (rho > 2e12)")
    ap.add_argument("--no_entropy", action="store_true",
                    help="con --yeofrho, desleptonizar a entropia constante (sin ds de neutrinos)")
    ap.add_argument("--r_central", type=float, default=0.0,
                    help="km: usar minmod en las celdas con r < r_central")
    ap.add_argument("--geom", default="center", choices=["center", "recon"],
                    help="termino geometrico con p del centro o con el perfil reconstruido")
    ap.add_argument("--no_flatten", action="store_true", help="PPM sin aplanamiento en choques")
    ap.add_argument("--recon", default="eps", choices=["eps", "press"],
                    help="reconstruir eps o la presion (eps se obtiene de la EOS)")
    ap.add_argument("--tend_ms", type=float, default=200.0)
    ap.add_argument("--post_bounce_ms", type=float, default=20.0,
                    help="parar este tiempo despues del rebote")
    ap.add_argument("--snap_ms", type=float, default=1.0)
    ap.add_argument("--out", default="collapse_out.npz")
    args = ap.parse_args()

    sim = build(args)
    rho_nuc = units.rho_from_cgs(args.rho_nuc)   # umbral para detectar el rebote
    t_end = args.tend_ms / units.MS_PER_KM
    hist, snaps = [], []
    next_snap = 0.0
    t_bounce = None
    rho_max = 0.0
    cpu0 = time.time()
    while sim.t < t_end:
        sim.step()
        d = sim.diagnostics()
        hist.append([d[k] for k in ("t_ms", "rho_c", "vmin", "vmax", "M_grav", "M_bar", "alpha_c")]
                    + [sim.ye[sim.g.i0], sim.pnu_ratio_c])
        rc = sim.rho[sim.g.i0]
        # rebote: maximo de rho_c por encima de densidad nuclear
        if t_bounce is None and rc > rho_nuc:
            if rc > rho_max:
                rho_max = rc
            elif rc < 0.90 * rho_max:      # tras el rebote rho_c baja ~25%; 2% era sensible al ruido
                t_bounce = hist[np.argmax(np.array(hist)[:, 1])][0]
                print(f"*** rebote en t = {t_bounce:.3f} ms, "
                      f"rho_c,max = {units.rho_to_cgs(rho_max):.3e} g/cc")
                t_end = min(t_end, (t_bounce + args.post_bounce_ms) / units.MS_PER_KM)
                if sim.deleptonization is not None:
                    sim.deleptonization.active = False      # Ye congelada tras el rebote
        if d["t_ms"] >= next_snap:
            snaps.append(sim.snapshot())
            next_snap = (np.floor(d["t_ms"] / args.snap_ms) + 1.0) * args.snap_ms   # sin acumular retraso
        if sim.step_count % 2000 == 0:
            print(f"paso {sim.step_count:7d}  t={d['t_ms']:8.3f} ms  rho_c={d['rho_c']:.3e}  "
                  f"vmin={d['vmin']:+.3e}  vmax={d['vmax']:+.3e}  Mg={d['M_grav']:.4f}  "
                  f"alpha_c={d['alpha_c']:.3f}  c2p_fail={sim.c2p_failures}  "
                  f"recon_err={sim.recon_err:.1e} bad={sim.recon_bad}  "
                  f"cpu={time.time() - cpu0:.0f}s", flush=True)
    snaps.append(sim.snapshot())
    if args.recon == "press":
        print(f"reconstruccion en p: max |p(eps(p))/p - 1| = {sim.recon_err:.2e}, "
              f"interfaces con error > 1e-3: {sim.recon_bad} "
              f"(de {sim.recon_total} evaluadas)")
    keys = snaps[0].keys()
    H = np.array(hist)
    if t_bounce is not None:
        # el aviso durante la ejecucion solo sirve para fijar t_end; el rebote que se guarda
        # es el maximo global de rho_c (el ruido de MC/PPM puede disparar el aviso antes)
        ib = np.argmax(H[:, 1])
        t_bounce = H[ib, 0]
        print(f"rebote (maximo global de rho_c): t = {t_bounce:.3f} ms, "
              f"rho_c,max = {H[ib, 1]:.3e} g/cc")
    np.savez(args.out, hist=H, t_bounce=t_bounce if t_bounce else np.nan,
             **{f"snap_{k}": np.array([s[k] for s in snaps]) for k in keys})
    print(f"guardado {args.out}: {len(hist)} pasos, {len(snaps)} instantaneas, "
          f"cpu={time.time() - cpu0:.0f}s")


if __name__ == "__main__":
    main()
