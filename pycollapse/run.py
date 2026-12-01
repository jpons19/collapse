"""Programa principal: colapso de nucleo y rebote.

Ejemplos (desde la raiz del repositorio):

  # Referencia basica: politropo Gamma=4/3 (rho_c = 1e10 g/cc) con EOS hibrida
  python run_collapse.py

  # Perfil inicial data/sn00000 con EOS hibrida (eps = eps_cold)
  python run_collapse.py --model sn00000

  # Perfil inicial data/sn00000 con LS180 tabulada, desleptonizacion Ye(rho) y
  # presion de neutrinos atrapados
  python run_collapse.py --model sn00000 --eos ls180 --yeofrho --nu_pressure

  # Lo mismo con el condensado axionico (Klein-Gordon no lineal, nu_a = 6 kHz) y una
  # semilla aleatoria |theta| <= 1e-3
  python run_collapse.py --model sn00000 --eos ls180 --yeofrho --nu_pressure --axion 6

La salida es un .npz con:
  hist      : una fila por paso, columnas HIST_COLUMNS
  t_bounce  : instante del rebote [ms] (maximo global de rho_c), NaN si no hubo rebote
  snap_*    : instantaneas (t, r, rf, rho, v, eps, ye, p, m, alpha, X, T) en unidades
              geometricas (km), una fila por instantanea
"""
import argparse
import json
import os
import time

import numpy as np

from . import units
from .deleptonization import YeOfRho
from .eos import HybridEOS
from .grid import Grid
from .axion import AxionField, AxionModel, random_seed
from .initial import map_tov, read_fortran_model, read_rapid_temperature, remap_model, solve_tov
from .solver import Simulation

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
EOS_TABLES = {"ls180": os.path.join(ROOT, "eostables",
                                    "LS180_234r_136t_50y_analmu_20091212_SVNr26.h5")}
HIST_COLUMNS = ("t_ms", "rho_c", "vmin", "vmax", "M_grav", "M_bar", "alpha_c", "ye_c",
                "pnu_ratio_c", "theta_c", "E_axion")


def _model_path(name):
    """'sn00000' -> data/sn00000 si no existe como ruta."""
    if os.path.exists(name):
        return name
    p = os.path.join(DATA, name)
    if os.path.exists(p):
        return p
    raise SystemExit(f"no encuentro el modelo inicial '{name}' (ni en {DATA})")


def _model_grid(args, mod, T=None):
    """Malla para un modelo snNNNNN: la suya, o (con --r_uniform) uniforme de paso --dr0
    hasta --r_uniform y --n celdas geometricas hasta el mismo radio exterior."""
    if not args.r_uniform:
        rm = dict(rho=mod["rho"], v=mod["v"], ye=mod["ye"], eps=mod["eps"], p=mod["p"])
        if T is not None:
            rm["T"] = T
        return mod["grid"], rm
    g0 = mod["grid"]
    R = g0.rf[g0.i1]
    grid = Grid.uniform_geometric(args.r_uniform, args.dr0, R, args.n)
    rm = remap_model(mod, grid, T)
    mb0 = np.sum(mod["rho"] * g0.vol[g0.phys])
    mb1 = np.sum(rm["rho"] * grid.vol[grid.phys])
    dr = np.diff(grid.rf[grid.i0:grid.i1 + 1])
    print(f"Malla remapeada: {grid.n} celdas (dr = {args.dr0:g} km hasta {args.r_uniform:g} km, "
          f"{args.n} geometricas hasta {R:.0f} km, dr exterior {dr[-1]:.1f} km); "
          f"cambio de la masa en reposo {mb1 / mb0 - 1:+.1e}")
    return grid, rm


def _numerics(args):
    ax = args.axion is not None
    rk = args.rk if args.rk is not None else (3 if ax else 2)     # RK2 es inestable para KG
    cfl = args.cfl if args.cfl is not None else (0.6 if ax else 0.8)
    return dict(limiter=args.limiter, cfl=cfl, riemann=args.riemann, rk_order=rk,
                recon=args.recon, ppm_flatten=not args.no_flatten)


def _axion_field(args, grid, quiet=False):
    """Campo axionico con semilla aleatoria localizada (o None si no se pide --axion)."""
    if args.axion is None:
        return None
    model = AxionModel(args.axion, eps=args.axion_eps)
    theta = random_seed(grid, args.theta_seed, args.seed_radius, np.random.default_rng(args.seed))
    R = grid.rf[grid.i1]
    sponge = (args.sponge_start * R, R, args.sponge_sigma)
    if not quiet:
        print(f"Axion: nu_a = {args.axion} kHz, eps = {args.axion_eps:g}, 1/m_a = {1 / model.m_a:.2f} km, "
              f"n_c = {model.n_c:.4f} fm^-3 (rho_c = {model.rho_c * units.RHO_UNIT:.3e} g/cc), "
              f"semilla |theta| <= {args.theta_seed:g} en r < {args.seed_radius:g} km "
              f"({args.seed_at}), esponja desde {sponge[0]:.0f} km", flush=True)
    return AxionField(model, grid, theta, sponge=sponge)


def _maybe_axion(args, grid):
    """Campo para la construccion inicial: solo con --seed_at start."""
    return _axion_field(args, grid) if args.seed_at == "start" else None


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
        if args.r_uniform:
            # uniforme (dr0) hasta r_uniform y geometrica fuera con n celdas mas
            grid = Grid.uniform_geometric(args.r_uniform, args.dr0, args.rmax_factor * tov["R"], args.n)
        else:
            grid = Grid.geometric(args.n, args.rmax_factor * tov["R"], args.dr0)
        rho_atm = args.atm * rho_c
        rho, _ = map_tov(grid, tov, rho_atm)
        ye = np.full(grid.n, 0.5)
        v = np.zeros(grid.n)
        outer, atm = "outflow", rho_atm
    else:
        mod = read_fortran_model(_model_path(args.model))
        grid, rm = _model_grid(args, mod)
        rho, v, ye = rm["rho"], rm["v"], rm["ye"]
        outer, atm = "reflect", None
        print(f"Modelo inicial {args.model}: n={grid.n}, R={grid.rf[grid.i1]:.0f} km, "
              f"M={units.mass_to_msun(mod['m'][-1]):.4f} M_sun")
    # el colapso se induce reduciendo Gamma_1 con K fijo: eps = eps_cold(rho; Gamma_1)
    eps = eos.eps_cold(rho)
    ax = _maybe_axion(args, grid)
    if ax is not None:
        eps = eps + ax.model.eps_shift(ax.theta[grid.phys])
    return Simulation(grid, eos, rho, v, eps, ye, outer_bc=outer, rho_atm=atm,
                      atm_factor=100.0, axion=ax, **_numerics(args))


def _build_table(args):
    try:
        import h5py  # noqa: F401
    except ImportError:
        raise SystemExit("la EOS tabulada necesita h5py: python -m pip install h5py")
    from .eos.table import TableEOS
    path = EOS_TABLES.get(args.eos.lower(), args.eos)
    if not os.path.exists(path):
        raise SystemExit(f"no encuentro la tabla {path}; descargala con "
                         f"python scripts/get_eos_table.py")
    eos = TableEOS(path)
    if args.model == "polytrope":
        raise SystemExit("con EOS tabulada usa un modelo snNNNNN (p. ej. --model sn00000)")
    mod = read_fortran_model(_model_path(args.model))
    T = read_rapid_temperature(_model_path(args.rapid), mod["n"])
    grid, rm = _model_grid(args, mod, T)
    eps, p, _ = eos.from_temperature(rm["rho"], rm["T"], rm["ye"])
    print(f"Modelo inicial {args.model} con {eos.name}: n={grid.n}, R={grid.rf[grid.i1]:.0f} km; "
          f"p_tabla/p_modelo en el centro = {p[0] / rm['p'][0]:.4f}")
    delep = (YeOfRho(entropy=not args.no_entropy, nu_pressure=args.nu_pressure)
             if args.yeofrho else None)
    ax = _maybe_axion(args, grid)
    if ax is not None:
        eps = eps + ax.model.eps_shift(ax.theta[grid.phys])
    return Simulation(grid, eos, rm["rho"], rm["v"], eps, rm["ye"], outer_bc="reflect",
                      deleptonization=delep, axion=ax, **_numerics(args))


def parser():
    ap = argparse.ArgumentParser(description="Colapso de nucleo estelar en RG (simetria esferica)")
    g = ap.add_argument_group("modelo y EOS")
    g.add_argument("--model", default="polytrope",
                   help="'polytrope' o un fichero snNNNNN (busca tambien en data/)")
    g.add_argument("--eos", default="hybrid",
                   help="'hybrid', 'ls180' o ruta a una tabla HDF5 de stellarcollapse.org")
    g.add_argument("--rapid", default="rapid.dat",
                   help="temperaturas iniciales para la EOS tabulada (busca tambien en data/)")
    g.add_argument("--n", type=int, default=400,
                   help="celdas del politropo; con --r_uniform, celdas geometricas exteriores")
    g.add_argument("--dr0", type=float, default=0.3, help="dr central [km] (malla geometrica)")
    g.add_argument("--r_uniform", type=float, default=None,
                   help="malla uniforme de paso dr0 hasta este radio [km] y geometrica fuera "
                        "(con --n celdas exteriores); tambien remapea los modelos snNNNNN")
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
    x = ap.add_argument_group("axion (Klein-Gordon no lineal)")
    x.add_argument("--axion", type=float, default=None, metavar="NU_A",
                   help="activar el campo axionico con masa nu_a [kHz]")
    x.add_argument("--axion_eps", type=float, default=0.1,
                   help="epsilon del potencial: E0 = eps m_pi^2 f_pi^2 (fija n_c = E0 / sigma_N)")
    x.add_argument("--theta_seed", type=float, default=1e-3,
                   help="amplitud de la semilla aleatoria de theta (uniforme en [-A, A])")
    x.add_argument("--seed", type=int, default=1, help="semilla del generador aleatorio")
    x.add_argument("--seed_radius", type=float, default=30.0,
                   help="radio [km] de la semilla: factor exp(-(r/R_s)^4)")
    x.add_argument("--seed_at", default="critical", choices=["start", "critical"],
                   help="activar el campo (con su semilla) al principio, o cuando el centro "
                        "supera n_c por primera vez (por defecto: antes theta = 0 no evoluciona)")
    x.add_argument("--sponge_start", type=float, default=0.6,
                   help="inicio de la esponja del campo, en fraccion del radio de la malla")
    x.add_argument("--sponge_sigma", type=float, default=0.05,
                   help="amortiguamiento maximo de la esponja [1/km]")
    n = ap.add_argument_group("metodo numerico")
    n.add_argument("--limiter", default="mc", choices=["minmod", "vanleer", "mc", "ppm", "none"])
    n.add_argument("--riemann", default="hllc", choices=["hlle", "hllc"])
    n.add_argument("--rk", type=int, default=None, choices=[1, 2, 3],
                   help="orden del Runge-Kutta SSP (2 por defecto; 3 con --axion)")
    n.add_argument("--cfl", type=float, default=None, help="0.8 por defecto; 0.6 con --axion")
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


def run(sim, tend_ms=400.0, post_bounce_ms=20.0, snap_ms=1.0, rho_bounce_cgs=2e14, quiet=False,
        attach=None):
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
        if attach is not None:
            field = attach(sim)
            if field is not None:
                sim.attach_axion(field)
                attach = None
                d = sim.diagnostics()
                if not quiet:
                    print(f"*** campo axionico activado en t = {d['t_ms']:.3f} ms "
                          f"(rho_c = {d['rho_c']:.3e} g/cc > n_c)", flush=True)
        hist.append([d[k] for k in HIST_COLUMNS[:7]] + [sim.ye[sim.g.i0], sim.pnu_ratio_c,
                                                        d.get("theta_c", 0.0), d.get("E_axion", 0.0)])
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
                  + (f"theta_c={d['theta_c']:+.3e}  E_ax={d['E_axion']:.2e}  " if sim.axion else "")
                  + f"cpu={time.time() - cpu0:.0f}s", flush=True)
    snaps.append(sim.snapshot())
    H = np.array(hist)
    if t_bounce is not None:
        t_bounce = H[int(np.argmax(H[:, 1])), 0]
    return H, t_bounce, snaps


def save(path, hist, t_bounce, snaps, args=None):
    keys = snaps[0].keys()
    extra = {"args": json.dumps(vars(args))} if args is not None else {}
    np.savez(path, hist=hist, hist_columns=np.array(HIST_COLUMNS), **extra,
             t_bounce=t_bounce if t_bounce is not None else np.nan,
             **{f"snap_{k}": np.array([s[k] for s in snaps]) for k in keys})


def main(argv=None):
    args = parser().parse_args(argv)
    cpu0 = time.time()
    sim = build(args)
    attach = None
    if args.axion is not None and args.seed_at == "critical":
        rho_crit = AxionModel(args.axion, eps=args.axion_eps).rho_c

        def attach(s):
            return _axion_field(args, s.g, args.quiet) if s.rho[s.g.i0] > rho_crit else None
    hist, t_bounce, snaps = run(sim, args.tend_ms, args.post_bounce_ms, args.snap_ms,
                                args.rho_nuc, args.quiet, attach)
    if t_bounce is not None:
        print(f"rebote: t_b = {t_bounce:.3f} ms, rho_c,max = {hist[:, 1].max():.3e} g/cc")
    else:
        print("sin rebote en el intervalo simulado")
    if args.recon == "press":
        print(f"reconstruccion en p: max |p(eps(p))/p - 1| = {sim.recon_err:.2e}, "
              f"interfaces con error > 1e-3: {sim.recon_bad} de {sim.recon_total}")
    save(args.out, hist, t_bounce, snaps, args)
    print(f"guardado {args.out}: {len(hist)} pasos, {len(snaps)} instantaneas, "
          f"cpu = {time.time() - cpu0:.1f} s")


if __name__ == "__main__":
    main()
