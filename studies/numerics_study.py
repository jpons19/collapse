"""Estudio de opciones numericas: limitador, resolvedor de Riemann, integrador y CFL.

    python -m studies.numerics_study [--jobs 4] [--skip-ref]

Problemas:
  * colapso con EOS hibrida (politropo Gamma=4/3, rho_c=1e10), n=400, comparado
    con una referencia de alta resolucion (n=1600, minmod + HLLC + RK3, CFL 0.4;
    MC genera oscilaciones centrales espurias en el rebote a alta resolucion);
  * estrella TOV Gamma=2, n=200, 5 ms.
Se varia un factor cada vez respecto a la base (MC + HLLE + RK3 + CFL 0.5).
Resultados en studies/results/ (tablas .md y figuras).
"""
import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "results")
RUNS = os.path.join(OUT, "runs")

BASE = dict(limiter="mc", riemann="hlle", rk=3, cfl=0.5, n=400)
VARIANTS = {
    "base (MC, HLLE, RK3, CFL 0.5)": {},
    "minmod": dict(limiter="minmod"),
    "van Leer": dict(limiter="vanleer"),
    "HLLC": dict(riemann="hllc"),
    "MC + HLLC + CFL 0.8": dict(riemann="hllc", cfl=0.8),
    "RK2": dict(rk=2),
    "RK2, CFL 0.8": dict(rk=2, cfl=0.8),
    "CFL 0.3": dict(cfl=0.3),
    "CFL 0.8": dict(cfl=0.8),
    "CFL 1.0": dict(cfl=1.0),
    "n=200": dict(n=200),
    "n=800": dict(n=800),
    "minmod, n=800": dict(limiter="minmod", n=800),
    "MC + HLLC, n=1600": dict(riemann="hllc", cfl=0.4, n=1600),
}
REF = dict(limiter="minmod", riemann="hllc", rk=3, cfl=0.4, n=1600)
DR0_400 = 0.3            # dr central a n=400; se escala con 400/n


def tag(cfg):
    return f"{cfg['limiter']}_{cfg['riemann']}_rk{cfg['rk']}_cfl{cfg['cfl']}_n{cfg['n']}"


def run_collapse(cfg):
    out = os.path.join(RUNS, f"col_{tag(cfg)}.npz")
    if os.path.exists(out):
        return out, np.nan
    cmd = [sys.executable, os.path.join(ROOT, "run_collapse.py"), "--model", "polytrope",
           "--n", str(cfg["n"]), "--dr0", str(DR0_400 * 400 / cfg["n"]),
           "--limiter", cfg["limiter"], "--riemann", cfg["riemann"], "--rk", str(cfg["rk"]),
           "--cfl", str(cfg["cfl"]), "--post_bounce_ms", "12", "--snap_ms", "0.25", "--out", out]
    t0 = time.time()
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:])
        return None, np.nan
    cpu = time.time() - t0
    with open(out + ".cpu", "w") as f:
        f.write(str(cpu))
    return out, cpu


def run_tov(cfg):
    from tests.test_tov import run
    t0 = time.time()
    h, sim, _ = run(n=200, tend_ms=5.0, limiter=cfg["limiter"], quiet=True,
                    riemann=cfg["riemann"], rk_order=cfg["rk"], cfl=cfg["cfl"])
    cpu = time.time() - t0
    rc = h[:, 1]
    return dict(amp=rc.max() - rc.min(), mean=rc.mean() - 1.0,
                dmb=abs(h[-1, 2] / h[0, 2] - 1.0), cpu=cpu)


def shock_radius(r, v):
    dv = np.diff(v)
    i = np.argmin(dv)                      # mayor caida de v hacia fuera
    return 0.5 * (r[i] + r[i + 1])


def collapse_metrics(path, ref=None):
    from pycollapse import units
    f = np.load(path)
    h = f["hist"]
    tb = float(f["t_bounce"])
    t = f["snap_t"] * units.MS_PER_KM
    i = np.argmin(np.abs(t - (tb + 10.0)))
    r, rho, v = f["snap_r"][i], f["snap_rho"][i], f["snap_v"][i]
    post = h[:, 0] > tb + 8.0
    w = (h[:, 0] > tb - 0.05) & (h[:, 0] < tb + 0.6)
    # rugosidad: |segunda diferencia| media de rho_c en el rebote, normalizada al paso
    # (mide oscilaciones de alta frecuencia; ~0 para una curva suave)
    rough = np.mean(np.abs(np.diff(h[w, 1] / 1e14, 2)))
    m = dict(tb=tb, rhomax=h[:, 1].max(), rhoc10=h[post, 1].mean(), rsh=shock_radius(r, v),
             nsteps=len(h), rough=rough)
    if ref is not None:
        rr, rrho = ref["r"], ref["rho"]
        lr = np.log10(np.interp(np.log(rr), np.log(r), rho))
        m["l1"] = np.mean(np.abs(lr - np.log10(rrho)))
    return m, dict(r=r, rho=rho, v=v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(RUNS, exist_ok=True)
    cfgs = {k: {**BASE, **v} for k, v in VARIANTS.items()}

    # --- colapso ---
    todo = [REF] + list(cfgs.values())
    with ProcessPoolExecutor(a.jobs) as ex:
        res = dict(zip([tag(c) for c in todo], ex.map(run_collapse, todo)))
    refpath = res[tag(REF)][0]
    mref, pref = collapse_metrics(refpath)

    def cpu_of(path):
        try:
            return float(open(path + ".cpu").read())
        except OSError:
            return np.nan

    lines = ["| variante | t_b [ms] | ρc,max [10¹⁴ g/cc] | ρc(+8–12 ms) [10¹⁴] | R_choque(+10 ms) [km] "
             "| L1(log ρ) vs ref | rugosidad ρc | pasos | CPU [s] |", "|---|---|---|---|---|---|---|---|---|"]
    fmt = lambda name, m, cpu: (f"| {name} | {m['tb']:.3f} | {m['rhomax'] / 1e14:.3f} | "
                                f"{m['rhoc10'] / 1e14:.3f} | {m['rsh']:.1f} | "
                                f"{m.get('l1', 0):.2e} | {m['rough']:.1e} | {m['nsteps']} | {cpu:.0f} |")
    lines.append(fmt(f"**referencia** ({tag(REF)})", mref, cpu_of(refpath)))
    profiles = {}
    for name, cfg in cfgs.items():
        path = res[tag(cfg)][0]
        m, prof = collapse_metrics(path, pref)
        profiles[name] = prof
        lines.append(fmt(name, m, cpu_of(path)))
    col_table = "\n".join(lines)
    print(col_table)

    # --- TOV ---
    with ProcessPoolExecutor(a.jobs) as ex:
        tov = dict(zip(cfgs, ex.map(run_tov, cfgs.values())))
    tl = ["| variante | amplitud ρc (máx−mín) | ⟨ρc⟩/ρc0 − 1 | ΔM_b/M_b | CPU [s] |",
          "|---|---|---|---|---|"]
    for name, m in tov.items():
        if "n=" in name:          # la prueba TOV usa siempre n=200
            continue
        tl.append(f"| {name} | {m['amp']:.2e} | {m['mean']:+.1e} | {m['dmb']:.0e} | {m['cpu']:.0f} |")
    tov_table = "\n".join(tl)
    print(tov_table)

    with open(os.path.join(OUT, "numerics_study.md"), "w") as f:
        f.write("## Colapso, EOS híbrida (n=400 salvo indicación)\n\n" + col_table +
                "\n\n## TOV Γ=2, n=200, 5 ms\n\n" + tov_table + "\n")

    # --- figura de perfiles ---
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].loglog(pref["r"], pref["rho"] * 1.3466e18, "k-", lw=2.5, alpha=0.4, label="referencia n=1600")
    ax[1].semilogx(pref["r"], pref["v"], "k-", lw=2.5, alpha=0.4)
    for name in ["base (MC, HLLE, RK3, CFL 0.5)", "minmod", "HLLC", "RK2, CFL 0.8", "n=200"]:
        p = profiles[name]
        ax[0].loglog(p["r"], p["rho"] * 1.3466e18, lw=1, label=name)
        ax[1].semilogx(p["r"], p["v"], lw=1)
    ax[0].set(xlim=(1, 1e3), ylim=(1e8, 1e15), xlabel="r [km]", ylabel="ρ [g/cc]",
              title="t_b + 10 ms")
    ax[1].set(xlim=(1, 1e3), xlabel="r [km]", ylabel="v/c")
    ax[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "profiles_tb+10ms.png"), dpi=130)


if __name__ == "__main__":
    main()
