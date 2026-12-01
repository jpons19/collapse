"""Comparacion de colapsos con axion (salidas de run_collapse.py --axion ...).

    python -m studies.axion_compare FIG.png a.npz:"etiqueta A" b.npz:"etiqueta B" ...

Figura (2x3): rho_c(t), |theta_c|(t), energia del campo, variacion de M_grav, y perfiles
finales de theta(r) y rho(r) (con la densidad critica de cada ejecucion). Imprime una tabla en
markdown con los numeros principales. Tiempos medidos desde el rebote de cada ejecucion.
"""
import json
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pycollapse import units
from pycollapse.axion import AxionModel


def load(path):
    f = np.load(path)
    h = f["hist"]
    a = json.loads(str(f["args"])) if "args" in f.files else {}
    nu = a.get("axion") or 12.0
    eps = a.get("axion_eps", 0.1)
    tb = h[np.argmax(h[:, 1]), 0]
    on = np.nonzero(h[:, 9])[0]
    th = f["snap_theta"][-1]
    r = f["snap_r"][-1]
    rho = units.rho_to_cgs(f["snap_rho"][-1])
    rc = AxionModel(nu, eps=eps).rho_c * units.RHO_UNIT
    post = (h[:, 0] > tb + 10) & (h[:, 0] < tb + 15)
    cond = np.abs(th) > np.pi / 2
    return dict(h=h, tb=tb, nu=nu, eps=eps, rho_crit=rc, r=r, theta=th, rho=rho,
                t_on=h[on[0], 0] - tb if on.size else np.nan,
                rho_post=h[post, 1].mean(), R_cond=r[cond].max() if cond.any() else 0.0,
                R_sup=r[rho > rc].max() if (rho > rc).any() else 0.0)


def main():
    out = sys.argv[1]
    items = [a.split(":", 1) for a in sys.argv[2:]]
    runs = [(load(p), lab) for p, lab in items]
    print("| caso | activacion (t-t_b) | t_b [ms] | rho_c,max | rho_c (t_b+10-15) | theta_c final | "
          "R(x>1) | R(|theta|>pi/2) | E_axion final | Delta M_grav |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for R, lab in runs:
        h = R["h"]
        print(f"| {lab} | {R['t_on']:+.3f} ms | {R['tb']:.3f} | {h[:, 1].max():.2e} | {R['rho_post']:.3e} | "
              f"{h[-1, 9]:+.3f} | {R['R_sup']:.1f} km | {R['R_cond']:.1f} km | {h[-1, 10]:.2e} M☉ | "
              f"{h[-1, 4] - h[0, 4]:+.2e} M☉ |")
    fig, ax = plt.subplots(2, 3, figsize=(14, 8))
    for k, (R, lab) in enumerate(runs):
        c = f"C{k}"
        h, tb = R["h"], R["tb"]
        t = h[:, 0] - tb
        ax[0, 0].plot(t, h[:, 1] / 1e14, color=c, lw=1, label=lab)
        ax[0, 1].semilogy(t, np.maximum(np.abs(h[:, 9]), 1e-6), color=c, lw=0.9)
        ax[0, 2].semilogy(t, np.maximum(h[:, 10], 1e-9), color=c, lw=1)
        ax[1, 0].plot(t, h[:, 4] - h[0, 4], color=c, lw=1)
        ax[1, 1].semilogx(R["r"], R["theta"], color=c, lw=1.4)
        ax[1, 2].loglog(R["r"], R["rho"], color=c, lw=1.4)
        ax[1, 2].axhline(R["rho_crit"], color=c, ls="--", lw=0.8)
    ax[0, 0].set(xlim=(-2, 15), ylim=(0, 12), xlabel="t − t_b [ms]", ylabel="ρ_c [10¹⁴ g/cm³]")
    ax[0, 0].legend(fontsize=8)
    ax[0, 1].axhline(np.pi, color="0.5", ls=":", lw=0.8)
    ax[0, 1].set(xlim=(-3, 15), ylim=(1e-5, 6), xlabel="t − t_b [ms]", ylabel="|θ_c|")
    ax[0, 2].set(xlim=(-3, 15), ylim=(1e-8, 0.3), xlabel="t − t_b [ms]", ylabel="E_axión [M☉]")
    ax[1, 0].set(xlim=(-3, 15), xlabel="t − t_b [ms]", ylabel="M_grav − M_grav(0) [M☉]")
    ax[1, 1].set(xlim=(0.3, 200), ylim=(-3.6, 3.6), xlabel="r [km]", ylabel="θ final")
    ax[1, 1].set_yticks([-np.pi, 0, np.pi])
    ax[1, 1].set_yticklabels(["−π", "0", "π"])
    ax[1, 2].set(xlim=(0.3, 300), ylim=(1e9, 3e15), xlabel="r [km]",
                 ylabel="ρ final [g/cm³] (--: densidad crítica)")
    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.suptitle("Colapso con axión dinámico (EOS híbrida): comparación")
    fig.tight_layout()
    fig.savefig(out, dpi=115)


if __name__ == "__main__":
    main()
