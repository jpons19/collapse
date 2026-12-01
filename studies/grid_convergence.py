"""Convergencia en malla de un colapso (run_collapse.py), comparando varias ejecuciones.

    python -m studies.grid_convergence FIG.png a.npz:"etiqueta" b.npz:"etiqueta" ...

Tabla (markdown) con: rebote, rho_c,max, rho_c media en t_b+10..15 ms, radio del choque a
t_b + 5, 10 y 15 ms, masa de la protoestrella (rho > 1e11 g/cc) al final, activacion del
campo axionico, radio del condensado (|theta| > pi/2), energia del campo y theta_c final, y el
numero de celdas y de pasos. Figura: rho_c(t), radio del choque(t), |theta_c|(t) y perfiles
finales de rho(r), theta(r) e Ye(m).
"""
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pycollapse import units


def shock_track(f, tb):
    t = f["snap_t"] * units.MS_PER_KM
    out_t, out_r = [], []
    for k in np.where(t > tb + 0.3)[0]:
        r, v = f["snap_r"][k], f["snap_v"][k]
        dv = np.diff(v)
        j = np.argmin(dv)
        if dv[j] < -0.01:
            out_t.append(t[k] - tb)
            out_r.append(0.5 * (r[j] + r[j + 1]))
    return np.array(out_t), np.array(out_r)


def metrics(path):
    f = np.load(path)
    h = f["hist"]
    tb = h[np.argmax(h[:, 1]), 0]
    ts, rs = shock_track(f, tb)
    rsh = {d: (rs[np.argmin(np.abs(ts - d))] if ts.size and ts.max() >= d - 0.5 else np.nan)
           for d in (5, 10, 15)}
    rho = units.rho_to_cgs(f["snap_rho"][-1])
    rf = f["snap_rf"][-1]
    vol = 4 * np.pi * (rf[1:]**3 - rf[:-1]**3) / 3
    pns = rho > 1e11
    m_pns = units.mass_to_msun(np.sum(f["snap_rho"][-1][pns] * vol[pns]))
    th = f["snap_theta"][-1]
    r = f["snap_r"][-1]
    on = np.nonzero(h[:, 9])[0]
    cond = np.abs(th) > np.pi / 2
    post = h[:, 0] > tb + 10
    return dict(f=f, h=h, tb=tb, ts=ts, rs=rs, rsh=rsh, m_pns=m_pns, ncell=r.size,
                rho_post=h[post, 1].mean(), t_on=h[on[0], 0] - tb if on.size else np.nan,
                R_cond=r[cond].max() if cond.any() else 0.0, nsteps=len(h))


def main():
    out = sys.argv[1]
    runs = [(metrics(p), lab) for p, lab in (a.split(":", 1) for a in sys.argv[2:])]
    print("| malla | celdas | pasos | t_b [ms] | ρ_c,max | ρ_c (t_b+10–15) | R_choque +5/+10/+15 ms [km] | "
          "M_PNS [M☉] | activación | R_cond [km] | E_axión [M☉] | θ_c final |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for M, lab in runs:
        h = M["h"]
        rs = "/".join(f"{M['rsh'][d]:.0f}" for d in (5, 10, 15))
        print(f"| {lab} | {M['ncell']} | {M['nsteps']} | {M['tb']:.3f} | {h[:, 1].max():.3e} | "
              f"{M['rho_post']:.3e} | {rs} | {M['m_pns']:.4f} | {M['t_on']:+.3f} ms | "
              f"{M['R_cond']:.2f} | {h[-1, 10]:.3e} | {h[-1, 9]:+.3f} |")
    fig, ax = plt.subplots(2, 3, figsize=(14, 8))
    for k, (M, lab) in enumerate(runs):
        c = f"C{k}"
        h, f, tb = M["h"], M["f"], M["tb"]
        ax[0, 0].plot(h[:, 0] - tb, h[:, 1] / 1e14, color=c, lw=1, label=lab)
        ax[0, 1].plot(M["ts"], M["rs"], color=c, lw=1.3)
        ax[0, 2].semilogy(h[:, 0] - tb, np.maximum(np.abs(h[:, 9]), 1e-6), color=c, lw=0.9)
        ax[1, 0].loglog(f["snap_r"][-1], units.rho_to_cgs(f["snap_rho"][-1]), color=c, lw=1.2)
        ax[1, 1].plot(f["snap_r"][-1], f["snap_theta"][-1], color=c, lw=1.2)
        ax[1, 2].plot(f["snap_m"][-1] / units.MSUN_KM, f["snap_ye"][-1], color=c, lw=1.2)
    ax[0, 0].set(xlim=(-1, 15), ylim=(0, 8), xlabel="t − t_b [ms]", ylabel="ρ_c [10¹⁴ g/cm³]")
    ax[0, 0].legend(fontsize=8)
    ax[0, 1].set(xlabel="t − t_b [ms]", ylabel="radio del choque [km]")
    ax[0, 2].set(xlim=(-1, 15), ylim=(1e-5, 5), xlabel="t − t_b [ms]", ylabel="|θ_c|")
    ax[1, 0].set(xlim=(0.1, 1200), ylim=(1e6, 1e15), xlabel="r [km]", ylabel="ρ final [g/cm³]")
    ax[1, 1].set(xlim=(0, 25), xlabel="r [km]", ylabel="θ final")
    ax[1, 2].set(xlim=(0, 1.6), xlabel="masa encerrada [M☉]", ylabel="Ye final")
    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.suptitle("Convergencia en malla: LS180 + Ye(ρ) + P_ν + axión 12 kHz (t_b + 15 ms)")
    fig.tight_layout()
    fig.savefig(out, dpi=115)


if __name__ == "__main__":
    main()
