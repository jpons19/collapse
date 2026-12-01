"""Figura de comparacion de la desleptonizacion Ye(rho) con LS180.

    python -m studies.plot_yeofrho salida.png run1.npz:"etiqueta 1" run2.npz:"etiqueta 2" ... [--fortran snNNNNN]
"""
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pycollapse import units
from pycollapse.eos.table import TableEOS
from pycollapse.initial import read_fortran_model

TABLE = "eostables/LS180_234r_136t_50y_analmu_20091212_SVNr26.h5"


def shock_track(d, tb, t):
    rs, ts, ms = [], [], []
    for k in np.where(t > tb + 0.3)[0]:
        dv = np.diff(d["snap_v"][k])
        j = np.argmin(dv)
        if dv[j] < -0.01:
            rs.append(0.5 * (d["snap_r"][k][j] + d["snap_r"][k][j + 1]))
            ts.append(t[k] - tb)
            ms.append(d["snap_m"][k][j] / units.MSUN_KM)
    return np.array(ts), np.array(rs), np.array(ms)


def main():
    args = sys.argv[1:]
    fort = None
    if "--fortran" in args:
        k = args.index("--fortran")
        fort = args[k + 1]
        del args[k:k + 2]
    out = args[0]
    files, labels = zip(*(a.split(":", 1) for a in args[1:]))
    colors = [f"C{i}" for i in (0, 1, 3, 2, 4, 5)]
    eos = TableEOS(TABLE)
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    for f, lab, c in zip(files, labels, colors):
        d = np.load(f)
        h = d["hist"]
        tb = float(d["t_bounce"])
        t = d["snap_t"] * units.MS_PER_KM
        ax[0, 0].semilogy(h[:, 0], h[:, 1], color=c, lw=1.2, label=f"{lab}: t_b = {tb:.1f} ms")
        i = np.argmin(np.abs(t - tb))
        m = d["snap_m"][i] / units.MSUN_KM
        ax[0, 1].plot(m, d["snap_ye"][i], color=c, lw=1.5, label=lab)
        _, s, _ = eos.thermo(d["snap_rho"][i], d["snap_eps"][i], d["snap_ye"][i])
        ax[1, 0].plot(m, s, color=c, lw=1.5, label=lab)
        ts, rs, ms = shock_track(d, tb, t)
        ax[1, 1].plot(ts, rs, color=c, lw=1.5, label=lab)
        print(f"{lab:34s} t_b={tb:7.2f} ms  rho_c,max={h[:, 1].max():.3e}  Ye_c={d['snap_ye'][i][0]:.3f}  "
              f"s_c={s[0]:.2f}  M(choque, t_b+1ms)={ms[np.argmin(np.abs(ts - 1))]:.2f} Msun  "
              f"R_sh(+10ms)={rs[np.argmin(np.abs(ts - 10))]:.0f} km  R_sh(+{ts[-1]:.0f}ms)={rs[-1]:.0f} km")
    if fort:
        mF = read_fortran_model(fort)
        ax[0, 1].plot(mF["m"] / units.MSUN_KM, mF["ye"], "k:", lw=1.2,
                      label="Fortran original, icaptures=1 (antes del rebote)")
    ax[0, 0].set(xlim=(100, 180), xlabel="t [ms]", ylabel="ρc [g/cm³]", title="Densidad central")
    ax[0, 1].set(xlabel="masa encerrada [M☉]", ylabel="Ye", title="Ye en el rebote", xlim=(0, 1.56))
    ax[1, 0].set(xlabel="masa encerrada [M☉]", ylabel="s [k_B/barión]", title="Entropía en el rebote",
                 xlim=(0, 1.56))
    ax[1, 1].set(xlabel="t − t_b [ms]", ylabel="radio del choque [km]",
                 title="Propagación del choque (malla hasta 1154 km)")
    for a in ax.flat:
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.suptitle("Colapso desde sn00000 con LS180: desleptonización Ye(ρ) de Liebendörfer (2005)")
    fig.tight_layout()
    fig.savefig(out, dpi=120)


if __name__ == "__main__":
    main()
