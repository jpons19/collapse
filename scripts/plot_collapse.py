"""Figuras de una ejecucion de run_collapse.py:  python scripts/plot_collapse.py salida.npz [prefijo]"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # raiz del repo

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pycollapse import units

f = np.load(sys.argv[1])
pre = sys.argv[2] if len(sys.argv) > 2 else "collapse"
h = f["hist"]
tb = float(f["t_bounce"])
t = f["snap_t"] * units.MS_PER_KM

fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
ax[0].semilogy(h[:, 0], h[:, 1])
ax[0].axvline(tb, color="gray", ls=":")
ax[0].set_xlabel("t [ms]"); ax[0].set_ylabel(r"$\rho_c$ [g cm$^{-3}$]")
ax[0].set_title(f"rebote: t = {tb:.2f} ms")

sel = [np.argmin(np.abs(t - x)) for x in (tb - 10, tb - 2, tb - 0.5, tb + 1, tb + 3, tb + 8, t[-1])]
sel = sorted(set(sel))
cmap = plt.get_cmap("viridis")
for k, i in enumerate(sel):
    c = cmap(k / max(1, len(sel) - 1))
    lab = f"{t[i] - tb:+.1f} ms"
    ax[1].loglog(f["snap_r"][i], units.rho_to_cgs(f["snap_rho"][i]), color=c, label=lab)
    ax[2].semilogx(f["snap_r"][i], f["snap_v"][i], color=c, label=lab)
ax[1].set_xlabel("r [km]"); ax[1].set_ylabel(r"$\rho$ [g cm$^{-3}$]")
ax[2].set_xlabel("r [km]"); ax[2].set_ylabel("v / c")
ax[2].legend(fontsize=7, title=r"$t - t_b$", title_fontsize=7)
for a in ax[1:]:
    a.set_xlim(0.3, 2e3)
fig.tight_layout()
fig.savefig(f"{pre}.png", dpi=150)
print("ok", f"{pre}.png")
