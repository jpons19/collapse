"""Animacion de una ejecucion de run_collapse.py (EOS hibrida).

    python scripts/animate_collapse.py salida.npz animacion.gif

Los fotogramas se eligen de forma no uniforme en el tiempo: antes del rebote
uniformes en log(rho_c), alrededor del rebote cada 0.05 ms y despues cada 0.5 ms.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # raiz del repo


import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

from pycollapse import units
from pycollapse.eos import HybridEOS

f = np.load(sys.argv[1])
out = sys.argv[2] if len(sys.argv) > 2 else "collapse.gif"
eos = HybridEOS()      # mismos parametros por defecto que run_collapse.py

t = f["snap_t"] * units.MS_PER_KM
r = f["snap_r"][0]
rho = units.rho_to_cgs(f["snap_rho"])
vel = f["snap_v"]
alpha = f["snap_alpha"]
eth = np.maximum(f["snap_eps"] - eos.eps_cold(f["snap_rho"]), 1e-12)   # energia termica
h = f["hist"]
tb = float(f["t_bounce"])
rhoc = rho[:, 0]

# --- seleccion de fotogramas ---
pre = np.where(t < tb - 0.3)[0]
targets = np.linspace(np.log10(rhoc[pre[0]]), np.log10(rhoc[pre[-1]]), 70)
frames = [pre[np.argmin(np.abs(np.log10(rhoc[pre]) - x))] for x in targets]
frames += list(np.where((t >= tb - 0.3) & (t < tb + 2.0))[0])
post = np.where(t >= tb + 2.0)[0]
frames += [post[np.argmin(np.abs(t[post] - x))] for x in np.arange(tb + 2.0, t[-1], 0.4)]
frames = sorted(set(frames))
frames += [frames[-1]] * 12          # pausa al final

# --- figura ---
plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(2, 2, figsize=(10, 6.4))
(a_rho, a_v), (a_th, a_c) = ax
l_rho, = a_rho.loglog([], [], color="C0", lw=1.6)
l_rho0, = a_rho.loglog(r, rho[0], color="0.7", lw=1, ls="--", label="inicial")
a_rho.axhline(units.rho_to_cgs(eos.rho_nuc), color="C3", lw=0.8, ls=":")
a_rho.text(150, units.rho_to_cgs(eos.rho_nuc) * 2.5, r"$\rho_{\rm nuc}$", color="C3")
a_rho.set(xlim=(0.3, 2e3), ylim=(1e3, 1e15), xlabel="r [km]", ylabel=r"$\rho$ [g cm$^{-3}$]")
a_rho.legend(loc="lower left", fontsize=8)

l_v, = a_v.semilogx([], [], color="C1", lw=1.6)
a_v.axhline(0, color="0.6", lw=0.6)
a_v.set(xlim=(0.3, 2e3), ylim=(-0.2, 0.12), xlabel="r [km]", ylabel="v / c")

l_th, = a_th.loglog([], [], color="C2", lw=1.6)
a_th.set(xlim=(0.3, 2e3), ylim=(1e-5, 0.1), xlabel="r [km]",
         ylabel=r"$\varepsilon_{\rm th} = \varepsilon - \varepsilon_{\rm cold}$")

a_c.semilogy(h[:, 0] - tb, h[:, 1], color="C0", lw=1.2)
dot, = a_c.semilogy([], [], "o", color="C3", ms=6)
a_c.set(xlim=(h[0, 0] - tb, h[-1, 0] - tb), xlabel=r"$t - t_{\rm b}$ [ms]",
        ylabel=r"$\rho_c$ [g cm$^{-3}$]")
a_c.axvline(0, color="0.6", lw=0.6, ls=":")
ax_in = a_c.inset_axes([0.55, 0.12, 0.4, 0.45])
ax_in.plot(h[:, 0] - tb, h[:, 1] / 1e14, color="C0", lw=1)
dot_in, = ax_in.plot([], [], "o", color="C3", ms=4)
ax_in.set_xlim(-1.5, 6)
ax_in.set_ylim(0, 5)
ax_in.set_title(r"$\rho_c/10^{14}$ cerca del rebote", fontsize=7)
ax_in.tick_params(labelsize=6)

title = fig.suptitle("")
fig.tight_layout(rect=(0, 0, 1, 0.95))


def draw(i):
    l_rho.set_data(r, rho[i])
    l_v.set_data(r, vel[i])
    l_th.set_data(r, eth[i])
    dot.set_data([t[i] - tb], [rhoc[i]])
    dot_in.set_data([t[i] - tb], [rhoc[i] / 1e14])
    phase = "colapso" if t[i] < tb else "rebote y propagacion del choque"
    title.set_text(f"Colapso con EOS hibrida (Γ₁=1.31, Γ₂=2.5, Γ_th=1.5)   "
                   f"t = {t[i]:6.2f} ms   (t − t_b = {t[i] - tb:+6.2f} ms)   — {phase}   "
                   f"α_c = {alpha[i, 0]:.3f}")
    return l_rho, l_v, l_th, dot, dot_in, title


anim = FuncAnimation(fig, draw, frames=frames, blit=False)
anim.save(out, writer=PillowWriter(fps=12), dpi=90)
print("ok", out, len(frames), "fotogramas")
