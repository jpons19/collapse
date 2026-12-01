"""Animacion de colapsos con campo axionico (run_collapse.py --axion ...).

    python scripts/animate_axion.py salida.gif a.npz "etiqueta A" [b.npz "etiqueta B" ...]

Paneles: rho(r) con la densidad critica n_c, theta(r), v(r), rho_c(t), |theta_c|(t) en escala
logaritmica (crecimiento taquionico) y energia del campo E_axion(t). El tiempo se mide desde el
rebote de cada ejecucion. Fotogramas: el colapso en pasos de log rho_c, cada 0.05 ms entre la
activacion del campo y t_b + 3 ms, y despues cada 0.25 ms.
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
from pycollapse.axion import AxionModel

out = sys.argv[1]
pairs = list(zip(sys.argv[2::2], sys.argv[3::2]))
COLORS = ["C3", "C2", "C0", "C4"]
RHO_CRIT = AxionModel(6.0).rho_c * units.RHO_UNIT          # n_c no depende de nu_a


def load(path):
    f = np.load(path)
    h = f["hist"]
    tb = h[np.argmax(h[:, 1]), 0]
    th = f["snap_theta"]
    active = np.where(np.abs(th).max(axis=1) > 0)[0]
    return dict(t=f["snap_t"] * units.MS_PER_KM - tb, r=f["snap_r"][0],
                rho=units.rho_to_cgs(f["snap_rho"]), v=f["snap_v"], theta=th, h=h, tb=tb,
                t_on=(f["snap_t"][active[0]] * units.MS_PER_KM - tb) if active.size else np.nan)


runs = [load(p) for p, _ in pairs]
A = runs[0]
t = A["t"]
rhoc = A["rho"][:, 0]
t_on = np.nanmin([R["t_on"] for R in runs])
pre = np.where(t < t_on - 0.05)[0]
targets = np.linspace(np.log10(rhoc[pre[0]]), np.log10(rhoc[pre[-1]]), 30)
frames = [pre[np.argmin(np.abs(np.log10(rhoc[pre]) - x))] for x in targets]
frames += [int(np.argmin(np.abs(t - x))) for x in np.arange(t_on - 0.05, 3.0, 0.05)]
frames += [int(np.argmin(np.abs(t - x))) for x in np.arange(3.0, t[-1], 0.25)]
frames = sorted(set(frames)) + [frames[-1]] * 12
match = [{i: int(np.argmin(np.abs(R["t"] - t[i]))) for i in set(frames)} for R in runs]

plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(2, 3, figsize=(14, 7.4))
(a_rho, a_th, a_v), (a_c, a_tc, a_e) = ax
XL = (0.3, 300.0)
lines = []
for R, (_, lab), c in zip(runs, pairs, COLORS):
    l1, = a_rho.loglog([], [], color=c, lw=1.5, label=lab)
    l2, = a_th.semilogx([], [], color=c, lw=1.5)
    l3, = a_v.semilogx([], [], color=c, lw=1.5)
    a_c.plot(R["h"][:, 0] - R["tb"], R["h"][:, 1] / 1e14, color=c, lw=1.1, label=lab)
    a_tc.semilogy(R["h"][:, 0] - R["tb"], np.maximum(np.abs(R["h"][:, 9]), 1e-6), color=c, lw=1.0)
    a_e.semilogy(R["h"][:, 0] - R["tb"], np.maximum(R["h"][:, 10], 1e-9), color=c, lw=1.1)
    lines.append((l1, l2, l3))
a_rho.loglog(A["r"], A["rho"][0], color="0.75", ls=":", lw=1, label="inicial")
a_rho.axhline(RHO_CRIT, color="k", lw=0.8, ls="--")
a_rho.text(0.4, RHO_CRIT * 1.8, r"$n_c$ (umbral del condensado)", fontsize=8)
a_rho.set(xlim=XL, ylim=(1e9, 2e15), xlabel="r [km]", ylabel=r"$\rho$ [g cm$^{-3}$]")
a_rho.legend(fontsize=8, loc="lower left")
for yv in (np.pi, -np.pi):
    a_th.axhline(yv, color="0.6", lw=0.6, ls=":")
a_th.set(xlim=XL, ylim=(-3.6, 3.6), xlabel="r [km]", ylabel=r"$\theta = a/f_a$")
a_th.set_yticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
a_th.set_yticklabels([r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])
a_v.axhline(0, color="0.6", lw=0.6)
a_v.set(xlim=XL, ylim=(-0.3, 0.15), xlabel="r [km]", ylabel="v / c")
a_c.axhline(RHO_CRIT / 1e14, color="k", lw=0.8, ls="--")
a_c.set(xlim=(-2, 15), ylim=(0, 8), xlabel=r"$t - t_b$ [ms]", ylabel=r"$\rho_c$ [10$^{14}$ g cm$^{-3}$]")
a_c.legend(fontsize=8, loc="lower right")
a_tc.axhline(np.pi, color="0.6", lw=0.6, ls=":")
a_tc.set(xlim=(-1, 15), ylim=(1e-5, 5), xlabel=r"$t - t_b$ [ms]", ylabel=r"$|\theta_c|$")
a_tc.set_title("crecimiento de θ en el centro (semilla 10⁻³)", fontsize=9)
a_e.set(xlim=(-1, 15), ylim=(1e-8, 3e-2), xlabel=r"$t - t_b$ [ms]", ylabel=r"$E_{\rm axión}$ [M$_\odot$]")
marks = [ax_.axvline(0, color="k", lw=0.8) for ax_ in (a_c, a_tc, a_e)]
title = fig.suptitle("")
fig.tight_layout(rect=(0, 0, 1, 0.95))


def draw(i):
    for R, m, (l1, l2, l3) in zip(runs, match, lines):
        j = m[i]
        l1.set_data(R["r"], R["rho"][j])
        l2.set_data(R["r"], R["theta"][j])
        l3.set_data(R["r"], R["v"][j])
    for mk in marks:
        mk.set_xdata([t[i], t[i]])
    phase = ("colapso" if t[i] < t_on else
             "campo activo: crecimiento taquiónico" if t[i] < 0.5 else "rebote, choque y condensado")
    title.set_text(f"Colapso con EOS híbrida y axión dinámico (Klein-Gordon no lineal)     "
                   f"t − t_b = {t[i]:+7.2f} ms  — {phase}")


anim = FuncAnimation(fig, draw, frames=frames, blit=False)
anim.save(out, writer=PillowWriter(fps=12), dpi=85)
print("ok", out, len(frames), "fotogramas")
