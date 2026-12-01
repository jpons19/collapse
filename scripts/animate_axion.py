"""Animacion de colapsos con campo axionico (run_collapse.py --axion ...).

    python scripts/animate_axion.py salida.gif a.npz "etiqueta A" [b.npz "etiqueta B" ...] [--abs] [--title T]

Con --abs el tiempo es absoluto (util si los rebotes difieren mucho o alguna ejecucion no rebota).
La densidad critica n_c de cada ejecucion se lee de sus argumentos (axion_eps) y se dibuja con su
color. Las instantaneas con NaN se descartan: una ejecucion interrumpida se queda congelada en su
ultimo estado valido.

Paneles: rho(r) con la densidad critica n_c, theta(r), v(r), rho_c(t), |theta_c|(t) en escala
logaritmica (crecimiento taquionico) y energia del campo E_axion(t). El tiempo se mide desde el
rebote de cada ejecucion. Fotogramas: el colapso en pasos de log rho_c, cada 0.05 ms entre la
activacion del campo y t_b + 3 ms, y despues cada 0.25 ms.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # raiz del repo

import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

from pycollapse import units
from pycollapse.axion import AxionModel

argv = sys.argv[1:]
TITLE = "Colapso con axión dinámico (Klein-Gordon no lineal)"
if "--title" in argv:
    k = argv.index("--title")
    TITLE = argv[k + 1]
    del argv[k:k + 2]
ABS = "--abs" in argv
argv = [a for a in argv if a != "--abs"]
out = argv[0]
pairs = list(zip(argv[1::2], argv[2::2]))
COLORS = ["C3", "C2", "C0", "C4"]


def load(path):
    f = np.load(path)
    h = f["hist"]
    h = h[np.isfinite(h[:, 1])]
    tb = 0.0 if ABS else h[np.argmax(h[:, 1]), 0]
    ok = np.isfinite(f["snap_rho"]).all(axis=1) & np.isfinite(f["snap_theta"]).all(axis=1)
    th = f["snap_theta"][ok]
    active = np.where(np.abs(th).max(axis=1) > 0)[0]
    eps = json.loads(str(f["args"])).get("axion_eps", 0.1) if "args" in f.files else 0.1
    t = f["snap_t"][ok] * units.MS_PER_KM - tb
    return dict(t=t, r=f["snap_r"][0], rho=units.rho_to_cgs(f["snap_rho"][ok]), v=f["snap_v"][ok],
                theta=th, h=h, tb=tb, rho_crit=AxionModel(6.0, eps=eps).rho_c * units.RHO_UNIT,
                t_on=t[active[0]] if active.size else np.nan, t_peak=h[np.argmax(h[:, 1]), 0] - tb)


runs = [load(p) for p, _ in pairs]
A = max(runs, key=lambda R: R["t"][-1])
t = A["t"]
rhoc = A["rho"][:, 0]
t_on = np.nanmin([R["t_on"] for R in runs])
pre = np.where(t < t_on - 0.05)[0]
targets = np.linspace(np.log10(rhoc[pre[0]]), np.log10(rhoc[pre[-1]]), 30)
frames = [pre[np.argmin(np.abs(np.log10(rhoc[pre]) - x))] for x in targets]
t_fast = max(R["t_peak"] for R in runs) + 3.0
frames += [int(np.argmin(np.abs(t - x))) for x in np.arange(t_on - 0.05, t_fast, 0.05)]
frames += [int(np.argmin(np.abs(t - x))) for x in np.arange(t_fast, t[-1], 0.25)]
frames = sorted(set(frames)) + [frames[-1]] * 12
match = [{i: int(np.argmin(np.abs(R["t"] - t[i]))) for i in set(frames)} for R in runs]
TL = (t_on - 3.0, t[-1]) if ABS else (-2, 15)
XLAB = r"$t$ [ms]" if ABS else r"$t - t_b$ [ms]"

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
for R, c in zip(runs, COLORS):
    a_rho.axhline(R["rho_crit"], color=c, lw=0.8, ls="--")
    a_c.axhline(R["rho_crit"] / 1e14, color=c, lw=0.6, ls="--")
a_rho.text(0.4, runs[0]["rho_crit"] * 1.8, r"-- $n_c$ (umbral del condensado)", fontsize=8)
a_rho.set(xlim=XL, ylim=(1e9, 2e15), xlabel="r [km]", ylabel=r"$\rho$ [g cm$^{-3}$]")
a_rho.legend(fontsize=8, loc="lower left")
for yv in (np.pi, -np.pi):
    a_th.axhline(yv, color="0.6", lw=0.6, ls=":")
a_th.set(xlim=XL, ylim=(-3.6, 3.6), xlabel="r [km]", ylabel=r"$\theta = a/f_a$")
a_th.set_yticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
a_th.set_yticklabels([r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])
a_v.axhline(0, color="0.6", lw=0.6)
a_v.set(xlim=XL, ylim=(-0.3, 0.15), xlabel="r [km]", ylabel="v / c")
a_c.set(xlim=TL, ylim=(0, 8), xlabel=XLAB, ylabel=r"$\rho_c$ [10$^{14}$ g cm$^{-3}$]")
a_c.legend(fontsize=8, loc="lower right")
a_tc.axhline(np.pi, color="0.6", lw=0.6, ls=":")
a_tc.set(xlim=TL, ylim=(1e-5, 5), xlabel=XLAB, ylabel=r"$|\theta_c|$")
a_tc.set_title("crecimiento de θ en el centro (semilla 10⁻³)", fontsize=9)
a_e.set(xlim=TL, ylim=(1e-8, 3e-2), xlabel=XLAB, ylabel=r"$E_{\rm axión}$ [M$_\odot$]")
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
    if ABS:
        title.set_text(f"{TITLE}     t = {t[i]:7.2f} ms")
    else:
        phase = ("colapso" if t[i] < t_on else
                 "campo activo: crecimiento taquiónico" if t[i] < 0.5 else "rebote, choque y condensado")
        title.set_text(f"{TITLE}     t − t_b = {t[i]:+7.2f} ms  — {phase}")


anim = FuncAnimation(fig, draw, frames=frames, blit=False)
anim.save(out, writer=PillowWriter(fps=12), dpi=85)
print("ok", out, len(frames), "fotogramas")
