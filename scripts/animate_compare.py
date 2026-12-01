"""Animacion comparando dos ejecuciones de run_collapse.py.

    python scripts/animate_compare.py a.npz "etiqueta A" b.npz "etiqueta B" salida.gif [--table TABLA.h5] [--title "..."]

Sin --table (EOS hibrida): paneles rho, v, eps_th, diferencia relativa de rho, rho_c(t)
y rho_c cerca del rebote. Con --table (EOS tabulada): rho, v, entropia, Ye, rho_c(t) y
rho_c cerca del rebote.

Los fotogramas se eligen sobre la ejecucion A (antes del rebote uniformes en
log rho_c, cerca del rebote cada 0.05 ms, despues cada 0.4 ms); para B se toma
la instantanea mas proxima en tiempo relativo al rebote (t - t_b).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # raiz del repo

import argparse

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

from pycollapse import units

ap = argparse.ArgumentParser()
ap.add_argument("fa")
ap.add_argument("la")
ap.add_argument("fb")
ap.add_argument("lb")
ap.add_argument("out")
ap.add_argument("--table", default=None)
ap.add_argument("--title", default=None)
args = ap.parse_args()
la, lb = args.la, args.lb
CA, CB = "C3", "C2"

if args.table:
    from pycollapse.eos.table import TableEOS
    eos = TableEOS(args.table)
    rho_nuc_cgs = 2.0e14
else:
    from pycollapse.eos import HybridEOS
    eos = HybridEOS()
    rho_nuc_cgs = units.rho_to_cgs(eos.rho_nuc)


def load(path):
    f = np.load(path)
    h = f["hist"]
    d = dict(t=f["snap_t"] * units.MS_PER_KM, r=f["snap_r"][0], rho_g=f["snap_rho"],
             eps=f["snap_eps"], ye=f["snap_ye"], m=f["snap_m"] / units.MSUN_KM,
             rho=units.rho_to_cgs(f["snap_rho"]), v=f["snap_v"], h=h,
             tb=h[np.argmax(h[:, 1]), 0])
    return d


A, B = load(args.fa), load(args.fb)
tb = A["tb"]
t = A["t"]
rhoc = A["rho"][:, 0]

pre = np.where(t < tb - 0.3)[0]
targets = np.linspace(np.log10(rhoc[pre[0]]), np.log10(rhoc[pre[-1]]), 60)
frames = [pre[np.argmin(np.abs(np.log10(rhoc[pre]) - x))] for x in targets]
frames += [int(np.argmin(np.abs(t - x))) for x in np.arange(tb - 0.3, tb + 2.0, 0.05)]
post = np.where(t >= tb + 2.0)[0]
frames += [post[np.argmin(np.abs(t[post] - x))] for x in np.arange(tb + 2.0, t[-1], 0.4)]
frames = sorted(set(frames))
frames += [frames[-1]] * 12
match = {i: int(np.argmin(np.abs((B["t"] - B["tb"]) - (t[i] - tb)))) for i in set(frames)}


def third(D, i):
    """Tercer panel: entropia (tabla) o energia termica (hibrida)."""
    if args.table:
        return eos.thermo(D["rho_g"][i], D["eps"][i], D["ye"][i])[1]
    return np.maximum(D["eps"][i] - eos.eps_cold(D["rho_g"][i]), 1e-12)


plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(2, 3, figsize=(14, 7.2))
(a_rho, a_v, a_th), (a_4, a_c, a_z) = ax
XL = (0.3, 1.2e3) if args.table else (0.3, 2e3)

la_rho, = a_rho.loglog([], [], color=CA, lw=1.6, label=la)
lb_rho, = a_rho.loglog([], [], color=CB, lw=1.2, ls="--", label=lb)
a_rho.loglog(A["r"], A["rho"][0], color="0.75", lw=1, ls=":", label="inicial")
a_rho.axhline(rho_nuc_cgs, color="0.4", lw=0.7, ls=":")
a_rho.text(150, rho_nuc_cgs * 2.5, r"$\rho_{\rm nuc}$", color="0.3")
if args.table:
    a_rho.axhline(2e12, color="C0", lw=0.7, ls=":")
    a_rho.text(150, 2e12 * 2.5, r"$\rho_{\rm trap}$", color="C0")
a_rho.set(xlim=XL, ylim=(1e6 if args.table else 1e3, 1e15), xlabel="r [km]",
          ylabel=r"$\rho$ [g cm$^{-3}$]")
a_rho.legend(loc="lower left", fontsize=8)

la_v, = a_v.semilogx([], [], color=CA, lw=1.6)
lb_v, = a_v.semilogx([], [], color=CB, lw=1.2, ls="--")
a_v.axhline(0, color="0.6", lw=0.6)
a_v.set(xlim=XL, ylim=(-0.2, 0.12), xlabel="r [km]", ylabel="v / c")

if args.table:
    la_th, = a_th.semilogx([], [], color=CA, lw=1.6)
    lb_th, = a_th.semilogx([], [], color=CB, lw=1.2, ls="--")
    a_th.set(xlim=XL, ylim=(0.5, 8), xlabel="r [km]", ylabel=r"s [$k_B$/barión]")
    la_4, = a_4.plot([], [], color=CA, lw=1.6)
    lb_4, = a_4.plot([], [], color=CB, lw=1.2, ls="--")
    a_4.set(xlim=(0, A["m"][0, -1]), ylim=(0.25, 0.45), xlabel=r"masa encerrada [M$_\odot$]",
            ylabel=r"$Y_e$")
    a_4.set_title(r"$Y_e$ frente a la masa", fontsize=9)
else:
    la_th, = a_th.loglog([], [], color=CA, lw=1.6)
    lb_th, = a_th.loglog([], [], color=CB, lw=1.2, ls="--")
    a_th.set(xlim=XL, ylim=(1e-5, 0.1), xlabel="r [km]",
             ylabel=r"$\varepsilon_{\rm th} = \varepsilon - \varepsilon_{\rm cold}$")
    la_4, = a_4.semilogx([], [], color="k", lw=1.0)
    lb_4 = None
    a_4.axhline(0, color="0.6", lw=0.6)
    a_4.set(xlim=XL, ylim=(-0.1, 0.1), xlabel="r [km]",
            ylabel=rf"$(\rho_{{\rm {lb}}} - \rho_{{\rm {la}}})/\rho_{{\rm {la}}}$")
    a_4.set_title("diferencia relativa de densidad", fontsize=9)

for D, c, lab in ((A, CA, la), (B, CB, lb)):
    a_c.semilogy(D["h"][:, 0] - D["tb"], D["h"][:, 1], color=c, lw=1.1, label=lab)
    a_z.plot(D["h"][:, 0] - D["tb"], D["h"][:, 1] / 1e14, color=c, lw=0.9, label=lab)
dot_a, = a_c.semilogy([], [], "o", color=CA, ms=6)
dot_b, = a_c.semilogy([], [], "o", color=CB, ms=4)
a_c.axvline(0, color="0.6", lw=0.6, ls=":")
a_c.set(xlim=(A["h"][0, 0] - tb, A["h"][-1, 0] - tb), xlabel=r"$t - t_{\rm b}$ [ms]",
        ylabel=r"$\rho_c$ [g cm$^{-3}$]")
a_c.legend(loc="lower right", fontsize=8)
zl = a_z.axvline(0, color="k", lw=0.8)
a_z.set(xlim=(-2.0, 6.0), ylim=(0.0, 6.0), xlabel=r"$t - t_{\rm b}$ [ms]",
        ylabel=r"$\rho_c$ [10$^{14}$ g cm$^{-3}$]")
a_z.set_title(r"$\rho_c$ cerca del rebote", fontsize=9)

title = fig.suptitle("")
fig.tight_layout(rect=(0, 0, 1, 0.95))
head = args.title or f"{la} (rojo) frente a {lb} (verde, discontinua)"


def draw(i):
    j = match[i]
    la_rho.set_data(A["r"], A["rho"][i])
    lb_rho.set_data(B["r"], B["rho"][j])
    la_v.set_data(A["r"], A["v"][i])
    lb_v.set_data(B["r"], B["v"][j])
    la_th.set_data(A["r"], third(A, i))
    lb_th.set_data(B["r"], third(B, j))
    if args.table:
        la_4.set_data(A["m"][i], A["ye"][i])
        lb_4.set_data(B["m"][j], B["ye"][j])
    else:
        rb = np.interp(np.log(A["r"]), np.log(B["r"]), B["rho"][j])
        la_4.set_data(A["r"], rb / A["rho"][i] - 1.0)
    dot_a.set_data([t[i] - tb], [A["rho"][i, 0]])
    dot_b.set_data([B["t"][j] - B["tb"]], [B["rho"][j, 0]])
    zl.set_xdata([t[i] - tb, t[i] - tb])
    phase = "colapso" if t[i] < tb else "rebote y choque"
    title.set_text(f"{head}     t − t_b = {t[i] - tb:+7.2f} ms  — {phase}")


anim = FuncAnimation(fig, draw, frames=frames, blit=False)
anim.save(args.out, writer=PillowWriter(fps=12), dpi=85)
print("ok", args.out, len(frames), "fotogramas")
