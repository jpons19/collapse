"""Animacion comparando dos ejecuciones de run_collapse.py (EOS hibrida).

    python animate_compare.py a.npz "etiqueta A" b.npz "etiqueta B" salida.gif

Los fotogramas se eligen sobre la ejecucion A (antes del rebote uniformes en
log rho_c, cerca del rebote cada 0.05 ms, despues cada 0.4 ms); para B se toma
la instantanea mas proxima en tiempo absoluto.
"""
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

from pycollapse import units
from pycollapse.eos import HybridEOS

fa, la, fb, lb, out = sys.argv[1:6]
eos = HybridEOS()      # mismos parametros por defecto que run_collapse.py
CA, CB = "C3", "C2"


def load(path):
    f = np.load(path)
    h = f["hist"]
    d = dict(t=f["snap_t"] * units.MS_PER_KM, r=f["snap_r"][0],
             rho=units.rho_to_cgs(f["snap_rho"]), v=f["snap_v"], alpha=f["snap_alpha"],
             eth=np.maximum(f["snap_eps"] - eos.eps_cold(f["snap_rho"]), 1e-12), h=h,
             tb=h[np.argmax(h[:, 1]), 0])
    return d


A, B = load(fa), load(fb)
tb = A["tb"]
t = A["t"]
rhoc = A["rho"][:, 0]

pre = np.where(t < tb - 0.3)[0]
targets = np.linspace(np.log10(rhoc[pre[0]]), np.log10(rhoc[pre[-1]]), 60)
frames = [pre[np.argmin(np.abs(np.log10(rhoc[pre]) - x))] for x in targets]
frames += list(np.where((t >= tb - 0.3) & (t < tb + 2.0))[0])
post = np.where(t >= tb + 2.0)[0]
frames += [post[np.argmin(np.abs(t[post] - x))] for x in np.arange(tb + 2.0, t[-1], 0.4)]
frames = sorted(set(frames))
frames += [frames[-1]] * 12
match = {i: int(np.argmin(np.abs(B["t"] - t[i]))) for i in set(frames)}

plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(2, 3, figsize=(14, 7.2))
(a_rho, a_v, a_th), (a_dif, a_c, a_z) = ax
XL = (0.3, 2e3)

la_rho, = a_rho.loglog([], [], color=CA, lw=1.6, label=la)
lb_rho, = a_rho.loglog([], [], color=CB, lw=1.2, ls="--", label=lb)
a_rho.loglog(A["r"], A["rho"][0], color="0.75", lw=1, ls=":", label="inicial")
a_rho.axhline(units.rho_to_cgs(eos.rho_nuc), color="0.4", lw=0.7, ls=":")
a_rho.text(150, units.rho_to_cgs(eos.rho_nuc) * 2.5, r"$\rho_{\rm nuc}$", color="0.3")
a_rho.set(xlim=XL, ylim=(1e3, 1e15), xlabel="r [km]", ylabel=r"$\rho$ [g cm$^{-3}$]")
a_rho.legend(loc="lower left", fontsize=8)

la_v, = a_v.semilogx([], [], color=CA, lw=1.6)
lb_v, = a_v.semilogx([], [], color=CB, lw=1.2, ls="--")
a_v.axhline(0, color="0.6", lw=0.6)
a_v.set(xlim=XL, ylim=(-0.2, 0.12), xlabel="r [km]", ylabel="v / c")

la_th, = a_th.loglog([], [], color=CA, lw=1.6)
lb_th, = a_th.loglog([], [], color=CB, lw=1.2, ls="--")
a_th.set(xlim=XL, ylim=(1e-5, 0.1), xlabel="r [km]",
         ylabel=r"$\varepsilon_{\rm th} = \varepsilon - \varepsilon_{\rm cold}$")

l_dif, = a_dif.semilogx([], [], color="k", lw=1.0)
a_dif.axhline(0, color="0.6", lw=0.6)
a_dif.set(xlim=XL, ylim=(-0.1, 0.1), xlabel="r [km]",
          ylabel=rf"$(\rho_{{\rm {lb}}} - \rho_{{\rm {la}}})/\rho_{{\rm {la}}}$")
a_dif.set_title("diferencia relativa de densidad", fontsize=9)

for D, c, lab in ((A, CA, la), (B, CB, lb)):
    a_c.semilogy(D["h"][:, 0] - tb, D["h"][:, 1], color=c, lw=1.1, label=lab)
    a_z.plot(D["h"][:, 0] - tb, D["h"][:, 1] / 1e14, color=c, lw=0.9, label=lab)
dot_a, = a_c.semilogy([], [], "o", color=CA, ms=6)
dot_b, = a_c.semilogy([], [], "o", color=CB, ms=4)
a_c.axvline(0, color="0.6", lw=0.6, ls=":")
a_c.set(xlim=(A["h"][0, 0] - tb, A["h"][-1, 0] - tb), xlabel=r"$t - t_{\rm b}$ [ms]",
        ylabel=r"$\rho_c$ [g cm$^{-3}$]")
a_c.legend(loc="lower right", fontsize=8)
zl = a_z.axvline(0, color="k", lw=0.8)
a_z.set(xlim=(-1.0, 3.0), ylim=(0.5, 6.0), xlabel=r"$t - t_{\rm b}$ [ms]",
        ylabel=r"$\rho_c$ [10$^{14}$ g cm$^{-3}$]")
a_z.set_title(r"$\rho_c$ cerca del rebote (ruido central)", fontsize=9)

title = fig.suptitle("")
fig.tight_layout(rect=(0, 0, 1, 0.95))


def draw(i):
    j = match[i]
    la_rho.set_data(A["r"], A["rho"][i])
    lb_rho.set_data(B["r"], B["rho"][j])
    la_v.set_data(A["r"], A["v"][i])
    lb_v.set_data(B["r"], B["v"][j])
    la_th.set_data(A["r"], A["eth"][i])
    lb_th.set_data(B["r"], B["eth"][j])
    rb = np.interp(np.log(A["r"]), np.log(B["r"]), B["rho"][j])
    l_dif.set_data(A["r"], rb / A["rho"][i] - 1.0)
    dot_a.set_data([t[i] - tb], [A["rho"][i, 0]])
    dot_b.set_data([B["t"][j] - tb], [B["rho"][j, 0]])
    zl.set_xdata([t[i] - tb, t[i] - tb])
    phase = "colapso" if t[i] < tb else "rebote y choque"
    title.set_text(f"EOS hibrida, n=400, HLLC + RK2 + CFL 0.8:  {la} (rojo) frente a {lb} (verde, discontinua)"
                   f"     t = {t[i]:6.2f} ms   (t − t_b = {t[i] - tb:+6.2f} ms) — {phase}")
    return la_rho, lb_rho, la_v, lb_v, la_th, lb_th, l_dif, dot_a, dot_b, title


anim = FuncAnimation(fig, draw, frames=frames, blit=False)
anim.save(out, writer=PillowWriter(fps=12), dpi=85)
print("ok", out, len(frames), "fotogramas")
