"""Comparacion en resolucion de los colapsos con axion (run_collapse.py --axion ...).

    python -m studies.axion_resolution FIG.png DIR

Lee DIR/res_nu{6,12}_n{400,800,1600}.npz y dibuja, para cada nu_a: la FFT de theta_c y de rho_c
(t_b + 2 a t_b + 15 ms) para las tres resoluciones y el espectrograma de theta_c de cada una.
Imprime una tabla con t_b, rho_c,max, rho_c final, theta_c final y los picos principales.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from studies.axion_ns_modes import peaks, spectrum

NUS = (6, 12)
NS = (400, 800, 1600)
COL = {400: "C0", 800: "C1", 1600: "C3"}


def load(d, nu, n):
    p = os.path.join(d, f"res_nu{nu}_n{n}.npz")
    if not os.path.exists(p):
        return None
    h = np.load(p)["hist"]
    return h, h[np.argmax(h[:, 1]), 0]


def window(h, tb, col, t0=2.0, t1=15.0):
    m = (h[:, 0] > tb + t0) & (h[:, 0] < tb + t1)
    return h[m, 0], h[m, col]


def main():
    out, d = sys.argv[1], sys.argv[2]
    fig = plt.figure(figsize=(14, 4.2 * len(NUS) + 3.2 * len(NUS)))
    gs = fig.add_gridspec(2 * len(NUS), 3, height_ratios=[1.2, 1.0] * len(NUS))
    print("| nu_a | n | t_b [ms] | rho_c,max | rho_c (t_b+10..15) | theta_c final | picos theta_c [kHz] | picos rho_c [kHz] |")
    print("|---|---|---|---|---|---|---|---|")
    for k, nu in enumerate(NUS):
        a1 = fig.add_subplot(gs[2 * k, 0:2])
        a2 = fig.add_subplot(gs[2 * k, 2])
        for n in NS:
            r = load(d, nu, n)
            if r is None:
                continue
            h, tb = r
            t, th = window(h, tb, 9)
            f, F = spectrum(t, th, pad=8)
            a1.semilogy(f, F / F[f > 0.3].max(), color=COL[n], lw=0.8, label=f"θ_c, n = {n}")
            t, rc = window(h, tb, 1)
            fr, Fr = spectrum(t, rc, pad=8)
            a2.semilogy(fr, Fr / Fr[fr > 0.3].max(), color=COL[n], lw=0.8, label=f"n = {n}")
            post = (h[:, 0] > tb + 10)
            pt = ", ".join(f"{x:.2f}" for x, _ in peaks(f, F, fmin=0.3, fmax=60, k=4, rel=3e-2))
            pr = ", ".join(f"{x:.2f}" for x, _ in peaks(fr, Fr, fmin=0.3, fmax=30, k=4, rel=3e-2))
            print(f"| {nu} | {n} | {tb:.3f} | {h[:, 1].max():.3e} | {h[post, 1].mean():.3e} | "
                  f"{h[-1, 9]:+.3f} | {pt} | {pr} |")
        a1.axvline(nu, color="C2", lw=1.5, alpha=0.6, label=f"ν_a = {nu} kHz")
        a1.set(xlim=(0, 70), ylim=(1e-4, 2), xlabel="frecuencia [kHz]", ylabel="|FFT| (norm.)",
               title=f"θ_c, ν_a = {nu} kHz (t_b+2 a t_b+15 ms)")
        a1.legend(fontsize=8, ncol=4)
        a2.axvline(nu, color="C2", lw=1.5, alpha=0.6)
        a2.set(xlim=(0, 30), ylim=(1e-4, 2), xlabel="frecuencia [kHz]", title=f"ρ_c, ν_a = {nu} kHz")
        a2.legend(fontsize=8)
        for j, n in enumerate(NS):
            r = load(d, nu, n)
            a = fig.add_subplot(gs[2 * k + 1, j])
            if r is None:
                continue
            h, tb = r
            m = (h[:, 0] > tb - 0.6) & (h[:, 0] < tb + 15)
            tt, yy = h[m, 0] - tb, h[m, 9]
            tu = np.linspace(tt[0], tt[-1], len(tt))
            yu = np.interp(tu, tt, yy)
            fs = 1.0 / (tu[1] - tu[0])
            nper = int(1.0 * fs)
            a.specgram(yu - yu.mean(), NFFT=nper, Fs=fs, noverlap=int(0.8 * nper),
                       xextent=(tt[0], tt[-1]), cmap="magma", scale="dB")
            a.axhline(nu, color="C2", lw=1, ls="--")
            a.set(ylim=(0, 70), xlabel="t − t_b [ms]", ylabel="kHz",
                  title=f"espectrograma θ_c, ν_a = {nu} kHz, n = {n}")
    fig.tight_layout()
    fig.savefig(out, dpi=105)


if __name__ == "__main__":
    main()
