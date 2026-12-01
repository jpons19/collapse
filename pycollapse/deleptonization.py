"""Desleptonizacion parametrizada Ye(rho) de Liebendoerfer (2005, ApJ 633, 1042).

Sustituye al transporte de neutrinos durante el colapso:

  x(rho)  = max(-1, min(1, (2 log rho - log rho2 - log rho1) / (log rho2 - log rho1)))
  Ye(x)   = (Y1 + Y2)/2 + x (Y2 - Y1)/2 + Yc [1 - |x| + 4 |x| (|x| - 1/2)(|x| - 1)]

En cada paso, Ye solo puede bajar: dYe = min(0, Ye(rho) - Ye). Por debajo de la
densidad de atrapamiento, los neutrinos que escapan cambian la entropia:

  ds = -dYe (mu_nu - E_esc) / T      si mu_nu > E_esc y rho < rho_trap

con E_esc = 10 MeV. Se aplica hasta el rebote; despues Ye queda congelada.
No incluye la presion de los neutrinos atrapados (tambien en Liebendoerfer 2005).

Los parametros por defecto son los del ajuste a la simulacion G15 con LS180 que usa
GR1D (O'Connor & Ott 2010); dependen del progenitor y de la EOS.
"""
import numpy as np

from . import hydro, units


class YeOfRho:
    def __init__(self, rho1=3.0e7, rho2=2.0e13, ye1=0.5, ye2=0.278, yec=0.035,
                 rho_trap=2.0e12, e_esc=10.0, entropy=True):
        self.lr1, self.lr2 = np.log10(rho1), np.log10(rho2)
        self.ye1, self.ye2, self.yec = ye1, ye2, yec
        self.rho_trap = rho_trap
        self.e_esc = e_esc
        self.entropy = entropy
        self.active = True

    def ye_fit(self, rho_cgs):
        x = (2.0 * np.log10(rho_cgs) - self.lr2 - self.lr1) / (self.lr2 - self.lr1)
        x = np.clip(x, -1.0, 1.0)
        ax = np.abs(x)
        return (0.5 * (self.ye1 + self.ye2) + 0.5 * x * (self.ye2 - self.ye1)
                + self.yec * (1.0 - ax + 4.0 * ax * (ax - 0.5) * (ax - 1.0)))

    def apply(self, sim):
        """Paso de desleptonizacion (operator splitting) sobre las celdas fisicas."""
        if not self.active:
            return 0.0
        eos = sim.eos
        sl = sim.g.phys
        rho, v, eps, ye = sim.rho[sl], sim.v[sl], sim.eps[sl], sim.ye[sl]
        rho_cgs = units.rho_to_cgs(rho)
        dye = np.minimum(0.0, self.ye_fit(rho_cgs) - ye)
        if not np.any(dye < 0.0):
            return 0.0
        ye_new = ye + dye
        # el cambio de Ye se hace a entropia constante salvo el termino de neutrinos que
        # escapan (entropy=False lo anula: desleptonizacion adiabatica)
        T, s, munu = eos.thermo(rho, eps, ye)
        if self.entropy:
            ds = np.where((rho_cgs < self.rho_trap) & (munu > self.e_esc),
                          -dye * (munu - self.e_esc) / T, 0.0)
        else:
            ds = 0.0
        eps_new = np.where(dye < 0.0, eos.eps_from_entropy(rho, s + ds, ye_new), eps)
        p_new, _ = eos.press_cs2(rho, eps_new, ye_new)
        sim.U[:, sl] = hydro.prim2con(rho, v, eps_new, ye_new, p_new, sim.X[sl])
        sim._update_aux(sim.U)
        return float(-dye.min())
