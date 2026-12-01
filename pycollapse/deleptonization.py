"""Desleptonizacion parametrizada Ye(rho) de Liebendoerfer (2005, ApJ 633, 1042).

Sustituye al transporte de neutrinos durante el colapso:

  x(rho)  = max(-1, min(1, (2 log rho - log rho2 - log rho1) / (log rho2 - log rho1)))
  Ye(x)   = (Y1 + Y2)/2 + x (Y2 - Y1)/2 + Yc [1 - |x| + 4 |x| (|x| - 1/2)(|x| - 1)]

En cada paso, Ye solo puede bajar: dYe = min(0, Ye(rho) - Ye). Por debajo de la
densidad de atrapamiento, los neutrinos que escapan cambian la entropia:

  ds = -dYe (mu_nu - E_esc) / T      si mu_nu > E_esc y rho < rho_trap

con E_esc = 10 MeV. Se aplica hasta el rebote; despues Ye queda congelada.

Presion de neutrinos atrapados (opcional, nu_pressure=True): por encima de rho_trap
los nu_e se tratan como un gas de Fermi en equilibrio con potencial quimico mu_nu y
temperatura T,
    P_nu = (4 pi / 3) T^4 F_3(mu_nu / T) / (h c)^3,
y su gradiente entra como fuerza en las ecuaciones de momento y energia (ver
Simulation._rhs). Se mantiene tambien tras el rebote (los neutrinos siguen
atrapados en la protoestrella de neutrones); la energia de los neutrinos no se
anade a la del fluido.

Los parametros por defecto son los del ajuste a la simulacion G15 con LS180 que usa
GR1D (O'Connor & Ott 2010); dependen del progenitor y de la EOS.
"""
import numpy as np

from . import hydro, units

HC_MEV_FM = 1239.84198          # h c [MeV fm]
MEV_FM3_TO_CGS = 1.602176634e33  # MeV/fm^3 -> erg/cm^3


def fermi3(eta):
    """Integral de Fermi completa F_3(eta) = int_0^inf x^3 / (exp(x - eta) + 1) dx."""
    eta = np.asarray(eta, dtype=float)
    a = -np.abs(eta)
    # serie convergente para argumento negativo: 6 sum (-1)^(k+1) e^(k a) / k^4
    k = np.arange(1, 60)[:, None]
    neg = 6.0 * np.sum((-1.0)**(k + 1) * np.exp(k * a[None, ...]) / k**4, axis=0)
    pos = eta**4 / 4.0 + np.pi**2 * eta**2 / 2.0 + 7.0 * np.pi**4 / 60.0 - neg
    return np.where(eta < 0.0, neg, pos)


class YeOfRho:
    def __init__(self, rho1=3.0e7, rho2=2.0e13, ye1=0.5, ye2=0.278, yec=0.035,
                 rho_trap=2.0e12, e_esc=10.0, entropy=True, nu_pressure=False):
        self.lr1, self.lr2 = np.log10(rho1), np.log10(rho2)
        self.ye1, self.ye2, self.yec = ye1, ye2, yec
        self.rho_trap = rho_trap
        self.e_esc = e_esc
        self.entropy = entropy
        self.nu_pressure = nu_pressure
        self.active = True          # desleptonizacion (se apaga en el rebote)

    def neutrino_pressure(self, sim):
        """P_nu (unidades geometricas) en las celdas fisicas; 0 por debajo de rho_trap."""
        sl = sim.g.phys
        rho = sim.rho[sl]
        rho_cgs = units.rho_to_cgs(rho)
        trapped = rho_cgs > self.rho_trap
        p = np.zeros_like(rho)
        if trapped.any():
            T, _, munu = sim.eos.thermo(rho[trapped], sim.eps_internal()[sl][trapped],
                                        sim.ye[sl][trapped])
            p_mev = 4.0 * np.pi / 3.0 * T**4 * fermi3(munu / T) / HC_MEV_FM**3
            p[trapped] = p_mev * MEV_FM3_TO_CGS / units.PRESS_UNIT
        return p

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
        # con axion la EOS base trabaja con eps_int = eps - shift(theta)
        rho, v, eps, ye = sim.rho[sl], sim.v[sl], sim.eps_internal()[sl], sim.ye[sl]
        shift = sim.shift[sl] if sim.axion is not None else 0.0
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
        sim.U[:, sl] = hydro.prim2con(rho, v, eps_new + shift, ye_new, p_new, sim.X[sl])
        if sim.axion is not None:
            sim._update_aux(sim.U, sim.theta, sim.pi)
        else:
            sim._update_aux(sim.U)
        return float(-dye.min())
