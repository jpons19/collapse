"""EOS fria tabulada (n, eps, p) con una parte termica de gas ideal.

    p(rho, eps) = p_cold(n) + (Gamma_th - 1) rho (eps - eps_cold(n)),   n = rho / m_ref

La tabla (p. ej. data/axion/eos_bsk26.csv, BSk26 de S1 en workshop_fisica) da la densidad de
energia total e(n) (con la masa en reposo) y p(n) en MeV/fm^3. Se interpola linealmente en
(ln n, ln e) y (ln n, ln p); eps_cold = e / (m_ref n) - 1. Fuera de la tabla por abajo se
extrapola con el ultimo indice politropico.
"""
import numpy as np

from .base import EOS

# MeV/fm^3 -> km^-2 (G = c = 1), mismo factor que KGEO en S1
_E_SI, _G_SI, _C_SI = 1.602176634e-19, 6.67430e-11, 2.99792458e8
MEV_FM3_TO_GEO = _E_SI * 1e6 / 1e-45 * _G_SI / _C_SI**4 * 1e6       # = KGEO de S1 (1.3238e-6)
# m_ref: masa por barion para convertir n en densidad de masa en reposo (unidad de masa atomica)
M_REF_MEV = 931.494


class ColdTableEOS(EOS):
    def __init__(self, path, gamma_th=2.0, m_ref_mev=M_REF_MEV):
        d = np.loadtxt(path, delimiter=",", skiprows=1)
        n, e, p = d[:, 0], d[:, 1], d[:, 2]          # fm^-3, MeV/fm^3, MeV/fm^3
        keep = np.r_[True, np.diff(n) > 0]
        n, e, p = n[keep], e[keep], p[keep]
        self.gth = gamma_th
        self.m_ref = m_ref_mev
        # rho [km^-2] = m_ref n  (MeV/fm^3 -> km^-2)
        self.lnrho = np.log(m_ref_mev * n * MEV_FM3_TO_GEO)
        self.lne = np.log(e * MEV_FM3_TO_GEO)
        self.lnp = np.log(p * MEV_FM3_TO_GEO)
        self.dlnp = np.gradient(self.lnp, self.lnrho)      # Gamma_cold = dln p / dln rho
        self.dlne = np.gradient(self.lne, self.lnrho)
        self.n_fm3 = n
        self.rho_min = np.exp(self.lnrho[0])

    def n_of_rho(self, rho):
        """Densidad barionica [fm^-3] a partir de rho [km^-2]."""
        return rho / (self.m_ref * MEV_FM3_TO_GEO)

    def _cold(self, rho):
        lr = np.log(np.maximum(rho, 1e-300))
        x = np.clip(lr, self.lnrho[0], self.lnrho[-1])
        lp = np.interp(x, self.lnrho, self.lnp)
        le = np.interp(x, self.lnrho, self.lne)
        gp = np.interp(x, self.lnrho, self.dlnp)
        ge = np.interp(x, self.lnrho, self.dlne)
        below = lr < self.lnrho[0]
        # extrapolacion politropica por debajo de la tabla
        lp = np.where(below, lp + gp * (lr - x), lp)
        le = np.where(below, le + ge * (lr - x), le)
        pc, ec = np.exp(lp), np.exp(le)
        eps_c = ec / rho - 1.0
        dpc = gp * pc / rho                            # dp_cold / drho
        deps_c = (ge * ec / rho - ec / rho) / rho      # d eps_cold / drho
        return pc, eps_c, dpc, deps_c

    def eps_cold(self, rho, ye=None):
        return self._cold(rho)[1]

    def press_cs2(self, rho, eps, ye=None):
        pc, ec, dpc, dec = self._cold(rho)
        eth = np.maximum(eps - ec, 0.0)
        p = pc + (self.gth - 1.0) * rho * eth
        dpdrho = dpc + (self.gth - 1.0) * (eth - rho * dec)
        dpdeps = (self.gth - 1.0) * rho
        h = 1.0 + eps + p / rho
        cs2 = (dpdrho + p / rho**2 * dpdeps) / h
        return p, np.clip(cs2, 1e-10, 1.0)

    def pressure_to_rho(self, p):
        """rho [km^-2] de la rama fria a partir de p [km^-2] (para datos iniciales)."""
        return np.exp(np.interp(np.log(p), self.lnp, self.lnrho))
