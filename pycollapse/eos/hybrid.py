"""EOS hibrida (Janka, Zwerger & Moenchmeyer 1993; Dimmelmeier et al. 2002).

    P = P_cold(rho) + (Gamma_th - 1) rho (eps - eps_cold(rho))

con P_cold un politropo a trozos: Gamma_1 por debajo de rho_nuc y Gamma_2
por encima, continuo en presion y con eps_cold termodinamicamente consistente
(d eps_cold = P_cold / rho^2 d rho).
"""
import numpy as np

from .base import EOS
from .. import units


class HybridEOS(EOS):
    def __init__(self, K1_cgs=4.897e14, gamma1=1.31, gamma2=2.5, gamma_th=1.5,
                 rho_nuc_cgs=2.0e14, smooth=0.0):
        """smooth > 0: Gamma pasa de Gamma_1 a Gamma_2 de forma suave (logistica en ln rho
        de anchura `smooth`), en lugar del salto en rho_nuc. P_cold y eps_cold siguen siendo
        termodinamicamente consistentes (eps_cold se integra numericamente)."""
        self.g1, self.g2, self.gth = gamma1, gamma2, gamma_th
        self.K1 = units.K_from_cgs(K1_cgs, gamma1)
        self.rho_nuc = units.rho_from_cgs(rho_nuc_cgs)
        # continuidad de P_cold en rho_nuc
        self.K2 = self.K1 * self.rho_nuc**(gamma1 - gamma2)
        # continuidad de eps_cold en rho_nuc
        self.de = (self.K1 * self.rho_nuc**(gamma1 - 1.0)
                   * (1.0 / (gamma1 - 1.0) - 1.0 / (gamma2 - 1.0)))
        self.smooth = smooth
        if smooth > 0.0:
            # ln P_cold = ln K1 + G1 x + (G2 - G1) w softplus((x - x_n)/w),  x = ln rho
            # Gamma(x) = G1 + (G2 - G1) logistic((x - x_n)/w)
            self.xn = np.log(self.rho_nuc)
            x = np.linspace(np.log(self.rho_nuc) - 40.0, np.log(self.rho_nuc) + 8.0, 200001)
            lnp = self._lnp_smooth(x)
            f = np.exp(lnp - x)                   # P/rho; d eps = (P/rho) d ln rho
            e0 = self.K1 * np.exp(x[0] * (gamma1 - 1.0)) / (gamma1 - 1.0)
            self._x = x
            self._ec = e0 + np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(x))])

    def _lnp_smooth(self, x):
        z = (x - self.xn) / self.smooth
        softplus = np.where(z > 30, z, np.log1p(np.exp(np.minimum(z, 30))))
        # lejos por debajo: K1 rho^G1; lejos por encima: K1 rho_n^(G1-G2) rho^G2 = K2 rho^G2
        return np.log(self.K1) + self.g1 * x + (self.g2 - self.g1) * self.smooth * softplus

    def _cold(self, rho):
        if self.smooth > 0.0:
            x = np.log(rho)
            pc = np.exp(self._lnp_smooth(x))
            ec = np.interp(x, self._x, self._ec)
            g = self.g1 + (self.g2 - self.g1) / (1.0 + np.exp(-np.clip((x - self.xn) / self.smooth, -60, 60)))
            return pc, ec, g
        low = rho < self.rho_nuc
        g = np.where(low, self.g1, self.g2)
        K = np.where(low, self.K1, self.K2)
        pc = K * rho**g
        ec = pc / ((g - 1.0) * rho) + np.where(low, 0.0, self.de)
        return pc, ec, g

    def eps_cold(self, rho, ye=None):
        return self._cold(rho)[1]

    def eps_from_press(self, rho, p, ye=None):
        pc, ec, _ = self._cold(rho)
        # si p < p_cold no hay eps posible con eps_th >= 0: se toma eps_cold
        return ec + np.maximum(p - pc, 0.0) / ((self.gth - 1.0) * rho)

    def press_cs2(self, rho, eps, ye=None):
        pc, ec, g = self._cold(rho)
        eth = eps - ec
        p = pc + (self.gth - 1.0) * rho * eth
        dpdeps = (self.gth - 1.0) * rho
        dpdrho = g * pc / rho + (self.gth - 1.0) * (eth - pc / rho)
        h = 1.0 + eps + p / rho
        cs2 = (dpdrho + p / rho**2 * dpdeps) / h
        return p, np.clip(cs2, 0.0, 1.0)


class PolytropeEOS(EOS):
    """Gas ideal / politropo: P = (Gamma - 1) rho eps, con eps_cold = K rho^(G-1)/(G-1)."""

    def __init__(self, K, gamma):
        self.K, self.g = K, gamma

    def eps_cold(self, rho, ye=None):
        return self.K * rho**(self.g - 1.0) / (self.g - 1.0)

    def eps_from_press(self, rho, p, ye=None):
        return p / ((self.g - 1.0) * rho)

    def press_cs2(self, rho, eps, ye=None):
        p = (self.g - 1.0) * rho * eps
        h = 1.0 + eps + p / rho
        return p, self.g * p / (rho * h)
