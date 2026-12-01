"""Campo axionico dinamico (Klein-Gordon no lineal) acoplado a la hidrodinamica y la metrica.

Modelo (Gomez-Banon, Pnigouras & Pons, PRD 113, 023053 = Paper I; S1 de workshop_fisica/axion_ns):
    theta = a / f_a
    V(theta)      = E0 [1 - g(theta)],          g = sqrt(1 - beta sin^2(theta/2))
    m*(theta)     = m_N - sigma_N [1 - g(theta)]
    e(n, theta)   = e0(n) + n (m* - m_N)         (la presion p0(n) no depende de theta)
    E0 = eps m_pi^2 f_pi^2,  n_c = E0 / sigma_N,  x = n / n_c,  f_a^2 = beta E0 / (4 m_a^2)

Variables del campo (metrica ds^2 = alpha^2 dt^2 - X^2 dr^2 - r^2 dOmega^2, slicing polar):
    theta,   Pi = (X / alpha) d_t theta,   Psi = d_r theta
    d_t theta = alpha Pi / X
    d_t Pi    = (1/r^2) d_r (r^2 alpha Psi / X) - alpha X (4 m_a^2 / beta) (x - 1) g'(theta)

Energia y presion radial del campo (entran en m(r) y en alpha):
    e_a = (f_a^2 / 2) (Pi^2 + Psi^2) / X^2 + V,     p_a = (f_a^2 / 2) (Pi^2 + Psi^2) / X^2 - V

Acoplamiento con el fluido (nabla_mu T^mu_nu(fluido) = Q_nu, Q_nu = n (dm*/dtheta) d_nu theta):
    ecuacion de S:   - (alpha / X) Q_r,   Q_r = E0 x g'(theta) Psi
    ecuacion de tau: + Q_t,               Q_t = E0 x g'(theta) alpha Pi / X
y la energia especifica del fluido incluye eps_shift(theta) = (m* - m_N) / m_ref.
"""
import numpy as np

from .eos.coldtable import M_REF_MEV, MEV_FM3_TO_GEO

HBARC = 197.3269804                       # MeV fm
C_KMS = 299792.458


class AxionModel:
    """Parametros y funciones del modelo (unidades geometricas, km)."""

    def __init__(self, nu_a_khz, beta=0.88, sigma_n_mev=50.0, eps=0.1, m_pi=134.98, f_pi=92.1,
                 m_ref_mev=M_REF_MEV):
        self.nu_a = nu_a_khz
        self.beta = beta
        self.sigma_n = sigma_n_mev
        self.E0_mev = eps * (m_pi * f_pi)**2 / HBARC**3            # MeV/fm^3
        self.E0 = self.E0_mev * MEV_FM3_TO_GEO                       # km^-2
        self.n_c = self.E0_mev / sigma_n_mev                         # fm^-3
        self.m_a = 2.0 * np.pi * nu_a_khz * 1e3 / C_KMS              # km^-1
        self.fa2 = beta * self.E0 / (4.0 * self.m_a**2)              # km^0 (G = c = 1)
        self.m_ref = m_ref_mev
        # rho (km^-2) correspondiente a n_c
        self.rho_c = m_ref_mev * self.n_c * MEV_FM3_TO_GEO

    def g(self, t):
        return np.sqrt(1.0 - self.beta * np.sin(t / 2.0)**2)

    def g1(self, t):
        return -self.beta * np.sin(t) / (4.0 * self.g(t))

    def V(self, t):
        return self.E0 * (1.0 - self.g(t))

    def x(self, rho):
        return rho / self.rho_c

    def eps_shift(self, t):
        """(m* - m_N) / m_ref: desplazamiento de la energia especifica del fluido."""
        return -self.sigma_n / self.m_ref * (1.0 - self.g(t))


class ShiftedEOS:
    """EOS del fluido con la energia de interaccion: eps_total = eps_int + shift(theta).

    La presion solo depende de (rho, eps_int); c_s^2 se reescala con la entalpia total.
    """

    def __init__(self, base, shift):
        self.base, self.shift = base, shift
        self.uses_ye = base.uses_ye

    def press_cs2(self, rho, eps, ye=None):
        ei = eps - self.shift
        p, cs2 = self.base.press_cs2(rho, ei, ye)
        h_int = 1.0 + ei + p / rho
        h = 1.0 + eps + p / rho
        return p, cs2 * h_int / h

    def press(self, rho, eps, ye=None):
        return self.press_cs2(rho, eps, ye)[0]

    def subset(self, idx):
        return ShiftedEOS(self.base, self.shift[idx] if np.ndim(self.shift) else self.shift)

    def con2prim_fast(self, U, X, p_guess, tol, maxit, vmax):
        fast = getattr(self.base, "con2prim_fast", None)
        return fast(U, X, p_guess, tol, maxit, vmax, self.shift) if fast else None

    def doubled(self):
        return ShiftedEOS(self.base, np.concatenate([self.shift, self.shift])
                          if np.ndim(self.shift) else self.shift)

    def eps_cold(self, rho, ye=None):
        return self.base.eps_cold(rho, ye) + self.shift

    def temperature(self, rho, eps, ye=None):
        return None


class AxionField:
    """Estado (theta, Pi) en las celdas de la malla (con fantasmas) y su lado derecho."""

    def __init__(self, model, grid, theta, pi=None, sponge=None):
        """theta, pi: arrays sobre las celdas fisicas. sponge = (r_start, r_end, sigma_max) en km."""
        self.model, self.g = model, grid
        n = grid.ncell
        self.theta = np.zeros(n)
        self.pi = np.zeros(n)
        self.theta[grid.phys] = theta
        if pi is not None:
            self.pi[grid.phys] = pi
        self.sigma = np.zeros(n)
        if sponge is not None:
            r0, r1, smax = sponge
            s = np.clip((grid.r - r0) / (r1 - r0), 0.0, 1.0)
            self.sigma = smax * s**2
        self.apply_bc(self.theta, self.pi)

    def apply_bc(self, theta, pi):
        """Centro: theta y Pi pares. Exterior: gradiente nulo (la esponja absorbe antes)."""
        g = self.g
        i0, i1 = g.i0, g.i1
        for k in range(i0):
            theta[i0 - 1 - k] = theta[i0 + k]
            pi[i0 - 1 - k] = pi[i0 + k]
        theta[i1:] = theta[i1 - 1]
        pi[i1:] = pi[i1 - 1]

    def psi_faces(self, theta):
        """d_r theta en las interfaces j = i0 .. i1 (diferencias entre centros vecinos)."""
        g = self.g
        j = np.arange(g.i0, g.i1 + 1)
        return (theta[j] - theta[j - 1]) / (g.r[j] - g.r[j - 1])

    def psi_cells(self, theta):
        """d_r theta en los centros fisicos (media de las caras)."""
        pf = self.psi_faces(theta)
        return 0.5 * (pf[1:] + pf[:-1])

    def theta_faces(self, theta):
        g = self.g
        j = np.arange(g.i0, g.i1 + 1)
        return 0.5 * (theta[j] + theta[j - 1])

    def energy_pressure(self, theta, pi, X):
        """(e_a, p_a) en las celdas fisicas."""
        sl = self.g.phys
        m = self.model
        kin = 0.5 * m.fa2 * (pi[sl]**2 + self.psi_cells(theta)**2) / X[sl]**2
        V = m.V(theta[sl])
        return kin + V, kin - V

    def rhs(self, theta, pi, alpha, X, alphaf, Xf, rho):
        """(d_t theta, d_t Pi) en las celdas fisicas."""
        g, m = self.g, self.model
        sl = g.phys
        i0, i1 = g.i0, g.i1
        a, Xc = alpha[sl], X[sl]
        dtheta = a * pi[sl] / Xc
        rf = g.rf[i0:i1 + 1]
        flux = rf**2 * alphaf[i0:i1 + 1] * self.psi_faces(theta) / Xf[i0:i1 + 1]
        lap = 3.0 * (flux[1:] - flux[:-1]) / (rf[1:]**3 - rf[:-1]**3)
        src = 4.0 * m.m_a**2 / m.beta * (m.x(rho[sl]) - 1.0) * m.g1(theta[sl])
        dpi = lap - a * Xc * src - self.sigma[sl] * pi[sl]      # esponja: amortigua Pi
        return dtheta, dpi

    def fluid_sources(self, theta, pi, alpha, X, rho):
        """(fuente de S, fuente de tau) en las celdas fisicas."""
        g, m = self.g, self.model
        sl = g.phys
        a, Xc = alpha[sl], X[sl]
        q = m.E0 * m.x(rho[sl]) * m.g1(theta[sl])        # n dm*/dtheta
        return -a / Xc * q * self.psi_cells(theta), q * a * pi[sl] / Xc


def random_seed(grid, amp, radius, rng, smooth_cells=3, dr_ref=0.3):
    """Semilla aleatoria de theta en las celdas fisicas, independiente de la resolucion.

    Ruido uniforme en [-1, 1] sobre una rejilla de referencia fija (paso dr_ref km), suavizado
    con una media movil de `smooth_cells` puntos, limitado a r < radius con el factor
    exp(-(r/radius)^4), normalizado a amplitud maxima `amp` e interpolado a la malla.
    """
    r_ref = np.arange(0.0, 3.0 * radius + dr_ref, dr_ref) + 0.5 * dr_ref
    u = rng.uniform(-1.0, 1.0, r_ref.size)
    if smooth_cells > 1:
        u = np.convolve(u, np.ones(smooth_cells) / smooth_cells, mode="same")
    u *= np.exp(-(r_ref / radius)**4)
    if amp == 0.0:
        return np.zeros(grid.n)
    u = amp * u / np.abs(u).max()
    return np.interp(grid.r[grid.phys], r_ref, u, right=0.0)


def load_s1_star(path, eos, model, grid, rho_atm):
    """Datos iniciales desde una tabla star_*.csv de S1 (r, ln p, m, Phi, theta, theta').

    Devuelve (rho, eps_total, theta) en las celdas fisicas de `grid`. Fuera del fluido
    (ln p = -inf) se pone atmosfera.
    """
    d = np.genfromtxt(path, delimiter=",", names=True)
    r_t, lnp = d["r_km"], d["ln_p"]
    r = grid.r[grid.phys]
    inside_t = np.isfinite(lnp)
    R = r_t[inside_t][-1]
    p = np.exp(np.interp(r, r_t[inside_t], lnp[inside_t]))
    inside = r < R
    rho = np.where(inside, eos.pressure_to_rho(p), rho_atm)
    theta = np.interp(r, r_t, d["theta"]) if model is not None else np.zeros_like(r)
    shift = model.eps_shift(theta) if model is not None else 0.0
    eps = eos.eps_cold(rho) + shift
    return rho, eps, theta, R
