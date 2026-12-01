"""Bucle de evolucion: sustituye a main.f + avance.f + courant.f + bounds.f.

Cada evaluacion del lado derecho hace:
    U -> m, X (ligadura de masa) -> primitivas (con2prim) -> contornos
      -> alpha (ligadura del lapso) -> reconstruccion -> HLLC/HLLE -> dU/dt
La integracion temporal es Runge-Kutta SSP de 3er orden (o 2o).
"""
import numpy as np

from . import hydro, metric, units

FOURPI = 4.0 * np.pi


class Simulation:
    def __init__(self, grid, eos, rho, v, eps, ye, *, limiter="mc", cfl=0.8,
                 outer_bc="reflect", rk_order=2, riemann="hllc", recon="eps", ppm_flatten=True, geom="center", r_central=0.0, deleptonization=None, rho_atm=None, atm_factor=1.01, t0=0.0):
        self.g, self.eos = grid, eos
        self.limiter, self.cfl, self.outer_bc = limiter, cfl, outer_bc
        self.rk_order = rk_order
        self.riemann = hydro.RIEMANN[riemann]
        # variables reconstruidas: 'eps' -> (rho, v, eps, Ye); 'press' -> (rho, v, p, Ye) y
        # eps(rho, p, Ye) con la EOS en cada interfaz
        assert recon in ("eps", "press")
        self.recon = recon
        self.ppm_flatten = ppm_flatten
        # termino geometrico 2 alpha p/(X r): 'center' usa p de la celda; 'recon' integra
        # el perfil de p reconstruido entre las caras
        assert geom in ("center", "recon")
        self.geom = geom
        self.deleptonization = deleptonization   # p. ej. YeOfRho(); None = Ye advectada sin mas
        self.pnu_ratio_c = 0.0       # P_nu / P en el centro (diagnostico)
        self.r_central = r_central   # km: minmod en las celdas con r < r_central
        self.recon_err = 0.0        # max |p(rho, eps(p))/p - 1| en las interfaces (maximo acumulado)
        self.recon_bad = 0          # interfaces con error > 1e-3 (acumulado)
        self.recon_total = 0
        self.t = t0
        self.step_count = 0
        n = grid.ncell
        self.rho_atm = rho_atm
        self.atm_factor = atm_factor   # celdas con rho < atm_factor*rho_atm -> atmosfera
        # primitivas iniciales en celdas fisicas -> conservadas consistentes
        self.rho, self.v, self.eps, self.ye = (np.zeros(n) for _ in range(4))
        sl = grid.phys
        self.rho[sl], self.v[sl], self.eps[sl], self.ye[sl] = rho, v, eps, ye
        hydro.apply_bc(grid, [self.rho, self.v, self.eps, self.ye], outer_bc)
        self.p, self.cs2 = eos.press_cs2(self.rho, self.eps, self.ye)
        # X depende de m, que depende de tau+D, que depende de X: iteramos
        X = np.ones(n)
        for _ in range(50):
            U = hydro.prim2con(self.rho, self.v, self.eps, self.ye, self.p, X)
            m, mf, Xn, Xf = metric.compute_mass(grid, U[0], U[2])
            if np.max(np.abs(Xn - X)) < 1e-14:
                break
            X = Xn
        self.U = hydro.prim2con(self.rho, self.v, self.eps, self.ye, self.p, Xn)
        self._update_aux(self.U)

    # ------------------------------------------------------------------
    def _update_aux(self, U):
        """Masa, X, primitivas, contornos y lapso a partir de U."""
        g, eos = self.g, self.eos
        sl = g.phys
        m, mf, X, Xf = metric.compute_mass(g, U[0], U[2])
        rho, v, eps, ye, p, cs2, nbad = hydro.con2prim(
            eos, U[:, sl], X[sl], self.p[sl])
        if self.rho_atm is not None:
            atm = rho < self.atm_factor * self.rho_atm
            if atm.any():
                rho[atm] = self.rho_atm
                v[atm] = 0.0
                eps[atm] = eos.eps_cold(rho[atm], ye[atm])
                p[atm], cs2[atm] = eos.press_cs2(rho[atm], eps[atm], ye[atm])
                Ua = hydro.prim2con(rho[atm], v[atm], eps[atm], ye[atm], p[atm], X[sl][atm])
                U[:, sl][:, atm] = Ua
        self.rho[sl], self.v[sl], self.eps[sl], self.ye[sl] = rho, v, eps, ye
        hydro.apply_bc(g, [self.rho, self.v, self.eps, self.ye], self.outer_bc)
        self.p, self.cs2 = eos.press_cs2(self.rho, self.eps, self.ye)
        S = np.zeros(g.ncell)
        S[sl] = U[1, sl]
        S[:g.i0] = -S[2 * g.i0 - 1:g.i0 - 1:-1]
        alpha, alphaf = metric.compute_lapse(g, m, mf, X, self.p, S, self.v)
        self.m, self.mf, self.X, self.Xf = m, mf, X, Xf
        self.alpha, self.alphaf = alpha, alphaf
        self.c2p_failures = nbad

    def _rhs(self, U):
        self._update_aux(U)
        g, eos = self.g, self.eos
        i0, i1 = g.i0, g.i1
        sl = g.phys
        third = self.p if self.recon == "press" else self.eps
        prims = [self.rho, self.v, third, self.ye]
        flat = None
        if self.limiter == "ppm" and self.ppm_flatten:
            flat = hydro.ppm_flattening(self.p, self.v)
        L, R = zip(*(hydro.reconstruct(g, q, self.limiter, flat, self.r_central) for q in prims))
        L, R = list(L), list(R)
        # cotas fisicas tras la reconstruccion
        for st in (L, R):
            st[1] = np.clip(st[1], -hydro.VMAX, hydro.VMAX)
            if self.recon == "press":
                pf = np.maximum(st[2], 1e-30)
                st[2] = eos.eps_from_press(st[0], pf, st[3])
                pchk = eos.press(st[0], st[2], st[3])
                err = np.abs(pchk / pf - 1.0)
                self.recon_err = max(self.recon_err, float(err.max()))
                self.recon_bad += int(np.sum(err > 1e-3))
                self.recon_total += err.size
            st[2] = np.maximum(st[2], eos.eps_cold(st[0], st[3]))
        faces = slice(i0, i1 + 1)
        Xf = self.Xf[faces]
        F = self.riemann(eos, L, R, Xf)
        area = self.alphaf[faces] * g.rf[faces]**2 / Xf
        AF = area * F                       # flujo integrado sobre la superficie / 4pi
        if self.outer_bc == "reflect":
            AF[0, -1] = AF[2, -1] = AF[3, -1] = 0.0   # sin flujo de masa/energia

        dU = np.zeros_like(U)
        dU[:, sl] = -(AF[:, 1:] - AF[:, :-1]) / g.vol[sl]

        r, a, X, m = g.r[sl], self.alpha[sl], self.X[sl], self.m[sl]
        rho, eps, p = self.rho[sl], self.eps[sl], self.p[sl]
        if self.geom == "recon":
            # termino geometrico integral(2 r p dr) con p lineal entre las presiones
            # reconstruidas en las caras de la celda (coherente con los flujos)
            pm = eos.press(R[0][:-1], R[2][:-1], R[3][:-1])   # cara izquierda de cada celda
            pp = eos.press(L[0][1:], L[2][1:], L[3][1:])      # cara derecha
            rl, rr = g.rf[i0:i1], g.rf[i0 + 1:i1 + 1]
            geo = (pm * (rr**2 - rl**2)
                   + (pp - pm) / (rr - rl) * (2.0 / 3.0 * (rr**3 - rl**3) - rl * (rr**2 - rl**2)))
        else:
            geo = p * g.darea[sl]
        dl = self.deleptonization
        if dl is not None and dl.nu_pressure:
            # fuerza de la presion de neutrinos atrapados: -(alpha/X) dP_nu/dr (y su trabajo)
            pnu = dl.neutrino_pressure(self)
            pf = np.empty(len(pnu) + 1)
            pf[1:-1] = 0.5 * (pnu[1:] + pnu[:-1])
            pf[0] = pnu[0]                  # simetria en r = 0
            pf[-1] = pnu[-1]
            grad = (pf[1:] - pf[:-1]) / g.dr[sl]
            dU[1, sl] -= a / X * grad
            dU[2, sl] -= a / X * self.v[sl] * grad
            self.pnu_ratio_c = pnu[0] / p[0]
        dU[1, sl] += (-rho * (1.0 + eps) * a * X * (8.0 * np.pi * r * p + m / r**2)
                      + a * X * m * p / r**2
                      + a / X * geo / g.vol[sl])
        return dU

    def compute_dt(self):
        g = self.g
        sl = g.phys
        v, cs = self.v[sl], np.sqrt(self.cs2[sl])
        lmax = np.maximum(np.abs((v - cs) / (1 - v * cs)), np.abs((v + cs) / (1 + v * cs)))
        speed = lmax * self.alpha[sl] / self.X[sl]          # dr/dt coordenada
        return self.cfl * np.min(g.dr[sl] / speed)

    def step(self, dt=None):
        if dt is None:
            dt = self.compute_dt()
        U0 = self.U
        if self.rk_order == 1:
            U = U0 + dt * self._rhs(U0)
        elif self.rk_order == 2:
            U1 = U0 + dt * self._rhs(U0)
            U = 0.5 * (U0 + U1 + dt * self._rhs(U1))
        else:
            U1 = U0 + dt * self._rhs(U0)
            U2 = 0.75 * U0 + 0.25 * (U1 + dt * self._rhs(U1))
            U = U0 / 3.0 + 2.0 / 3.0 * (U2 + dt * self._rhs(U2))
        self.U = U
        self._update_aux(U)
        if self.deleptonization is not None:
            self.deleptonization.apply(self)
        self.t += dt
        self.step_count += 1
        return dt

    # ------------------------------------------------------------------
    def diagnostics(self):
        g = self.g
        sl = g.phys
        return dict(
            t_ms=units.time_to_ms(self.t),
            rho_c=units.rho_to_cgs(self.rho[g.i0]),
            vmin=self.v[sl].min(), vmax=self.v[sl].max(),
            M_grav=units.mass_to_msun(self.mf[g.i1]),
            M_bar=units.mass_to_msun(FOURPI * np.sum(self.U[0, sl] * g.vol[sl])),
            alpha_c=self.alpha[g.i0],
        )

    def snapshot(self):
        g = self.g
        sl = g.phys
        return dict(t=self.t, r=g.r[sl].copy(), rf=g.rf[g.i0:g.i1 + 1].copy(),
                    rho=self.rho[sl].copy(), v=self.v[sl].copy(), eps=self.eps[sl].copy(),
                    ye=self.ye[sl].copy(), p=self.p[sl].copy(), m=self.m[sl].copy(),
                    alpha=self.alpha[sl].copy(), X=self.X[sl].copy(),
                    T=self._temperature(sl))

    def _temperature(self, sl):
        T = self.eos.temperature(self.rho[sl], self.eps[sl], self.ye[sl])
        return np.zeros(self.g.n) if T is None else np.asarray(T).copy()
