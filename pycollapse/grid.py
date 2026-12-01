"""Malla radial de volumenes finitos con NG celdas fantasma a cada lado.

Indices: celdas fisicas i = NG ... NG+n-1. rf[i] es la interfaz izquierda de la
celda i y rf[i+1] la derecha (rf tiene ncell+1 elementos).
"""
import numpy as np

NG = 3          # 3 fantasmas: PPM necesita una plantilla de 5 celdas


class Grid:
    def __init__(self, r_faces):
        """r_faces: interfaces fisicas, empezando en 0."""
        rf_in = np.asarray(r_faces, dtype=float)
        assert rf_in[0] == 0.0
        n = len(rf_in) - 1
        dr = np.diff(rf_in)
        # fantasmas interiores: reflejo de las primeras celdas
        left = -rf_in[1:NG + 1][::-1]
        # fantasmas exteriores: extrapolacion con el mismo espaciado
        right = rf_in[-1] + np.cumsum(np.full(NG, dr[-1]))
        self.rf = np.concatenate([left, rf_in, right])
        self.n = n
        self.ncell = n + 2 * NG
        self.i0, self.i1 = NG, NG + n          # rango fisico [i0, i1)
        rl, rr = self.rf[:-1], self.rf[1:]
        self.dr = rr - rl
        # centro de la celda: punto medio de las interfaces (como en el original)
        self.r = 0.5 * (rl + rr)
        self.vol = (rr**3 - rl**3) / 3.0                  # volumen / 4pi
        self.darea = rr**2 - rl**2                        # para el termino geometrico
        self.phys = slice(self.i0, self.i1)

    @classmethod
    def uniform(cls, n, rmax):
        return cls(np.linspace(0.0, rmax, n + 1))

    @classmethod
    def geometric(cls, n, rmax, dr0):
        """dr crece en progresion geometrica de dr0 en el centro hasta cubrir rmax."""
        # resolvemos q tal que dr0 (q^n - 1)/(q - 1) = rmax por biseccion
        lo, hi = 1.0 + 1e-12, 2.0
        for _ in range(200):
            q = 0.5 * (lo + hi)
            if dr0 * (q**n - 1.0) / (q - 1.0) > rmax:
                hi = q
            else:
                lo = q
        dr = dr0 * q**np.arange(n)
        return cls(np.concatenate([[0.0], np.cumsum(dr)]))

    @classmethod
    def uniform_geometric(cls, r1, dr, rmax, n_out):
        """Celdas uniformes de tamano dr hasta r1 y despues n_out celdas en progresion
        geometrica (empezando en dr) hasta rmax."""
        n1 = int(round(r1 / dr))
        inner = np.linspace(0.0, n1 * dr, n1 + 1)
        L = rmax - inner[-1]
        lo, hi = 1.0 + 1e-12, 2.0
        for _ in range(200):
            q = 0.5 * (lo + hi)
            if dr * q * (q**n_out - 1.0) / (q - 1.0) > L:
                hi = q
            else:
                lo = q
        outer = inner[-1] + np.cumsum(dr * q**np.arange(1, n_out + 1))
        return cls(np.concatenate([inner, outer]))

