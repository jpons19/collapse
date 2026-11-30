"""Unidades geometricas (G = c = 1) con longitudes en km, como en el codigo Fortran.

Densidad, presion y densidad de energia se expresan en km^-2,
masas y tiempos en km.
"""

C_CGS = 2.99792458e10          # cm/s
G_CGS = 6.67430e-8             # cm^3 g^-1 s^-2
MSUN_CGS = 1.98847e33          # g
KM = 1.0e5                     # cm

RHO_UNIT = C_CGS**2 / G_CGS / KM**2      # g/cm^3 por km^-2   (~1.3466e18)
PRESS_UNIT = RHO_UNIT * C_CGS**2         # dyn/cm^2 por km^-2 (~1.2103e39)
EPS_UNIT = C_CGS**2                      # erg/g por unidad de eps
MSUN_KM = G_CGS * MSUN_CGS / C_CGS**2 / KM  # masa solar en km (~1.4767)
MS_PER_KM = KM / C_CGS * 1.0e3           # milisegundos por km (~3.336e-3)


def rho_to_cgs(rho):
    return rho * RHO_UNIT


def rho_from_cgs(rho_cgs):
    return rho_cgs / RHO_UNIT


def press_to_cgs(p):
    return p * PRESS_UNIT


def time_to_ms(t):
    return t * MS_PER_KM


def mass_to_msun(m):
    return m / MSUN_KM


def K_from_cgs(K_cgs, gamma):
    """Convierte la constante politropica P = K rho^Gamma de cgs a geometricas (km)."""
    return K_cgs * RHO_UNIT**(gamma - 1.0) / C_CGS**2
