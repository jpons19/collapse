"""Pruebas rapidas de las piezas del codigo:  pytest tests/"""
import os

import numpy as np
import pytest

from pycollapse import hydro, units
from pycollapse.deleptonization import YeOfRho, fermi3
from pycollapse.eos import HybridEOS, PolytropeEOS
from pycollapse.grid import Grid
from pycollapse.run import EOS_TABLES, build, parser, run


try:
    import h5py  # noqa: F401
    HAVE_H5PY = True
except ImportError:
    HAVE_H5PY = False
needs_table = pytest.mark.skipif(not (HAVE_H5PY and os.path.exists(EOS_TABLES["ls180"])),
                                 reason="falta h5py o la tabla LS180 (scripts/get_eos_table.py)")


def _state(rho, v, eps, ye=0.4):
    return [np.array([rho]), np.array([v]), np.array([eps]), np.array([ye])]


def test_units():
    assert abs(units.MSUN_KM - 1.4767) < 1e-3
    assert abs(units.RHO_UNIT / 1.3466e18 - 1) < 1e-3
    assert abs(units.time_to_ms(299.792458) - 1.0) < 1e-9


@pytest.mark.parametrize("smooth", [0.0, 0.1])
def test_hybrid_eos_consistent(smooth):
    """d eps_cold / d ln rho = P_cold / rho (primera ley a T = 0)."""
    eos = HybridEOS(smooth=smooth)
    rho = np.logspace(8, 15.5, 40) / units.RHO_UNIT
    h = 1e-5
    de = (eos.eps_cold(rho * np.exp(h)) - eos.eps_cold(rho * np.exp(-h))) / (2 * h)
    pc = eos.press(rho, eos.eps_cold(rho))
    assert np.allclose(de, pc / rho, rtol=2e-3)
    eps = eos.eps_cold(rho) * 1.7
    assert np.allclose(eos.eps_from_press(rho, eos.press(rho, eps)), eps, rtol=1e-12)


def test_prim2con_roundtrip():
    eos = PolytropeEOS(1.0e-3, 5.0 / 3.0)        # eps_cold << eps: el suelo no actua
    rho, v, eps, ye = (np.array([1.0, 0.1, 5.0]), np.array([0.3, -0.6, 0.0]),
                       np.array([0.5, 2.0, 0.01]), np.array([0.4, 0.3, 0.5]))
    X = np.array([1.2, 1.0, 1.5])
    p, _ = eos.press_cs2(rho, eps)
    U = hydro.prim2con(rho, v, eps, ye, p, X)
    r2, v2, e2, y2, p2, _, nbad = hydro.con2prim(eos, U, X, p * 1.3)
    assert nbad == 0
    for a, b in ((rho, r2), (v, v2), (eps, e2), (ye, y2)):
        assert np.allclose(a, b, rtol=1e-9, atol=1e-12)


def test_hllc_consistency_and_contact():
    eos = PolytropeEOS(1.0, 5.0 / 3.0)
    X = np.array([1.2])
    A = _state(1.0, 0.3, 0.5)
    _, F, *_ = hydro._flux_state(eos, *A, X)
    assert np.allclose(hydro.hllc_flux(eos, A, A, X), F, atol=1e-14)
    # contacto estacionario: misma presion, v = 0, densidades distintas -> sin flujo de masa
    L, R = _state(1.0, 0.0, 0.6), _state(0.1, 0.0, 6.0)
    assert abs(hydro.hllc_flux(eos, L, R, X)[0, 0]) < 1e-14
    assert abs(hydro.hlle_flux(eos, L, R, X)[0, 0]) > 0.1


@pytest.mark.parametrize("limiter", ["minmod", "vanleer", "mc", "ppm"])
def test_reconstruction_second_order(limiter):
    """Error de reconstruccion lejos del centro: ~ dr^2 en un perfil suave."""
    errs = []
    for n in (200, 400):
        g = Grid.geometric(n, 100.0, 0.3 * 400 / n)
        f = lambda r: np.exp(-(r / 30.0)**2)
        L, R = hydro.reconstruct(g, f(np.abs(g.r)), limiter)
        rf = g.rf[g.i0:g.i1 + 1]
        m = (rf > 5) & (rf < 90)
        errs.append(np.max(np.abs(np.r_[L[m], R[m]] - np.r_[f(rf[m]), f(rf[m])])))
    assert errs[0] / errs[1] > 3.0


def test_fermi3():
    x = np.linspace(0, 400, 400001)
    for eta in (-3.0, 1.0, 20.0):
        num = np.trapezoid(x**3 / (np.exp(np.minimum(x - eta, 700)) + 1), x)
        assert abs(fermi3(np.array([eta]))[0] / num - 1) < 1e-8


def test_yeofrho_fit():
    d = YeOfRho()
    assert abs(d.ye_fit(np.array([1e6]))[0] - 0.5) < 1e-12        # rho < rho1
    assert abs(d.ye_fit(np.array([1e15]))[0] - 0.278) < 1e-12     # rho > rho2


def test_hybrid_collapse_bounces():
    """Colapso politropico con EOS hibrida a baja resolucion: rebote a ~48 ms."""
    args = parser().parse_args(["--n", "150", "--dr0", "0.8"])
    sim = build(args)
    hist, t_bounce, _ = run(sim, tend_ms=80.0, post_bounce_ms=1.0, quiet=True)
    assert t_bounce is not None and 46.5 < t_bounce < 49.5
    assert 3.0e14 < hist[:, 1].max() < 7.0e14
    assert abs(hist[-1, 5] / hist[0, 5] - 1.0) < 1e-6              # masa barionica


@needs_table
def test_table_inversion():
    from pycollapse.eos.table import TableEOS
    eos = TableEOS(EOS_TABLES["ls180"])
    rng = np.random.default_rng(0)
    rho = 10**rng.uniform(5, 14, 2000) / units.RHO_UNIT
    T = 10**rng.uniform(0.0, 1.5, 2000)        # 1-30 MeV: fuera de la zona no monotona
    ye = rng.uniform(0.1, 0.5, 2000)
    eps, p, _ = eos.from_temperature(rho, T, ye)
    # en la zona de transicion de fase de LS (rho ~ 1e13.5-1e14, Ye baja) eps(T) no es
    # monotona y la inversion es ambigua: ~0.1 % de los puntos
    bad_T = np.abs(eos.temperature(rho, eps, ye) / T - 1) > 1e-6
    bad_p = np.abs(eos.press(rho, eps, ye) / p - 1) > 1e-6
    assert bad_T.mean() < 5e-3 and bad_p.mean() < 5e-3


@needs_table
def test_table_numba_matches_numpy():
    from pycollapse.eos import _table_numba
    from pycollapse.eos.table import TableEOS
    if not _table_numba.AVAILABLE:
        pytest.skip("numba no instalado")
    eos = TableEOS(EOS_TABLES["ls180"])
    rng = np.random.default_rng(1)
    rho = 10**rng.uniform(4, 15.5, 3000) / units.RHO_UNIT
    ye = rng.uniform(0.05, 0.53, 3000)
    eps = eos.from_temperature(rho, 10**rng.uniform(-1.5, 2.2, 3000), ye)[0] * rng.uniform(0.5, 1.5, 3000)
    eos.use_numba = True
    a, ca = eos.press_cs2(rho, eps, ye), eos.eps_cold(rho, ye)
    eos.use_numba = False
    b, cb = eos.press_cs2(rho, eps, ye), eos.eps_cold(rho, ye)
    for x, y in ((a[0], b[0]), (a[1], b[1]), (ca, cb)):
        assert np.allclose(x, y, rtol=1e-10, atol=0)
