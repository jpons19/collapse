"""pycollapse: colapso de nucleo estelar en relatividad general (simetria esferica).

Formulacion de Romero et al. (1996): slicing polar, gauge radial y metodos de
captura de choques; sin transporte de neutrinos (desleptonizacion parametrizada
opcional). Procede de la migracion de un codigo Fortran 77, que sigue disponible
en el historial de git (commit e024f27).
"""
from . import deleptonization, eos, grid, hydro, initial, metric, solver, units

__all__ = ["deleptonization", "eos", "grid", "hydro", "initial", "metric", "solver", "units"]
