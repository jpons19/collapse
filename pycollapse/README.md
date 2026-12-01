# pycollapse

Migración a Python del código Fortran 77 de `src/`: colapso de un núcleo estelar en
relatividad general con simetría esférica, en slicing polar y gauge radial
(Romero et al. 1996), **sin transporte de neutrinos**.

## Estructura

| Módulo | Sustituye a | Contenido |
|---|---|---|
| `units.py` | constantes dispersas (`1.35e18`, `/300`, `/1.4765`) | Unidades G = c = 1, longitudes en km |
| `grid.py` | `grid.inc`, parte de `modin.f` | Malla radial (uniforme, geométrica o leída), celdas fantasma |
| `metric.py` | `metric.f` (`avint`) | Ligaduras de m(r), X y α |
| `hydro.py` | `fluxes.f`, `rlnlx.f`, `getvf.f`, `source.f`, `bounds.f` | Conversión primitivas↔conservadas, reconstrucción, HLLE, contornos |
| `solver.py` | `main.f`, `avance.f`, `courant.f` | Runge–Kutta SSP (RK2 por defecto, RK3 opcional), CFL, diagnósticos |
| `initial.py` | `modin.f` | Solver TOV y lectura de ficheros `snNNNNN` |
| `eos/` | `eos.f` + `lseos_v2.6.f` | Interfaz común; EOS híbrida y politropo (las tablas vendrán después) |

## Diferencias con el Fortran

* Flujo **HLLC** (Mignone & Bodo 2005; HLLE opcional) en lugar del Roe con autovectores; no
  necesita derivadas de la EOS.
* Se reconstruyen ρ, v, ε e Ye (limitador MC, van Leer o minmod) y la presión se evalúa con la
  EOS en las interfaces. Opcionalmente (`--recon press`) se reconstruye p y se obtiene ε(ρ, p, Ye)
  con la EOS.
* Runge–Kutta SSP de 2.º orden con CFL 0,8 por defecto (RK3 opcional), en lugar del predictor
  con flujos retrasados más 2 correctores.
* Volumen de celda exacto y término geométrico 2αp/(Xr) discretizado de forma que una
  presión uniforme no genere fuerzas espurias.
* Masa integrada de forma conservativa celda a celda; ln α con la regla del punto medio.
* Conversión a primitivas vectorizada (Newton en p, como `getvf.f`), con suelo ε ≥ ε_cold
  y atmósfera opcional.

## Uso

```bash
pip install -r requirements.txt
python -m tests.test_tov --n 200 --tend_ms 5          # prueba 2: estrella TOV
python run_collapse.py --model polytrope              # prueba 3: colapso con EOS híbrida
python run_collapse.py --model sn00000                # perfil inicial del Fortran
python plot_collapse.py collapse_out.npz figura
```

## Validación

**Estrella TOV** (Γ = 2, K = 100, ρc = 1,28·10⁻³ en unidades de M☉). M = 1,400 M☉,
M_b = 1,506 M☉, R = 14,15 km. Con 200 celdas de 0,1 km, durante 10 ms:

| Modo | Este código | Font et al. 2002 |
|---|---|---|
| F  | 1,40 kHz | 1,442 kHz |
| H1 | 4,00 kHz | 3,955 kHz |
| H2 | 5,90 kHz | 5,916 kHz |
| H3 | 7,70 kHz | 7,776 kHz |

La resolución en frecuencia es de 0,1 kHz. La masa bariónica se conserva a precisión de
máquina y ρc oscila en torno a ±0,5 %.

**Colapso con EOS híbrida** (K₁ = 4,897·10¹⁴ cgs, Γ₁ = 1,31, Γ₂ = 2,5, Γ_th = 1,5,
ρ_nuc = 2·10¹⁴ g/cm³). El colapso se induce reduciendo Γ con K fijo (ε inicial = ε_cold):

| Modelo inicial | t_rebote | ρc,max | CPU |
|---|---|---|---|
| Politropo Γ = 4/3, ρc = 10¹⁰ g/cm³ (1,42 M☉), 400 celdas, dr₀ = 0,3 km | 47,9 ms | 4,70·10¹⁴ g/cm³ | ~40 s |
| `sn00000` del Fortran (212 celdas) | 45,5 ms | 4,47·10¹⁴ g/cm³ | ~10 s |

La ejecución de referencia del Fortran con L&S y sin capturas rebota a ~134 ms. La
diferencia es esperable: la EOS híbrida con K₁(Ye = 0,5) y ε = ε_cold no reproduce la
presión de L&S del modelo, que tiene Ye ≈ 0,38–0,43. La comparación directa se hará con la
EOS tabulada.

![colapso](../docs/collapse_hybrid_polytrope.png)

## Desleptonización Ye(ρ) (Liebendörfer 2005)

`pycollapse/deleptonization.py` implementa la parametrización Ye(ρ) de Liebendörfer (2005, ApJ
633, 1042). Se activa con `--yeofrho` (solo con EOS tabulada) y funciona así:

* Se aplica tras cada paso hidrodinámico.
* Ye solo puede bajar.
* Por debajo de ρ_trap = 2·10¹² g/cm³, el escape de neutrinos cambia la entropía en
  ds = −δYe (μ_ν − 10 MeV)/T. Con `--no_entropy` la desleptonización es adiabática (ds = 0).
* Ye queda congelada después del rebote.
* `--nu_pressure` añade la presión de los neutrinos atrapados por encima de ρ_trap: un gas de
  Fermi de ν_e en equilibrio, P_ν = (4π/3) T⁴ F₃(μ_ν/T)/(hc)³, con μ_ν de la tabla. Su gradiente
  entra como fuerza, −(α/X) ∂P_ν/∂r, en el momento y su trabajo en la energía. Se mantiene
  después del rebote. La energía de los neutrinos no se añade a la del fluido.

Los parámetros son los del ajuste G15 que usa GR1D: ρ₁ = 3·10⁷ g/cm³, ρ₂ = 2·10¹³ g/cm³, Y₁ = 0,5,
Y₂ = 0,278, Y_c = 0,035.

Resultados con LS180 desde `sn00000` (`python -m studies.plot_yeofrho ...`,
`docs/ls180_yeofrho.png`):

| caso | t_b [ms] | ρc,max [g/cm³] | Ye_c | s_c [k_B] | R_choque(+10 ms) | R_choque(+30 ms) |
|---|---|---|---|---|---|---|
| sin desleptonización | 149,3 | 6,0·10¹⁴ | 0,383 | 1,0 | 285 km | 476 km |
| Ye(ρ) adiabática | 145,4 | 4,4·10¹⁴ | 0,278 | 1,05 | 113 km | 179 km |
| Ye(ρ) + entropía | 146,2 | 4,2·10¹⁴ | 0,278 | 1,4 | 121 km | 182 km |
| Ye(ρ) + entropía + P_ν | 147,1 | 4,8·10¹⁴ | 0,278 | 1,4 | 156 km | 216 km |

Con P_ν (`docs/ls180_yeofrho_pnu.png`):

* P_ν llega al 20 % de la presión del fluido antes del rebote (ρc ≈ 1,3·10¹⁴ g/cm³, materia muy
  blanda) y se queda en un ~5 % en el centro después del rebote, con μ_ν ≈ 165 MeV, T ≈ 14 MeV e
  Y_ν implícita ≈ 0,04.
* El rebote se retrasa ~1 ms y la región de Ye baja se extiende más (hasta ~0,72 M☉).
* El choque se forma más fuera (~1,03 M☉ frente a 0,95 M☉ a t_b + 1 ms) y llega más lejos (216 km
  a +30 ms).
* ρc tras el rebote sube un 8 % (3,78 frente a 3,49·10¹⁴ g/cm³), coherente con un núcleo interno
  más masivo.
* Que P_ν se encienda de golpe en ρ_trap introduce pequeñas oscilaciones en ρc(t) cuando el centro
  cruza esa densidad.

Con desleptonización, el núcleo interno es menor: el choque se forma en ~0,6–0,7 M☉ en lugar de
~0,75 M☉. El rebote es más suave y el choque se frena en ~150–180 km (sin neutrinos ni
fotodisociación en el balance, solo por la pérdida de energía al atravesar el manto).

El esquema de capturas del Fortran (`icaptures=1`) no cambia Ye antes del rebote (Ye_c = 0,383),
así que no sirve de referencia para la desleptonización.
