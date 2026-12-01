# collapse — colapso de núcleo estelar en relatividad general

`pycollapse` simula el colapso de un núcleo estelar hasta el rebote y la propagación del choque,
en relatividad general con simetría esférica y sin transporte de neutrinos. Usa la formulación
de Romero et al. (1996, ApJ 462, 839): slicing polar, gauge radial (coordenadas de tipo
Schwarzschild) y métodos de captura de choques.

El código procede de la migración a Python de un programa en Fortran 77. El Fortran ya no forma
parte del repositorio, pero sigue en el historial de git (commit `e024f27`).

## Instalación

Necesita Python ≥ 3.9 con numpy y matplotlib. Para las EOS tabuladas hace falta además h5py, y
pytest para los tests.

```bash
pip install -r requirements.txt
```

Opcionalmente, para usar `pycollapse` desde cualquier directorio:

```bash
pip install -e .
```

Para la EOS tabulada LS180 (240 MB, desde stellarcollapse.org):

```bash
python scripts/get_eos_table.py
```

## Uso rápido

**Simulación de referencia básica:** politropo Γ = 4/3 con ρc = 10¹⁰ g/cm³, EOS híbrida y 400
celdas.

```bash
python run_collapse.py
```

**Perfil inicial realista** (`data/sn00000`) con la EOS de Lattimer & Swesty (K = 180 MeV),
desleptonización Ye(ρ) y presión de neutrinos:

```bash
python run_collapse.py --model sn00000 --eos ls180 --yeofrho --nu_pressure
```

**Figuras y animaciones:**

```bash
python scripts/plot_collapse.py collapse_out.npz figura
```

```bash
python scripts/animate_compare.py a.npz "A" b.npz "B" comparacion.gif [--table eostables/LS180_...h5]
```

**Tests:**

```bash
pytest
```

`python run_collapse.py --help` lista todas las opciones. La simulación termina
`--post_bounce_ms` después del rebote (20 ms por defecto) y guarda en un `.npz` la historia
(una fila por paso) y las instantáneas (cada `--snap_ms`).

### Tiempos de ejecución

Medidos en un núcleo de un Intel Xeon a 2,1 GHz con Python 3.13 y numpy 2.5 (un solo hilo). En un
portátil reciente deberían ser parecidos o algo menores.

| simulación | comando | pasos | tiempo |
|---|---|---|---|
| **referencia básica** (politropo, EOS híbrida, n = 400, hasta t_b + 20 ms) | `python run_collapse.py` | 8 650 | **18 s** |
| `sn00000` con EOS híbrida (n = 212) | `--model sn00000` | 2 650 | 4 s |
| `sn00000` con LS180 | `--model sn00000 --eos ls180` | 4 800 | 55 s |
| `sn00000` con LS180, Ye(ρ) y P_ν | `... --yeofrho --nu_pressure` | 4 550 | 57 s |
| tests | `pytest` | — | 3 s |

Con EOS híbrida cada paso cuesta ~2 ms. Con LS180, la EOS tabulada usa núcleos compilados con
Numba si está instalado (`pip install numba`, opcional; `PYCOLLAPSE_NO_NUMBA=1` lo desactiva).
Optimización del 2026-12-01, medida en el modelo `--model sn00000 --eos ls180 --yeofrho
--nu_pressure --axion 12` con salida idéntica: 207 s → 106 s en numpy (búsqueda binaria en T,
con2prim solo sobre celdas activas, sin evaluaciones duplicadas) → 47 s con la EOS en Numba →
**42 s** compilando también la conversión a primitivas. Los tiempos
de LS180 de la tabla anterior son de antes de esa optimización.

## Estructura

```
run_collapse.py          programa principal (envoltorio de pycollapse/run.py)
pycollapse/
  run.py                 línea de comandos, construcción del modelo, bucle y salida
  solver.py              clase Simulation: lado derecho, Runge-Kutta, CFL, diagnósticos
  hydro.py               conservadas <-> primitivas, reconstrucción, HLLC/HLLE, contornos
  metric.py              ligaduras de la métrica: m(r), X = (1-2m/r)^-1/2, lapso alpha
  grid.py                malla radial (uniforme, geométrica o leída) con 3 celdas fantasma
  initial.py             solver TOV, lectura de perfiles snNNNNN y de temperaturas
  deleptonization.py     Ye(rho) de Liebendörfer (2005) y presión de neutrinos atrapados
  axion.py               campo axiónico (Klein-Gordon no lineal) y su acoplamiento (rama axion-kg)
  units.py               unidades geométricas (G = c = 1, km) y conversiones a cgs
  eos/                   EOS: base.py (interfaz), hybrid.py (híbrida y politropo),
                         table.py (tablas HDF5 de stellarcollapse.org),
                         coldtable.py (EOS fría tabulada, p. ej. BSk26)
data/                    modelo inicial sn00000, temperaturas y progenitor (ver data/README.md);
                         data/axion/: EOS BSk26 y estrellas de S1 (workshop_fisica)
scripts/                 figuras, animaciones (animate_collapse, animate_compare, animate_axion)
                         y descarga de tablas
tests/                   pytest: piezas, estrella TOV y colapso corto
studies/                 estudio numérico, desleptonización y estudios del axión
                         (axion_ns_modes, axion_compare, axion_resolution)
docs/                    validación (docs/validation.md), figuras y animaciones
```

## Física y métodos

**Métrica.** ds² = −α² dt² + X² dr² + r² dΩ², con X = (1 − 2m/r)^(−1/2). En cada paso, m(r) y α
se obtienen integrando las ecuaciones de ligadura:

* dm/dr = 4π r² (τ + D)
* d ln α / dr = X² [m/r² + 4π r (p + S v)]

con α = 1/X en el borde exterior.

**Hidrodinámica.** Variables conservadas D = ρWX, S = ρhW²v, τ = ρhW² − p − D y D·Ye, con las
ecuaciones de Romero et al. (1996) en forma conservativa con fuentes. La discretización es de
volúmenes finitos:

* **Reconstrucción** de ρ, v, ε e Ye con MC (por defecto), van Leer, minmod o PPM.
* **Flujo** HLLC (Mignone & Bodo 2005; por defecto) o HLLE.
* **Integración temporal** Runge–Kutta SSP de 2.º orden con CFL 0,8 (RK1 y RK3 disponibles).
* **Geometría:** volúmenes exactos y término geométrico discretizado de modo que una presión
  uniforme no genera fuerzas espurias.
* **Conservadas → primitivas:** Newton en la presión, vectorizado.

**Ecuaciones de estado.**

* **Híbrida** (Janka et al. 1993; Dimmelmeier et al. 2002): politropo a trozos (Γ₁ = 1,31 bajo
  ρ_nuc = 2·10¹⁴ g/cm³, Γ₂ = 2,5 por encima) más una parte térmica con Γ_th = 1,5. El colapso se
  induce reduciendo Γ con K fijo. Admite una transición suave de Γ (`--smooth`).
* **Politropo / gas ideal.**
* **Tabulada** a temperatura finita, en el formato HDF5 de stellarcollapse.org (O'Connor & Ott
  2010). La inversión ε → T es vectorizada y exacta respecto al interpolador trilineal. La tabla
  de referencia es LS180 (Lattimer & Swesty 1991), la misma EOS que usaba el código Fortran.
  CompOSE no tiene LS180, solo versiones de LS220.

**Neutrinos.** No hay transporte. Opcionalmente:

* **Desleptonización Ye(ρ)** de Liebendörfer (2005), hasta el rebote (`--yeofrho`). Incluye el
  cambio de entropía de los neutrinos que escapan, que se puede desactivar con `--no_entropy`.
* **Presión de neutrinos atrapados** (`--nu_pressure`): gas de Fermi de ν_e por encima de
  2·10¹² g/cm³.

## Axión dinámico (rama `axion-kg`)

Campo axiónico con Klein-Gordon no lineal acoplado a la hidrodinámica y la métrica, con el modelo
del Paper I (Gómez-Bañón, Pnigouras & Pons, PRD 113, 023053). Está implementado en
`pycollapse/axion.py`, con la EOS BSk26 fría en `pycollapse/eos/coldtable.py` y sus datos en
`data/axion/`.

```bash
python run_collapse.py --axion 12                        # nu_a = 12 kHz, epsilon = 0,1
```

```bash
python run_collapse.py --axion 12 --axion_eps 0.01 --snap_ms 0.05 --out ax.npz
```

```bash
python scripts/animate_axion.py ax.gif ax.npz "12 kHz"
```

```bash
python -m studies.axion_compare fig.png a.npz:"A" b.npz:"B" [--abs] [--title T]
```

* **Activación del campo:** cuando el centro supera n_c, con una semilla aleatoria |θ| ≤ 10⁻³
  (`--theta_seed`, `--seed_at`, `--seed_radius`).
* **Integrador:** con axión se usa RK3 con CFL 0,6, porque RK2 es inestable para Klein-Gordon.
* **Malla para ν_a alto:** `--r_uniform` pone una malla uniforme en el núcleo.

Validación con los modos radiales de una estrella de neutrones: [docs/axion/validation_modes.md](docs/axion/validation_modes.md).
Colapsos, barridos en ε y ν_a y resolución: [docs/axion/collapse_first_runs.md](docs/axion/collapse_first_runs.md).
Malla y resolución con LS180: [docs/axion/grid_convergence.md](docs/axion/grid_convergence.md).
Barrido en ε con LS180: [docs/axion/ls180_eps_sweep.md](docs/axion/ls180_eps_sweep.md).

## Validación (resumen)

Detalles y figuras en [docs/validation.md](docs/validation.md) y
[studies/results/numerics_study.md](studies/results/numerics_study.md).

* **Estrella TOV** (Γ = 2, 1,4 M☉). Se mantiene estable y la masa bariónica se conserva a
  precisión de máquina. Las oscilaciones de ρc reproducen los modos radiales F, H1, H2 y H3 de
  Font et al. (2002) con un error ≲ 3 %.
* **Colapso con EOS híbrida.** Rebota a 47,9 ms; el choque se forma a ~10 km y sale.
* **LS180 desde `sn00000`.** La presión inicial coincide con la del código Fortran en un 1 % y la
  densidad de rebote es la misma (5,9·10¹⁴ g/cm³). El rebote llega 15 ms más tarde (149 frente a
  134 ms), lo que se explica por la extrema sensibilidad de la fase casi estática del colapso a la
  presión: −0,4 % de presión adelanta el rebote 14 ms.
* **Desleptonización y P_ν con LS180.** Ye central 0,278 en el rebote, núcleo interno menor y
  choque que se frena hacia los 180–220 km.

### Limitaciones conocidas

* **Ruido en el rebote.** Con MC o PPM, ρc oscila durante ~0,5 ms tras el rebote, sobre todo a
  alta resolución. Solo afecta al valor máximo de ρc; ρc estabilizada, el choque y los perfiles no
  dependen del método. Para medir ρc,max con precisión, usa `--limiter minmod`.
* **Zona de transición de fase de LS.** En LS180, ε(T) y p(T) no son monótonas en esa zona; la
  inversión ε → T es ambigua en ~0,1 % de los puntos, y p → T está mal condicionada en materia
  degenerada. Por eso `--recon press` no se recomienda con tablas.
* **P_ν en ρ_trap.** La presión de neutrinos se enciende de golpe en ρ_trap y genera un artefacto
  local (escalón de densidad y caída de entropía) en ese radio.

## Referencias

* Romero, Ibáñez, Martí & Miralles 1996, ApJ 462, 839 — formulación hidrodinámica en RG.
* Mignone & Bodo 2005, MNRAS 364, 126 — HLLC relativista.
* Colella & Woodward 1984, J. Comput. Phys. 54, 174 — PPM.
* Lattimer & Swesty 1991, Nucl. Phys. A 535, 331 — EOS LS.
* O'Connor & Ott 2010, CQG 27, 114103 — tablas de EOS y GR1D.
* Liebendörfer 2005, ApJ 633, 1042 — parametrización Ye(ρ).
* Janka, Zwerger & Mönchmeyer 1993, A&A 268, 360; Dimmelmeier, Font & Müller 2002, A&A 388, 917
  — EOS híbrida.
* Font et al. 2002, Phys. Rev. D 65, 084024 — frecuencias de la estrella TOV de prueba.
