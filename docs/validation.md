# Validación

Pruebas físicas del código. El estudio de opciones numéricas (limitadores, resolvedores de Riemann,
integradores, CFL y ruido en el rebote) está en
[studies/results/numerics_study.md](../studies/results/numerics_study.md).

## 1. Estrella TOV en equilibrio

Politropo Γ = 2, K = 100, ρc = 1,28·10⁻³ en unidades de M☉: es la estrella de prueba estándar de
1,4 M☉. Se evoluciona con EOS de gas ideal y atmósfera de 10⁻¹⁰ ρc.

```bash
python -m tests.test_tov --n 200 --tend_ms 10
```

* M = 1,400 M☉, M_b = 1,506 M☉ y R = 14,15 km, como los valores de referencia.
* La masa bariónica se conserva a precisión de máquina y ρc oscila ±0,2–0,5 % sin deriva.
* Las oscilaciones de ρc son los modos radiales de la estrella. Con 200 celdas de 0,1 km y 10 ms
  de evolución (resolución en frecuencia de 0,1 kHz):

| modo | pycollapse | Font et al. (2002) |
|---|---|---|
| F  | 1,40 kHz | 1,442 kHz |
| H1 | 4,00 kHz | 3,955 kHz |
| H2 | 5,90 kHz | 5,916 kHz |
| H3 | 7,70 kHz | 7,776 kHz |

## 2. Colapso con EOS híbrida

Politropo Γ = 4/3 con ρc = 10¹⁰ g/cm³ y K = 4,897·10¹⁴ cgs (1,42 M☉, R = 1541 km). Se evoluciona
con la EOS híbrida (Γ₁ = 1,31, Γ₂ = 2,5, Γ_th = 1,5, ρ_nuc = 2·10¹⁴ g/cm³). El colapso se induce
reduciendo Γ con K fijo: la energía inicial es ε_cold(ρ; Γ₁).

```bash
python run_collapse.py
```

* Colapso casi homólogo de ~48 ms y rebote a t_b = 47,9 ms.
* ρc se asienta en 3,57·10¹⁴ g/cm³. El máximo de ρc (5,4·10¹⁴ con n = 400, MC) es sensible al
  ruido central (ver el estudio numérico); con minmod converge a ≈ 4,8·10¹⁴.
* El choque se forma a ~10 km y, sin pérdidas, sale hasta ~500 km en 20 ms.
* El instante del rebote apenas depende del método: 47,6–48,0 ms con cualquier limitador,
  resolvedor, integrador o resolución.

Figuras: `collapse_hybrid_polytrope.png` (`scripts/plot_collapse.py`), `collapse_hybrid.gif`
(animación, `scripts/animate_collapse.py`) y
`collapse_mc_vs_ppm.gif` (MC frente a PPM).

## 3. LS180 desde el modelo `sn00000`: comparación con el código Fortran

Mismo modelo inicial y misma EOS (Lattimer & Swesty con K = 180 MeV) que la ejecución de
referencia del código Fortran original, sin capturas de neutrinos. La temperatura inicial se toma
de `data/rapid.dat`.

```bash
python run_collapse.py --model sn00000 --eos ls180
```

* **Presión inicial.** La de la tabla de stellarcollapse.org, evaluada con la T de `rapid.dat`,
  coincide con la del Fortran en un ~1 % en todo el perfil. Las energías difieren en un
  desplazamiento constante de −1,7·10⁻⁴ c² (≈ 0,16 MeV/barión), una diferencia de cero de energía.
* **Rebote.** Llega a ρc,max = 5,9·10¹⁴ g/cm³, igual que el Fortran, pero a t_b = 149,3 ms frente
  a 134,0 ms.
* **Origen del desfase.** Las curvas ρc(t) coinciden hasta ρc ≈ 2·10¹⁰ g/cm³ y se separan en la
  fase lenta, casi estática, entre 2 y 5·10¹⁰. A partir de 10¹¹ el colapso dinámico dura lo mismo
  en los dos códigos. Esa fase es extremadamente sensible a la presión: reducir T inicial un 1 %
  (presión central −0,4 %) adelanta el rebote 14 ms, mientras que cambiar de MC a minmod lo mueve
  0,3 ms. El 1 % de diferencia entre las dos implementaciones de LS180 explica el desfase.

## 4. Desleptonización Ye(ρ) y presión de neutrinos (LS180)

Parametrización de Liebendörfer (2005). Los parámetros son los del ajuste G15 usado en GR1D
(ρ₁ = 3·10⁷ g/cm³, ρ₂ = 2·10¹³ g/cm³, Y₁ = 0,5, Y₂ = 0,278, Y_c = 0,035), escritos de memoria y no
contrastados con la fuente; además dependen del progenitor y de la EOS.

```bash
python run_collapse.py --model sn00000 --eos ls180 --yeofrho [--no_entropy] [--nu_pressure] --post_bounce_ms 30
```

| caso | t_b [ms] | ρc,max [g/cm³] | Ye_c | s_c [k_B] | M choque (t_b+1 ms) | R choque +10 / +30 ms |
|---|---|---|---|---|---|---|
| sin desleptonización | 149,3 | 6,0·10¹⁴ | 0,383 | 1,0 | 1,15 M☉ | 285 / 476 km |
| Ye(ρ) adiabática (`--no_entropy`) | 145,4 | 4,4·10¹⁴ | 0,278 | 1,05 | 0,87 M☉ | 113 / 179 km |
| Ye(ρ) + entropía | 146,2 | 4,2·10¹⁴ | 0,278 | 1,4 | 0,95 M☉ | 121 / 182 km |
| Ye(ρ) + entropía + P_ν | 147,1 | 4,8·10¹⁴ | 0,278 | 1,4 | 1,03 M☉ | 156 / 216 km |

* **Ye(ρ).** La desleptonización deja el núcleo interno (Ye = 0,278 hasta ~0,45–0,55 M☉) más
  pequeño. El choque se forma más dentro, atraviesa más masa en caída y se frena hacia los
  180 km.
* **Término de entropía.** Calienta el centro (s_c de 1,05 a 1,4 k_B) pero apenas cambia la
  dinámica.
* **P_ν: peso.** Llega al 20 % de la presión del fluido justo antes del rebote (materia muy blanda
  a ~10¹⁴ g/cm³) y se queda en ~5 % en el centro después, con μ_ν ≈ 165 MeV, T ≈ 14 MeV e Y_ν
  implícita ≈ 0,04.
* **P_ν: efecto.** Retrasa el rebote ~1 ms, extiende la desleptonización (Ye baja hasta
  ~0,72 M☉) y agranda el núcleo interno: el choque se forma más fuera y llega más lejos, y ρc tras
  el rebote sube un 8 %.
* **Artefacto.** P_ν se enciende de golpe en ρ_trap = 2·10¹² g/cm³; en ese radio aparecen un
  escalón de densidad y una caída de entropía no físicos.
* **El Fortran no sirve de referencia.** Su esquema de capturas (`icaptures=1`) no cambia Ye
  antes del rebote, así que no se puede usar para comparar la desleptonización.

Figuras: `ls180_yeofrho.png`, `ls180_yeofrho_pnu.png` y `ls180_pnu_compare.gif`.

## 5. Tests automáticos

`pytest` (unos 3 s) comprueba:

* las unidades;
* la consistencia termodinámica de la EOS híbrida;
* la ida y vuelta entre conservadas y primitivas;
* HLLC (consistencia y contacto estacionario exacto);
* el orden de la reconstrucción con todos los limitadores;
* la integral de Fermi F₃ y el ajuste Ye(ρ);
* la estrella TOV (1 ms) y un colapso corto con su rebote;
* la inversión de la tabla LS180, si está descargada.
