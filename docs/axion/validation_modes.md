# Axión dinámico: validación con los modos radiales de una estrella de neutrones

Rama `axion-kg`. Ecuación de Klein-Gordon no lineal del condensado axiónico acoplada a la
hidrodinámica y a la métrica (`pycollapse/axion.py`), con el modelo del Paper I (Gómez-Bañón,
Pnigouras & Pons, PRD 113, 023053; arXiv:2510.16245): β = 0,88, σ_N = 50 MeV, ε = 0,1 y ν_a en kHz.

## Prueba

Estrella BSk26 con p_c = 100 MeV/fm³, tomada de las tablas de S1 (`workshop_fisica/axion_ns`,
commit 5bef81d; copiadas en `data/axion/`). Hay dos casos: sin axión y con ν_a = 6 kHz y su
condensado de equilibrio (θ_c = 3,131).

* **Perturbación:** v = 10⁻³ r/R dentro de la estrella.
* **Evolución:** 10 ms, totalmente no lineal (hidrodinámica + Klein-Gordon + métrica).
* **Frecuencias:** FFT de ρ_c(t) y θ_c(t).
* **Malla:** uniforme de 0,1 km dentro y geométrica fuera hasta r_end(S1) + 150 km, con una
  esponja que absorbe el campo en los últimos 150 km.
* **Integrador:** RK3 con CFL 0,6 (RK2 es inestable para el Laplaciano centrado de Klein-Gordon).
* **Fluido:** MC + HLLC.

```bash
python -m studies.axion_ns_modes --star noaxion --tend_ms 10 --out ns_noaxion.npz   # ~1,5 min
python -m studies.axion_ns_modes --star nua6    --tend_ms 10 --out ns_nua6.npz      # ~3 min
```

## Resultados (frecuencias en kHz)

| caso | modo | pycollapse (no lineal) | N4 (lineal) | Paper I |
|---|---|---|---|---|
| sin axión | F  | **3,095** | 3,094 | 3,10 |
| | H1 | **7,297** | 7,279 | 7,27 |
| | H2 | 10,18 (pico débil) | 10,22 | 10,22 |
| ν_a = 6 kHz | F  | **3,451** | 3,449 | 3,47 |
| | H1 | **8,101** | 8,115 | 8,11 |
| | H2 | 11,56 (pico débil) | 11,67 | 11,66 |

* **El modo F con axión** sale a 3,451 kHz, lo que da N4 con el acoplamiento completo. Con δθ
  apagado (fondo con axión pero campo congelado), N4 da 3,674 kHz. La evolución no lineal
  reproduce, por tanto, el efecto dinámico del campo sobre el modo fluido (−6 %), no solo el del
  fondo.
* **Precisión:** F y H1 coinciden con N4 a ≤ 0,25 %. H2 es un pico débil con la perturbación
  usada (0,4–0,9 %).
* **Conservación:** la masa gravitatoria se conserva a 10⁻⁶ (1,535888 y 1,479602 M☉).
* **Lóbulos laterales:** los picos a F ± 0,24 kHz son lóbulos de la ventana de Hann (10 ms), no
  modos.
* **Pico ancho en θ_c a ~5,8 kHz** (justo por debajo de ν_a). Está en la región de la escalera
  de átomo gravitatorio (n = 2 a 5,944 kHz y los niveles superiores acumulándose hacia 6 kHz;
  extrapolando con Rydberg-Ritz, n = 1 ≈ 5,74 kHz). En 10 ms no se resuelve: hace falta una
  evolución más larga y excitar el campo directamente.
* **Amortiguamiento de H1** (Im ν ≈ −3,6 Hz en N4, τ ≈ 44 ms) no se mide aún: requiere
  evoluciones de ≳ 100 ms.

Figura: `ns_modes_validation.png`.

## Problemas encontrados y corregidos

* **HLLC en la atmósfera:** división por cero cuando λ* = s (abanico degenerado). Ese caso usa
  ahora el estado del propio lado.
* **Primera integración del campo en `solver.py`:** la rama con axión devolvía dU antes de sumar
  la gravedad y el término geométrico, así que la celda central se aceleraba a 0,2c en un paso.
  Se diagnosticó por eliminación: Klein-Gordon sobre el fondo congelado era estable, con el
  fluido congelado también, y con θ congelado no.

## Convergencia y evolución larga (estado a 2026-12-01; **aparcado**)

Atmósfera 10⁻⁹ ρ_c con umbral ×100 (`--atm 1e-9 --atm_factor 100`), 10 ms (frecuencias en kHz):

| caso | dr = 0,2 | dr = 0,1 | dr = 0,05 km | N4 |
|---|---|---|---|---|
| sin axión, F | 3,0929 | 3,0929 | 3,0947 | 3,094 |
| sin axión, H1 | 7,179 | 7,302 | 7,276 | 7,279 |
| ν_a = 6, F | 3,438 | 3,451 | 3,453 | 3,449 |
| ν_a = 6, H1 | — | 8,109 | 8,073 | 8,115 |

**Validado:** el modo F con y sin axión, convergido a ≲ 0,1 %, y H1 sin axión.

**Problemas abiertos.** Se aparcan por decisión del 2026-12-01: son los típicos de las evoluciones
casi estacionarias, más difíciles que el colapso dinámico, que es el objetivo.

1. **H1 con axión** no converge (se aleja de N4 al refinar). En 100 ms (`--piamp 1e-3`), su
   amplitud crece ×4,8 durante 30 ms y cae ~100 veces hacia los 50 ms. No es el amortiguamiento
   radiativo de N4 (τ ≈ 44 ms), sino un intercambio de energía sin identificar.
2. **Pico de θ_c a 5,80 kHz**, bien resuelto en 100 ms, por debajo de ν_a, así que sería un
   estado ligado. No coincide con la escalera de N4 (n = 2–6 entre 5,944 y 5,994 kHz). Podría ser
   n = 1, para el que N4 no da valor (Rydberg-Ritz extrapolado: ~5,74 kHz). Falta contrastarlo con
   N4.
3. **Superficie estelar violenta** (0,2–0,4c en ρ < 10⁻⁷ ρ_c), también sin axión. Con axión y
   dr = 0,2 rompía la evolución; se resolvió con la atmósfera más gruesa y tratando como atmósfera
   las celdas con conversión fallida. Aun así, con axión es más agitada (0,72c frente a 0,05c sin
   axión a dr = 0,2), probablemente por el gradiente de θ en la superficie.
4. **Conservación.** M_b varía ~5·10⁻⁵ en 10 ms con la atmósfera nueva. En 100 ms, M_grav baja
   2,9·10⁻⁴ M☉, por radiación absorbida en la esponja y por la atmósfera, sin separar.
