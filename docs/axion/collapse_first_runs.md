# Primeros colapsos con axión dinámico (EOS híbrida)

```bash
python run_collapse.py --axion 6  --post_bounce_ms 15 --snap_ms 0.05 --out ax6.npz    # ~100 s
python run_collapse.py --axion 12 --post_bounce_ms 15 --snap_ms 0.05 --out ax12.npz   # ~95 s
python scripts/animate_axion.py docs/axion/collapse_axion_6_12kHz.gif ax6.npz "6 kHz" ax12.npz "12 kHz"
```

## Configuración

* **Modelo de colapso:** politropo Γ = 4/3 con ρ_c = 10¹⁰ g/cm³ y EOS híbrida (Γ₁ = 1,31,
  Γ₂ = 2,5); 400 celdas con dr₀ = 0,3 km.
* **Modelo del axión:** el del Paper I. El umbral es n_c = 0,040 fm⁻³, es decir,
  ρ_c = 6,7·10¹³ g/cm³.
* **Activación del campo:** cuando el centro supera n_c (t_b − 0,52 ms), con una semilla
  aleatoria |θ| ≤ 10⁻³ suavizada y limitada a r < 30 km.
* **Numérica:** RK3 con CFL 0,6, y una esponja para el campo desde el 60 % del radio de la malla.

## Resultados

| | ν_a = 6 kHz | ν_a = 12 kHz | sin axión |
|---|---|---|---|
| t_b | 47,97 ms | 47,92 ms | 47,97 ms |
| ρ_c,max | 5,3·10¹⁴ | **7,2·10¹⁴** | 5,4·10¹⁴ g/cm³ |
| ρ_c a t_b + 15 ms | 3,58·10¹⁴ | **4,71·10¹⁴** | 3,57·10¹⁴ g/cm³ |
| θ_c a t_b + 15 ms | oscila (|θ_c| ≲ 0,5, decreciendo) | **π (condensado)** | — |
| E_axión máx / final | 4,9·10⁻³ / 7·10⁻⁵ M☉ | 9,8·10⁻³ / 7,0·10⁻³ M☉ | — |

* **ν_a = 12 kHz.** El condensado crece de forma taquiónica (de 10⁻³ a π en ~0,1 ms) y se forma
  antes del rebote. Después se mantiene en θ ≈ π dentro de la región supercrítica (r ≲ 9 km).
  La protoestrella queda un 32 % más densa en el centro, y el campo almacena ~7·10⁻³ M☉
  (~10⁵² erg). M_grav baja 1,5·10⁻³ M☉, probablemente por radiación axiónica absorbida en la
  esponja.
* **ν_a = 6 kHz.** El campo crece en el rebote hasta |θ| ≈ 2,2, pero no forma un condensado
  estable. Hacia t_b + 1,7 ms cae, y desde entonces oscila en torno a θ ≈ 0 con amplitud
  decreciente, mientras radia su energía. La interpretación (aún sin comprobar) es que la región
  supercrítica de esta protoestrella (R ≈ 9,5 km, x_c ≈ 5,4) está en el límite para sostener el
  condensado. El gradiente cuesta ~(π/R)² ≈ 0,11 km⁻², más que la ganancia taquiónica
  m_a²(x − 1) ≈ 0,07 km⁻². Solo en el pico del rebote la región es lo bastante profunda.
* **Estabilidad.** Ninguna de las dos ejecuciones tuvo fallos de la conversión a primitivas ni
  inestabilidades.

## Pendiente

* Comprobar el criterio de formación del condensado, por ejemplo con el problema lineal de
  autovalores de θ sobre la protoestrella ya asentada, en función de ν_a.
* **Ruido en ρ_c con ν_a = 12 kHz:** oscilaciones de ~±0,3·10¹⁴ g/cm³ tras el rebote. Pueden ser
  la oscilación acoplada fluido–campo o un efecto numérico; falta convergencia en resolución.
* **Semilla:** dependencia de la amplitud y de su forma.
* **Física:** colapso con LS180, Ye(ρ) y P_ν.

## Espectros tras el rebote (FFT de t_b + 2 a t_b + 15 ms)

Las series son θ_c(t) y ρ_c(t), muestreadas en cada paso (Nyquist ~700 kHz). Figura:
`collapse_axion_spectra.png`.

**ν_a = 6 kHz** (θ oscila en torno a 0):
* **θ_c:** un único modo dominante a **2,348 kHz**, muy por debajo de ν_a. Es el campo ligado en
  el pozo supercrítico de la protoestrella: en x > 1 la masa efectiva al cuadrado es negativa,
  pero el estado sigue siendo estable.
* **ρ_c:** responde a **4,685 kHz = 2 × 2,348**, y la FFT de θ_c² tiene su pico en 4,695 kHz.
  En torno a θ = 0 el acoplamiento m*(θ) es cuadrático, así que el fluido oscila al doble de la
  frecuencia del campo. Aparecen también armónicos (≈9,1–9,5; 13,7; 18,2–18,6 kHz). El
  fluido propio de la protoestrella está por debajo de 1 kHz, igual que sin axión.

**ν_a = 12 kHz** (condensado en θ ≈ π):
* **θ_c:** potencia de banda ancha en 35–50 kHz, con el máximo en ~45–47 kHz. Coincide con la masa
  efectiva del condensado en el centro: m_eff² = (4 m_a²/β)(x − 1) g″(π) ≈ 2,89 m_a² (x − 1),
  es decir, m_eff ≈ 4,2 m_a ≈ 50 kHz con x_c ≈ 7. La banda viene de que x disminuye hacia fuera.
* **Línea estrecha a 11,49 kHz** (0,957 ν_a), un estado ligado justo por debajo de ν_a. Con
  θ ≈ π el acoplamiento con el fluido es lineal, así que ρ_c oscila a esa misma frecuencia (y a
  23,0 = 2 × 11,49). **Ese es el «ruido» de ρ_c** que se ve en la animación tras el rebote.
  Recuerda al pico de 5,80 kHz (0,967 ν_a) de la estrella fría con ν_a = 6 kHz.

**Sin explicar.** Los espectrogramas (ventana de 1 ms) muestran, en los dos casos, familias de
componentes de alta frecuencia cuya frecuencia baja con el tiempo, de ~60 a ~25–35 kHz en 15 ms.
Podrían ser ondas dispersivas del campo generadas en la formación o en el estallido, pero también
un efecto de la malla (reflexión parcial donde las celdas se ensanchan, o dispersión numérica).
Hay que comprobarlo con resolución antes de darles un significado físico.

## Dependencia de la semilla (ν_a = 12 kHz)

Figura: `collapse_axion12_seeds.png`.

| semilla | condensado | |θ_c| > 1 en | t_b | ρ_c,max | ρ_c a t_b + 10 ms |
|---|---|---|---|---|---|
| 0 (exacta) | **no**: θ ≡ 0 en toda la malla | — | 47,97 ms | 5,3·10¹⁴ | 3,56·10¹⁴ g/cm³ (= sin axión) |
| 10⁻¹⁵ | sí | 48,04 ms | 48,20 ms | 7,2·10¹⁴ | ~5,1·10¹⁴ |
| 10⁻³ | sí | 47,79 ms | 47,92 ms | 7,2·10¹⁴ | ~4,7·10¹⁴ |

* **Sin semilla, la fuente sola no genera el campo.** m*(θ) es par en θ, así que la fuente de
  Klein-Gordon es ∝ g′(θ) ∝ sin θ y se anula en θ = 0. No hay forzamiento lineal: θ = 0 es una
  solución exacta (inestable si x > 1), y la evolución es idéntica a la de sin axión.
* **Una semilla de 10⁻¹⁵** (del orden del redondeo) basta. El campo crece unos 37 e-foldings en
  ~0,5 ms (ritmo ≈ 0,25 km⁻¹ ~ m_a √(x − 1)) y forma el mismo condensado. Solo se retrasa
  ~0,25 ms respecto a la semilla de 10⁻³, y el rebote ~0,27 ms.
* **Lo que sí depende de la semilla:** el instante de formación y, en ~8 %, la densidad central
  tras el rebote (4,7 frente a 5,1·10¹⁴ g/cm³), que además oscila a 11,5 kHz. El ρ_c,max del
  rebote (7,2·10¹⁴) es el mismo.
