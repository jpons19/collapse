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

Las series son θ_c(t) y ρ_c(t), muestreadas en cada paso (Nyquist ~700 kHz). Figura: los
espectros y espectrogramas con las tres resoluciones de la sección siguiente,
`collapse_axion_resolution.png`, que sustituye a la primera versión con n = 400.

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

## Comprobación de resolución (n = 400, 800, 1600; dr₀ = 0,3, 0,15, 0,075 km)

```bash
python run_collapse.py --axion 12 --n 1600 --dr0 0.075 --post_bounce_ms 15 --snap_ms 0.05 --out res_nu12_n1600.npz
python -m studies.axion_resolution docs/axion/collapse_axion_resolution.png <dir>
```

La semilla es ahora independiente de la resolución: se genera sobre una rejilla fija de 0,3 km y
se interpola a cada malla. Tiempos de CPU: n = 400 ~170 s, n = 800 ~330 s y n = 1600 ~850 s
(con 6 procesos en 4 núcleos).

| ν_a | n | t_b [ms] | ρ_c,max | ρ_c (t_b+10–15 ms) | θ_c final | picos θ_c [kHz] | picos ρ_c [kHz] |
|---|---|---|---|---|---|---|---|
| 6 | 400 | 47,973 | 5,30·10¹⁴ | 3,582·10¹⁴ | −0,35 | 2,34 | 4,67; 9,46; 13,7 |
| 6 | 800 | (48,695)* | 5,13·10¹⁴ | 3,586·10¹⁴ | −0,31 | 2,34 | 4,67 |
| 6 | 1600 | 47,986 | 6,58·10¹⁴ | 3,583·10¹⁴ | +0,29 | 2,33 | 4,64 |
| 12 | 400 | 47,923 | 7,22·10¹⁴ | 4,720·10¹⁴ | 3,117 | banda ~45–47 | 11,49; 11,83; 23,0 |
| 12 | 800 | 47,920 | 7,46·10¹⁴ | 4,724·10¹⁴ | 3,135 | banda ~46–47 | 11,51; 11,84; 23,0 |
| 12 | 1600 | 47,910 | 8,99·10¹⁴ | 4,711·10¹⁴ | 3,188 | banda ~46–47 | 11,51; 11,84; 23,0 |

\* t_b es el instante del máximo global de ρ_c; con n = 800 un pico de ruido posterior al rebote
supera al del rebote.

**Convergido, y por tanto físico:**
* **ν_a = 6:** el modo ligado del campo a 2,33–2,34 kHz, la respuesta del fluido a 4,64–4,67 kHz y
  sus armónicos (~9,4; 14; 18,7 kHz), y ρ_c tras el rebote (3,58·10¹⁴ g/cm³).
* **ν_a = 12:** las dos líneas por debajo de ν_a (11,51 y 11,84 kHz), que modulan ρ_c
  linealmente; la banda del condensado con máximo en ~46 kHz (masa efectiva); ρ_c tras el
  rebote (4,72·10¹⁴ g/cm³); θ_c → π, y el instante del rebote.

**No convergido, y por tanto numérico:**
* **Componentes de frecuencia decreciente** de los espectrogramas: su escala de tiempo crece con
  la resolución. A igual t − t_b, la frecuencia es mayor con la malla más fina, y con n = 1600
  quedan muy pocas ramas. Es coherente con ondas de longitud de onda corta (cerca de la escala de
  la celda) que viajan con la velocidad de grupo de la dispersión numérica del Laplaciano
  discreto, excitadas por el estallido de la formación. No son física.
* **Ramas espurias en los espectros:** con ν_a = 12, la cola de 15–35 kHz del espectro de θ_c y
  la joroba de 17–30 kHz en ρ_c bajan uno o dos órdenes de magnitud al refinar.
* **ρ_c,max en el rebote** (5,1–9,0·10¹⁴): es el ruido central del limitador MC, que crece con la
  resolución (ver `studies/results/numerics_study.md`). No es un efecto del axión.

## Barrido en ε (ν_a = 12 kHz, n = 400) y en ν_a (ε = 0,1, n = 1600)

Opción nueva: `--axion_eps` (ε del potencial, E₀ = ε m_π² f_π²; por defecto 0,1). Fija
n_c = E₀/σ_N y f_a² ∝ E₀. Las salidas `.npz` guardan ahora los argumentos (`args`).
Comparación: `python -m studies.axion_compare FIG.png a.npz:"A" b.npz:"B" ...`.
Figuras: `compare_eps.png` y `compare_nu.png`. Animación de ν_a = 12, 24, 36 y 48 kHz:
`collapse_axion_nu12-48.gif` (`scripts/animate_axion.py`).

| caso | n_c → ρ crítica | activación | t_b | ρ_c (t_b+10–15) | θ_c final | R(x>1) | R(\|θ\|>π/2) | E_axión final | ΔM_grav |
|---|---|---|---|---|---|---|---|---|---|
| sin axión | — | — | 47,97 | 3,57·10¹⁴ | — | — | — | — | — |
| ε = 0,0005 (`--tend_ms 65`) | 3,3·10¹¹ g/cm³ | 40,43 ms (t abs.) | **sin rebote** | 2,1·10¹¹ (últimos 5 ms) | 6,75 (≈ 2π + 0,47) | 72 km | — | 1,0·10⁻² M☉ | −5,5·10⁻⁵ |
| ε = 0,001 | 6,7·10¹¹ g/cm³ | −1,53 ms | 44,08 | **2,5·10¹²** | π | 54 km | 54 km | 8,9·10⁻³ M☉ | −6,7·10⁻⁵ |
| ε = 0,003 | 2,0·10¹² g/cm³ | −1,26 | 46,03 | 2,5·10¹³ | π | 32 km | 32 km | 6,2·10⁻³ M☉ | −1,0·10⁻⁴ |
| ε = 0,01 | 6,7·10¹² g/cm³ | −0,96 ms | 47,16 | 2,12·10¹⁴ | π | 19,9 km | 19,9 km | 5,6·10⁻³ M☉ | −2,5·10⁻⁴ |
| ε = 0,1 | 6,7·10¹³ | −0,51 | 47,92 | 4,72·10¹⁴ | π | 8,7 | 8,3 | 7,0·10⁻³ | −1,5·10⁻³ |
| ε = 0,2 | 1,3·10¹⁴ | −0,57 | 48,14 | 5,33·10¹⁴ | 2,89 | 8,0 | 6,5 | 6,0·10⁻³ | −3,4·10⁻⁴ |
| ε = 0,3 | 2,0·10¹⁴ | −0,33 | 47,97 | 3,56·10¹⁴ | **0 (no condensa)** | 7,2 | 0 | 3·10⁻⁹ | ~0 |
| ν_a = 12 (n = 1600) | 6,7·10¹³ | −0,51 | 47,91 | 4,71·10¹⁴ | π | 8,8 | 8,5 | 6,6·10⁻³ | −1,9·10⁻³ |
| ν_a = 24 | 6,7·10¹³ | −0,37 | 47,77 | 4,18·10¹⁴ | −π | 8,9 | 8,9 | 5,0·10⁻³ | −5,3·10⁻⁴ |
| ν_a = 36 | 6,7·10¹³ | −0,32 | 47,72 | 3,85·10¹⁴ | π | 9,8 | 9,9 | 5,9·10⁻³ | −4,0·10⁻⁴ |
| ν_a = 48 | 6,7·10¹³ | −0,28 | 47,68 | 3,27·10¹⁴ | −π | 9,6 | 9,8 | 5,5·10⁻³ | −2,7·10⁻⁴ |
| ν_a = 100 (núcleo uniforme, dr = 0,04 km) | 6,7·10¹³ | −0,18 | 47,60 | 1,89·10¹⁴ | −π | 9,8 | 9,9 | 5,1·10⁻³ | −5,8·10⁻⁵ |

Interpretaciones, aún sin comprobar:

* **ε = 0,3:** la región supercrítica es pequeña y poco profunda (x ≲ 2,6, ~7 km), y θ no crece
  más allá del ruido de la semilla. Es el mismo criterio de tamaño que con ν_a = 6 kHz.
* **ε = 0,01:** el condensado llega hasta ~20 km, al manto de baja densidad. Su pared retiene
  materia (escalón de ρ entre 10 y 20 km) y el núcleo queda **menos** denso que sin axión. El
  rebote se adelanta 0,8 ms.
* **ν_a creciente (ε = 0,1):**
  * La pared es cada vez más estrecha (~1/m_a) y el borde del condensado se fija en la superficie
    x = 1 (~9–10 km).
  * El signo final (±π) lo elige la semilla; los dos mínimos son equivalentes.
  * E_axión es casi independiente de ν_a: la domina V dentro del condensado,
    E₀(1 − g(π)) × volumen ≈ 4·10⁻³ M☉.
  * ρ_c tras el rebote baja con ν_a (4,7 → 3,3·10¹⁴ g/cm³), coherente con una tensión de pared
    ∝ f_a² m_a ∝ E₀/m_a decreciente: menos compresión del núcleo.
* **ν_a = 100 kHz** (`--dr0 0.04 --r_uniform 15 --n 300`, ~16 min): sigue la tendencia. ρ_c
  tras el rebote baja a 1,9·10¹⁴ g/cm³ (perfil central ligeramente invertido) y la pérdida de
  M_grav es la menor. La de ν_a = 200 kHz (dr = 0,02 km, ~45 min) se paró por decisión.
* **Resolución.** Para ν_a = 36 y 48 kHz, la masa efectiva dentro del condensado (~4,2 m_a, con
  1/m_eff ≈ 0,3 y 0,24 km) queda resuelta con solo 3–4 celdas, incluso con n = 1600. Las
  oscilaciones de ρ_c en esos casos y los picos de ρ_c,max (hasta 2,3·10¹⁵ g/cm³) no son fiables
  sin una prueba con más resolución.

### ε = 0,2 y 0,001 (ampliación del barrido)

* **ε = 0,2:** el condensado es más pequeño (|θ| > π/2 hasta 6,5 km) y θ_c = 2,89 no llega a π,
  porque está cerca del umbral. ρ_c tras el rebote es el más alto del barrido (5,3·10¹⁴ g/cm³).
  Entre 0,2 y 0,3 el condensado deja de formarse.
* **ε = 0,001:** el condensado se forma ya a 6,7·10¹¹ g/cm³, 1,5 ms antes del rebote, en una
  región de ~55 km. El colapso se detiene casi en la densidad nuclear (ρ_c,max = 2,9·10¹⁴), el
  núcleo se expande (ρ_c = 2,5·10¹² g/cm³ al final) y el perfil de densidad queda invertido
  (máximo a ~10 km).
* **Balance de energía al final** (energía liberada al condensar = ∫ n σ_N [1 − g(θ)] dV, frente
  a la energía del campo):

  | ε | liberada | campo | ΔM_grav |
  |---|---|---|---|
  | 0,001 | 2,7·10⁻² M☉ | 8,9·10⁻³ | −7·10⁻⁵ |
  | 0,01 | 1,7·10⁻² | 5,6·10⁻³ | −2,5·10⁻⁴ |
  | 0,1 | 1,15·10⁻² | 7,0·10⁻³ | −1,5·10⁻³ |
  | 0,2 | 6,9·10⁻³ | 6,0·10⁻³ | −3,4·10⁻⁴ |

  M_grav se conserva, así que la diferencia vuelve al fluido. Con ε = 0,001 son ~5·10⁵² erg,
  comparables a la energía de ligadura de la protoestrella, lo que explica la expansión del
  núcleo. Es coherente con las ecuaciones, pero es un régimen extremo y la EOS híbrida (Γ₁ = 1,31,
  casi marginal) puede exagerarlo. **Hay que contrastarlo con la EOS tabulada antes de tomarlo
  como resultado físico.**

### ε = 0,003 y 0,0005: el condensado detiene el colapso

> **Aviso (2026-12-01):** con ε ≤ 0,003 la escala del condensado, 1/m_eff ≈ 0,1–0,2 km, es menor
> que la celda central (0,3 km), así que estos casos, y probablemente también ε = 0,001, **no
> están resueltos**. Con LS180 y dr_c = 0,5 km, ε = 0,001 acaba en NaN. Hay que tomarlos como
> cualitativos; ver [ls180_eps_sweep.md](ls180_eps_sweep.md).

`python -m studies.axion_compare FIG.png ... --abs` compara en tiempo absoluto (necesario porque
ε = 0,0005 no rebota).

* **Tendencia al bajar ε:** el condensado se forma cada vez antes (40,4 ms con ε = 0,0005, frente
  a 47,4 ms con 0,1) y en una región mayor (32 km con 0,003, ~72 km con 0,0005). El colapso se
  frena a densidades cada vez menores.
* **ε = 0,003:** rebota a 46,0 ms, pero la protoestrella queda extendida y con el perfil de
  densidad invertido (ρ_c ≈ 2,5·10¹³, máximo a ~5 km).
* **ε = 0,0005:** **no hay rebote**: ρ_c no pasa de 1,2·10¹⁴ y se queda en ~2·10¹¹ g/cm³. Hay que
  limitar el tiempo con `--tend_ms`, porque sin rebote la simulación seguiría hasta 400 ms con el
  paso de tiempo de la luz. El centro queda por debajo de su densidad crítica (3,3·10¹¹), así que
  el condensado es una capa (~10–70 km) y en el centro θ oscila con gran amplitud y da vueltas
  completas (θ_c = 6,75 ≈ 2π + 0,47; el potencial tiene periodo 2π).
* **Precaución:** como con ε = 0,001, son configuraciones extremas en las que la energía liberada
  al condensar (≳ 30 MeV por nucleón en una región muy grande) es comparable a la de ligadura. Con
  la EOS híbrida, de Γ₁ casi marginal, el efecto puede estar exagerado; hay que contrastarlo con la
  EOS tabulada.
