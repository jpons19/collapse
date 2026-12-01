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
