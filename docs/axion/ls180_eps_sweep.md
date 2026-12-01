# Barrido en ε con LS180 (ν_a = 12 kHz, dr_c = 0,5 km)

Resultados preliminares. Repite el barrido en ε de la EOS híbrida
([collapse_first_runs.md](collapse_first_runs.md)) con la EOS realista, en la malla recomendada
para barridos ([grid_convergence.md](grid_convergence.md)).

```bash
python run_collapse.py --model sn00000 --eos ls180 --yeofrho --nu_pressure --axion 12 \
    --axion_eps E --r_uniform 30 --dr0 0.5 --n 224 --post_bounce_ms 15 --tend_ms 170 --snap_ms 0.25
```

```bash
python -m studies.axion_compare docs/axion/ls180_compare_eps.png e_0.01.npz:"ε = 0,01" ... --abs --title "..."
```

## Resultados

| ε | n_c [g/cm³] | activación [ms] | t_b [ms] | ρ_c,max [g/cm³] | ρ_c tras el rebote | θ_c final | R_cond | E_axión [M☉] | 1/m_eff [km] |
|---|---|---|---|---|---|---|---|---|---|
| 0,01 | 6,7·10¹² | 144,28 | 145,56 | 5,23·10¹⁴ | 2,07·10¹⁴ | −π | 23,8 km | 8,6·10⁻³ | 0,43 |
| 0,1 | 6,7·10¹³ | 146,23 | 146,89 | 7,12·10¹⁴ | 4,67·10¹⁴ | −π | 9,8 km | 9,0·10⁻³ | 0,96 |
| 0,2 | 1,3·10¹⁴ | 146,46 | 147,22 | 7,08·10¹⁴ | 5,47·10¹⁴ | 3,03 | 7,8 km | 9,3·10⁻³ | 1,33 |
| 0,3 | 2,0·10¹⁴ | 146,60 | 147,08 | 4,93·10¹⁴ | 3,64·10¹⁴ | ~10⁻⁴ (no condensa) | — | — | — |
| 0,003 (sin resolver) | 2,0·10¹² | 141,53 | 143,53 | 3,46·10¹⁴ | 5,7·10¹³ | π | 40 km | ~10⁻² | 0,18–0,45 |
| 0,001 | 6,7·10¹¹ | — | — | — | — | — | — | — | 0,11 |
| 0,0005 | 3,3·10¹¹ | — | sin rebote en 308 s de cómputo | — | — | — | — | — | < 0,1 |

1/m_eff = 1/(m_a √(2,89 (x − 1))) es la escala del condensado (grosor de la pared y longitud de
onda de sus modos) con x = ρ_c/ρ(n_c) tras el rebote. Para que esté resuelta hace falta
dr ≲ 1/(3 m_eff).

Animación de ε = 0,1, 0,01 y 0,001: `ls180_eps_anim.gif` (`scripts/animate_axion.py ... --abs`).

Figura: `ls180_compare_eps.png` (ρ_c, |θ_c|, E_axión, ΔM_grav frente a t, y perfiles finales de θ
y ρ).

## Interpretación

* **ε = 0,3:** n_c ≈ 2·10¹⁴ g/cm³ y ρ_c tras el rebote 3,6·10¹⁴ (x ≈ 1,8). El campo crece
  justo en el rebote pero se queda en |θ| ~10⁻⁴–10⁻³ y no forma condensado: el caso equivale a la
  referencia sin axión. La caída de M_grav (−7,7·10⁻³ M☉), que comparten todos los casos, viene
  de Ye(ρ) y P_ν, no del axión.
* **ε = 0,1 y 0,2:** el condensado (θ → ±π) se forma ~0,7 ms antes del rebote, en los 8–10 km
  centrales. Con m* más baja dentro del condensado, la materia es más compresible: ρ_c,max sube de
  4,9 a 7,1·10¹⁴ y ρ_c tras el rebote, de 3,6 a 4,7–5,5·10¹⁴ g/cm³. M_grav baja ~2·10⁻³ M☉ más
  que sin condensado. El signo de θ_c (±π) depende de la semilla.
* **ε = 0,01:** el condensado se forma 1,3 ms antes del rebote y llega a 24 km. El rebote se
  adelanta 1,5 ms y el núcleo queda menos denso (ρ_c ≈ 2,1·10¹⁴ g/cm³): domina el empuje de la
  energía del campo sobre el ablandamiento. 1/m_eff ≈ 0,43 km < dr_c, así que este caso está **en
  el límite de la resolución** y es cualitativo.
* **ε ≤ 0,003:** el condensado se forma muy pronto (ρ_c ~10¹²) y abarca ≥ 40 km. Con
  1/m_eff ≈ 0,1–0,45 km, dr_c = 0,5 km no resuelve el campo:
  * ε = 0,003 termina con una protoestrella muy extendida (ρ_c ≈ 6·10¹³).
  * ε = 0,001 acaba en NaN a 139,3 ms.
  * ε = 0,0005 no rebota dentro del tiempo simulado.

  Estos resultados no son fiables.
* **Tendencia (la misma que con la EOS híbrida):** al bajar ε, el condensado se forma antes y es
  mayor, el rebote se adelanta y la densidad final baja. Con ε = 0,1–0,2, en cambio, el núcleo
  queda más denso que sin axión.

## Limitación de resolución para ε pequeño

La masa efectiva del campo dentro del condensado crece como √x ∝ 1/√ε, a densidad fija. Con
ν_a = 12 kHz:

* **ε ≳ 0,1:** 1/m_eff ≳ 1 km; dr_c = 0,5 km basta (ver [grid_convergence.md](grid_convergence.md)).
* **ε ≈ 0,01:** 1/m_eff ≈ 0,4 km; haría falta dr_c ≈ 0,15 km.
* **ε ≤ 0,003:** 1/m_eff ≈ 0,1–0,2 km; harían falta dr_c ≈ 0,04–0,06 km. Eso son 10–12 veces más
  pasos que con 0,5 km, es decir ~20–30 min por modelo.

Lo mismo vale para los casos ε ≤ 0,003 con EOS híbrida (dr = 0,3 km en
[collapse_first_runs.md](collapse_first_runs.md)): probablemente tampoco están resueltos.
