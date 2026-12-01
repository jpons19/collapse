# Convergencia en malla del colapso con EOS realista (LS180 + Ye(ρ) + P_ν + axión 12 kHz)

Modelo `sn00000` remapeado (`--r_uniform 30 --dr0 DR --n N`: malla uniforme de paso dr_c hasta
30 km y N celdas geométricas hasta 1154 km). ρ y T se interpolan en log, Ye y v linealmente; la
masa en reposo cambia ~5·10⁻⁵. La malla nativa tiene 212 celdas: 1 km hasta 30 km y 19 km en el
borde. Evolución hasta t_b + 15 ms. Análisis: `python -m studies.grid_convergence FIG.png a.npz:"A" ...`.

## Resolución central (celda exterior ~18 km en todas)

| malla | celdas | pasos | CPU | t_b [ms] | ρ_c (t_b+10–15) | R_choque +5/+10/+15 ms | M_PNS | R_cond | E_axión |
|---|---|---|---|---|---|---|---|---|---|
| nativa (1 km) | 212 | 10 547 | 42 s | 146,830 | 4,602·10¹⁴ | 123/162/189 km | 1,021 M☉ | 9,50 km | 8,6·10⁻³ M☉ |
| dr_c = 1 km | 216 | 10 530 | 45 s | 146,905 | 4,600·10¹⁴ | 125/165/188 | 1,028 | 9,50 | 8,6·10⁻³ |
| dr_c = 0,5 km | 284 | 21 076 | 106 s | 146,892 | 4,665·10¹⁴ | 132/171/189 | 1,025 | 9,75 | 9,0·10⁻³ |
| dr_c = 0,25 km | 383 | 42 169 | 225 s | 146,868 | 4,656·10¹⁴ | 132/174/197 | 0,998 | 9,88 | 9,2·10⁻³ |
| dr_c = 0,125 km | 544 | 84 391 | 534 s | 146,918 | 4,659·10¹⁴ | 136/180/199 | 0,989 | 9,94 | 9,7·10⁻³ |

La activación del campo (t_b − 0,66 ms) y θ_c final (−π) son iguales en todas las mallas.
Figura: `grid_convergence_ls180.png`.

## Resolución exterior (dr_c = 0,5 km)

| n_out | celdas | dr a 100 / 200 km | CPU | R_choque +5/+10/+15 ms | ρ_c (t_b+10–15) | E_axión |
|---|---|---|---|---|---|---|
| 224 | 284 | 1,6 / 3,2 km | 106 s | 132/171/189 km | 4,665·10¹⁴ | 9,0·10⁻³ M☉ |
| 336 | 396 | 1,1 / 2,1 | 105 s | 129/171/187 | 4,667·10¹⁴ | 8,9·10⁻³ |
| 448 | 508 | 0,9 / 1,5 | 128 s | 129/169/189 | 4,667·10¹⁴ | 8,5·10⁻³ |
| 672 | 732 | 0,7 / 1,0 | 147 s | 129/169/187 | 4,667·10¹⁴ | 8,5·10⁻³ |

Figura: `grid_convergence_outer.png`.

## Conclusiones

* **Remapeo:** la malla remapeada de 1 km reproduce la nativa (t_b +0,075 ms; el resto ≲ 1 %).
* **Coste:** con el campo activo, el paso de tiempo lo fija la luz en la celda central. El número
  de pasos va como 1/dr_c y el coste se duplica (×2,1–2,4) cada vez que se divide dr_c por dos.
  Las celdas exteriores apenas cuestan.
* **Convergido con dr_c = 0,5 km** (≲ 0,3 % respecto a 0,125 km): t_b, ρ_c tras el rebote,
  activación y θ_c del condensado. R_cond queda a −2 %.
* **Radio del choque:** depende de la resolución **central**, no de la exterior. Con dr_c = 0,5 km
  sale ~5 % por debajo (189 frente a 199 km a +15 ms) y con 0,25 km a ~1 %. La resolución
  exterior (n_out = 224–672) lo mueve ≤ 2 km.
* **No convergido:**
  * ρ_c,max en el rebote, por el ruido central de MC ya conocido.
  * E_axión: sube ~4 % por cada refinamiento central y baja ~5 % al refinar fuera. Lo dominan la
    pared y los modos de alta frecuencia del campo.
  * M_PNS (ρ > 10¹¹ g/cm³) varía ~4 % entre 1 y 0,125 km.

## Recomendación

* **Exploración y barridos:** dr_c = 0,5 km, n_out ≈ 224 (284 celdas), ~105 s por modelo.
  Estructura y condensado convergidos; radio del choque ~5 % bajo.
* **Resultados finales:** dr_c = 0,25 km, n_out ≈ 263 (383 celdas), ~225 s por modelo. Todo lo
  anterior a ≲ 1–2 % de la malla más fina.
* **Celda exterior:** ~18 km (como la nativa) basta.
