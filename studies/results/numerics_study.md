# Estudio de los métodos numéricos

Resultados de `python -m studies.numerics_study` y de las pruebas posteriores. Las tablas reflejan
el código y las opciones por defecto en el momento de cada prueba; la configuración por defecto
actual (MC + HLLC + RK2 + CFL 0,8) se fijó a partir de este estudio.

## Colapso, EOS híbrida (n=400 salvo indicación)

| variante | t_b [ms] | ρc,max [10¹⁴ g/cc] | ρc(+8–12 ms) [10¹⁴] | R_choque(+10 ms) [km] | L1(log ρ) vs ref | rugosidad ρc | pasos | CPU [s] |
|---|---|---|---|---|---|---|---|---|
| **referencia** (minmod_hllc_rk3_cfl0.4_n1600) | 47.980 | 4.815 | 3.569 | 307.6 | 0.00e+00 | 1.1e-04 | 49690 | 299 |
| base (MC, HLLE, RK3, CFL 0.5) | 47.909 | 5.228 | 3.574 | 308.7 | 8.77e-03 | 5.8e-03 | 9904 | 29 |
| minmod | 47.967 | 4.924 | 3.527 | 298.3 | 2.59e-02 | 1.3e-03 | 9901 | 31 |
| van Leer | 47.913 | 4.988 | 3.566 | 305.2 | 8.75e-03 | 2.7e-03 | 9898 | 33 |
| HLLC | 47.909 | 5.292 | 3.562 | 308.7 | 7.80e-03 | 6.5e-03 | 9897 | 33 |
| MC + HLLC + CFL 0.8 | 47.908 | 5.251 | 3.561 | 308.7 | 7.80e-03 | 1.5e-02 | 6185 | 22 |
| RK2 | 47.881 | 5.259 | 3.574 | 308.7 | 8.81e-03 | 7.0e-03 | 9891 | 22 |
| RK2, CFL 0.8 | 47.857 | 5.307 | 3.574 | 301.8 | 1.49e-02 | 2.5e-02 | 6174 | 14 |
| CFL 0.3 | 47.909 | 5.233 | 3.574 | 308.7 | 8.78e-03 | 2.2e-03 | 16508 | 51 |
| CFL 0.8 | 47.908 | 5.193 | 3.574 | 308.7 | 8.78e-03 | 1.4e-02 | 6190 | 20 |
| CFL 1.0 | 47.906 | 5.185 | 3.574 | 308.7 | 8.84e-03 | 2.0e-02 | 4951 | 16 |
| n=200 | 47.919 | 5.211 | 3.508 | 308.0 | 3.38e-02 | 9.7e-03 | 4947 | 14 |
| n=800 | 47.923 | 5.075 | 3.570 | 307.4 | 4.29e-03 | 2.1e-03 | 19823 | 80 |
| minmod, n=800 | 47.968 | 4.870 | 3.560 | 305.6 | 9.39e-03 | 6.2e-04 | 19840 | 81 |
| MC + HLLC, n=1600 | 47.811 | 6.543 | 3.564 | 302.3 | 6.23e-03 | 5.3e-03 | 49320 | 305 |

## TOV Γ=2, n=200, 5 ms

| variante | amplitud ρc (máx−mín) | ⟨ρc⟩/ρc0 − 1 | ΔM_b/M_b | CPU [s] |
|---|---|---|---|---|
| base (MC, HLLE, RK3, CFL 0.5) | 5.50e-03 | -3.1e-04 | 9e-14 | 18 |
| minmod | 8.96e-03 | -3.6e-04 | 1e-06 | 17 |
| van Leer | 8.32e-03 | -3.1e-04 | 3e-07 | 17 |
| HLLC | 4.89e-03 | -3.0e-04 | 1e-13 | 22 |
| MC + HLLC + CFL 0.8 | 4.59e-03 | -3.0e-04 | 2e-13 | 13 |
| RK2 | 5.46e-03 | -3.1e-04 | 4e-13 | 13 |
| RK2, CFL 0.8 | 5.09e-03 | -3.1e-04 | 4e-13 | 8 |
| CFL 0.3 | 5.47e-03 | -3.1e-04 | 1e-13 | 30 |
| CFL 0.8 | 5.17e-03 | -3.1e-04 | 2e-13 | 11 |
| CFL 1.0 | 5.23e-03 | -3.1e-04 | 3e-13 | 8 |

Notas:
* La *rugosidad* es la media de |Δ²ρc| por paso de tiempo en [t_b − 0,05, t_b + 0,6] ms. Mide las
  oscilaciones de alta frecuencia en el rebote. Al depender del paso, entre CFL distintos es solo
  orientativa.
* La referencia usa minmod porque MC genera oscilaciones centrales espurias en el rebote que
  crecen con la resolución. Por eso ρc,max con MC no converge (6,5·10¹⁴ g/cm³ con n=1600, frente a
  4,8·10¹⁴ con minmod).

## Conclusiones

1. **Resolvedor de Riemann.** HLLC mejora a HLLE en torno a un 10 % (L1 del colapso: 7,8·10⁻³
   frente a 8,8·10⁻³; amplitud TOV: 4,9·10⁻³ frente a 5,5·10⁻³) y cuesta un 10–15 % más. En 1D
   apenas hay discontinuidades de contacto fuertes; con EOS tabulada sí importará para los
   gradientes de Ye. **Pasa a ser el resolvedor por defecto.**
2. **Limitador.** Es lo que más influye en la precisión. MC y van Leer dan el mismo L1 global
   (≈ 8,8·10⁻³); minmod da 2,6·10⁻² y necesita el doble de celdas para igualarlos. Pero MC mete
   ruido central en el rebote: van Leer tiene la mitad y minmod casi ninguno. En TOV, MC es el
   mejor (5,5·10⁻³, frente a 8,3·10⁻³ con van Leer y 9,0·10⁻³ con minmod).
3. **Integrador.** Con CFL 0,5, RK2 y RK3 dan el mismo error, y RK2 es un 25 % más barato. RK2 con
   CFL 0,8 cuesta la mitad, pero duplica el L1 y aumenta mucho el ruido en el rebote.
4. **CFL.** El error lo domina la discretización espacial, así que L1 apenas depende del CFL y el
   coste va como 1/CFL. Con RK3, CFL 0,8–1,0 es estable y ahorra un 30–45 %, a cambio de más ruido
   en el rebote.
5. **Robustez.** t_b varía solo entre 47,86 y 47,98 ms (0,25 %) en todas las variantes, y el radio
   del choque 10 ms después del rebote, entre 298 y 309 km.

## Reconstrucción en presión (`--recon press`) y nuevas opciones por defecto (RK2, CFL 0,8, HLLC, MC)

Se reconstruye (ρ, v, p, Ye) y ε se obtiene de la EOS en cada interfaz.

**EOS híbrida.** La inversión ε(ρ, p) es analítica y exacta.

| caso | t_b [ms] | ρc,max [10¹⁴] | ρc(+8–12 ms) [10¹⁴] | rugosidad ρc* |
|---|---|---|---|---|
| MC, ε, n=400 | 47,86 | 5,41 | 3,562 | 1,4·10⁻² |
| MC, p, n=400 | 47,86 | 5,28 | 3,565 | 1,4·10⁻² |
| MC, ε, n=1600 | 47,79 | 6,44 | 3,571 | 1,9·10⁻¹ |
| MC, p, n=1600 | 47,82 | 5,20 | 3,571 | 1,0·10⁻¹ |
| minmod, ε, n=1600 | 47,98 | 4,83 | 3,569 | 4,2·10⁻³ |

\* Media de |Δ²ρc| sobre una malla temporal uniforme de 2 µs en [t_b − 0,05, t_b + 0,6] ms.
No es comparable con la columna de rugosidad de las tablas anteriores.

Reconstruir p reduce a la mitad las oscilaciones centrales de MC a alta resolución, pero no las
elimina: siguen siendo unas 25 veces mayores que con minmod. A n=400 no se nota diferencia.

**LS180 (desde `sn00000`).** En el 35 % de las columnas (ρ, Ye) de la tabla, p(T) no crece con T:
a T ≲ 1 MeV es casi plana o decreciente (materia degenerada). Invertir p → T está mal condicionado
justo en la materia que colapsa. En una ejecución completa, el 0,36 % de las interfaces da
|p(ε(p))/p − 1| > 10⁻³, con un máximo del 33 %, y ρc después del rebote sube un 4 % (4,68·10¹⁴ con
p frente a 4,51·10¹⁴ con ε; el Fortran da ~4,45·10¹⁴).

**Conclusión.** `--recon press` solo es aconsejable con EOS analíticas. Con tablas, la opción por
defecto sigue siendo reconstruir ε.

## Ruido central en el rebote: PPM y otras pruebas (n = 1600, RK2 + CFL 0,8 salvo indicación)

Figuras: `docs/noise_comparison_n1600.png` (ρc(t) por esquema) y `docs/noise_tests_summary.png`
(todas las pruebas). La rugosidad es la media de |Δ²ρc| con Δt = 2 µs en [t_max − 0,3, t_max + 0,6] ms.

| prueba | ¿reduce el ruido? |
|---|---|
| PPM (Colella & Woodward 1984, malla no uniforme, extremos estándar + aplanamiento) | No: similar a MC. Sin aplanamiento, peor |
| Reconstruir p en vez de ε | Parcialmente (×0,6 con salto de Γ) |
| Γ suave en ρ_nuc (`--smooth 0.1`) | Sí con MC (×0,3); no con PPM |
| Término geométrico integrado con p reconstruido* | No |
| minmod en r < 2 km* | Poco (×0,7–0,8; PPM ×0,4) |

\* Opciones de diagnóstico que se eliminaron del código después de este estudio por no aportar mejora.
| CFL menor (RK3 + CFL 0,2) | Sí, ×0,13–0,4, con 4× más coste |
| minmod en toda la malla | Sí: 25–80 veces menos ruido |

**Diagnóstico** (mapas espacio-temporales del ruido en ρ en los 7 km centrales). El ruido es máximo
en las ~10 celdas centrales (hasta un 4 % con MC/PPM, frente al 0,1 % con minmod) y sale de ahí como
ondas. Pero usar minmod solo en el centro apenas ayuda: el ruido de escala de celda lo generan
MC/PPM en todo el núcleo en compresión, y en simetría esférica converge hacia r = 0, donde se
amplifica. Contribuyen el salto de Γ de la EOS híbrida y el CFL alto.

**Alcance.** Solo afecta al pico de ρc y a los ~0,5 ms siguientes. ρc tras el rebote (3,55–3,57·10¹⁴),
el radio del choque y los perfiles coinciden en todos los esquemas. Con LS180, cuya transición es
suave, el ruido es como el de minmod.

**Recomendación.** Para cantidades en el rebote (ρc,max) a alta resolución, minmod, o MC/PPM con CFL
≤ 0,4 y RK3. Para el resto, MC es lo más preciso por coste. PPM mejora la estrella TOV (amplitud de
ρc 2,9·10⁻³ frente a 4,5·10⁻³ con MC) y es 3 veces más preciso que MC en perfiles suaves.
