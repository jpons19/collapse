# Datos de entrada

| fichero | contenido |
|---|---|
| `sn00000` | Perfil inicial del núcleo (212 celdas, R = 1154 km, 1,56 M☉) en el formato `snNNNNN`. |
| `rapid.dat` | Temperatura inicial de cada celda de `sn00000`, para las EOS tabuladas. |
| `progenitor/woosley15.da` | Perfil del progenitor de 15 M☉ (44 zonas) del que se construyó `sn00000`. |
| `progenitor/vel15.da` | Velocidades de esas mismas 44 zonas. |

**Formato `snNNNNN`** (texto, unidades geométricas G = c = 1 con longitudes en km). Una cabecera
`n iter t` y, para cada celda, dos líneas:

```
r_i   r_{i+1/2}   m_i
rho_i   eps_i   p_i   v_i   Ye_i
```

ρ y p están en km⁻². Para pasar a cgs, ρ[g/cm³] = ρ · 1,3466·10¹⁸. La energía ε es adimensional
(en unidades de c²), y su cero es el de la EOS de Lattimer & Swesty del código original.

**`rapid.dat`**: cinco columnas por celda, en las mismas filas que `sn00000`. Las cuatro primeras
son variables internas del solver de LS original (fracción de protones exterior, densidad de
nucleones y potenciales químicos iniciales). La quinta es la temperatura en MeV, la única que usa
pycollapse.

**`progenitor/woosley15.da`**: columnas masa [M☉], radio [cm], T [K], ρ [g/cm³], p [dyn/cm²] e
Ye. Hoy no lo lee ningún programa; se conserva por si se quieren construir otros modelos
iniciales.

**`progenitor/vel15.da`**: una velocidad por zona. Las unidades más probables son cm/s, pero no
están confirmadas: el programa Fortran que lo leía no las indicaba.
