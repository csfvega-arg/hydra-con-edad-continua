# Informe del revisor programador — código y reproducibilidad numérica

**Artículo:** *Non-local vital rate dynamics in a three-stage population* (versión revisada, `correcciones/manuscrito_corregido.tex`)
**Repositorio:** `hydra-con-edad-continua`, commit `6bb285a` (árbol de trabajo limpio; no se modificó nada del repo)
**Fecha:** 2026-12-17
**Entorno de la revisión:** Python 3.13.18, numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2, mpmath 1.4.1, 4 núcleos, 15 GB de RAM.
Todo se ejecutó sobre un clon en `(clon temporal de la revisión, no versionado) work/repo` (para las figuras, un segundo clon en `.../work/figs/repo`). Los chequeos independientes escritos para esta revisión están en `correcciones/revision_chequeos/`.

Convención: **[EJECUTADO]** = verificado corriendo código; **[LECTURA]** = inferido leyendo el código o el texto.

---

## 0. Resumen ejecutivo

* **No encontré errores críticos.** Las formas cerradas de `model.py` implementan exactamente la ecuación característica (4.5)/(4.7) y el equilibrio del manuscrito. Coinciden con la cuadratura adaptativa de las *definiciones* hasta 1.6·10⁻¹², sobre 25 parámetros y valores de λ al azar **[EJECUTADO]**. El esquema de características de `pde.py` es consistente con el modelo. Su espectro linealizado, extrapolado, reproduce las raíces de Δ con 5 cifras **[EJECUTADO]**.
* **Los 7 scripts de `correcciones/codigo` y los 6 trabajos de `compute_data.py` reproducen exactamente (diferencias < 10⁻⁹) todas las salidas versionadas** (`out_*.txt/json` y los `*.json` de la raíz). Antes hubo que parchear las rutas absolutas. **Todos los números, tablas y figuras de la Sec. 5 y la Sec. 6 que revisé coinciden con lo recalculado** (tabla en §3). Las figuras regeneradas son visualmente idénticas a las del manuscrito.
* Las cotas del apéndice, Φ (A.6) y L (A.9), están bien implementadas y se cumplen empíricamente en 10 conjuntos de parámetros extremos. Los conteos controlados coinciden con conteos de fuerza bruta y con la enumeración de raíces por Newton **[EJECUTADO]**.
* Hay problemas **Mayores de reproducibilidad y trazabilidad**:
  1. rutas absolutas codificadas en 6 scripts; 4 de ellos *escriben* en la ruta absoluta del repo original;
  2. la cadena `compute_data.py` → `make_figs.py` de la raíz no funciona tal como dice el README (`figdata/` no existe; las figuras se escriben fuera del repo);
  3. varias afirmaciones del manuscrito no tienen respaldo en ningún script ni salida versionados:
     * el rango Ω ≤ 210 y L ≤ 4.3;
     * el acuerdo 10⁻¹³ con ₁F₁;
     * la estabilidad para α = 0.3 y R₀ > 906 con el conteo controlado;
     * el chequeo por diferencias finitas de la Prop. 6.4.

  Las comprobé yo y **todas se sostienen**.
* Hallazgo de interpretación (Menor, pero va dirigido al referí 2): los valores R₀,N^c = 4.964/4.976/4.983 que da la Sec. 5.3 (ajuste lineal de amplitud²) **no son** los umbrales de Hopf del problema discretizado. Calculados con el espectro del esquema, son 4.974/4.985/4.991. La diferencia, de ~0.01, viene de la curvatura de A²(R₀) en [5.05, 5.5]. La conclusión cualitativa (supercrítica, convergencia a R₀^c) no cambia y, de hecho, se refuerza.

---

## 1. Ejecución de los scripts (reproducibilidad)

### 1.1 `correcciones/codigo/` [EJECUTADO]

Para correrlos en el clon hubo que reemplazar `/home/user/hydra-con-edad-continua` por la ruta del clon (ver hallazgo M1). Después del parche:

| Script | Tiempo medido (4 núcleos, máquina compartida) | README dice | Reproduce `out_*` versionado |
|---|---|---|---|
| `thresholds_controlled.py` | 12 min 44 s | ~10 min | **Sí**: `.txt` idéntico; `.json` con 0 diferencias > 10⁻⁹ |
| `verif_counts_sec6.py` | 2 min 47 s | ~10 min | **Sí** (idéntico) |
| `hopf_refinement.py` | 2 min 04 s | ~5 min | **Sí** (idéntico) |
| `timing_vs_weight.py` | 33 s | <2 min | **Sí** (idéntico) |
| `verif_pde.py` | 42 s | <2 min | **Sí** (idéntico) |
| `verif_char.py` | 10 min 48 s | ~10 min | **Sí** (idéntico) |
| `count_controlled.py` | (módulo) | — | — |

### 1.2 Raíz [EJECUTADO]

* `python3 make_figs.py` en un clon limpio → **falla**: `FileNotFoundError: 'figdata/thresholds.json'`.
* Copiando los `*.json` a `figdata/`, `make_figs.py` corre y escribe en `../figures/`, es decir **fuera del repo**. Rasterizadas a 100 dpi, las 8 figuras regeneradas son visualmente idénticas a `correcciones/figures/*.pdf`; revisé a ojo la Fig. 4 y la Fig. 6 lado a lado. Las diferencias de píxeles se deben a antialiasing y fuentes. El coeficiente de la Fig. 4c que imprime el script es `1.8804` (manuscrito: 1.88).
* `compute_data.py {leading, hydra_map, pde_amp, pde_series, mus, thresholds}` (en total ≈ 3 min) reproduce **exactamente** (diferencia relativa máxima = 0) `leading.json`, `hydra_onset.json`, `pde_amp.json`, `pde_series.json`, `thr_vs_mus.json` y `thresholds.json`.
* `correcciones/figures/*.pdf` son byte a byte iguales (md5) a los `fig*.pdf` de la raíz. Ninguna figura se regeneró, como declara la respuesta a los referís.

---

## 2. Chequeos independientes [EJECUTADO]

### 2.1 Δ(λ) desde las definiciones (`chk/chk_delta.py`)

Reimplementé el equilibrio y los cuatro núcleos Â_ij **desde las definiciones** (4.4), con `scipy.integrate.quad` adaptativo por etapas, sin usar las formas cerradas. Los comparé con `count_controlled._delta`, que usa las formas cerradas (4.7) y la sustitución s = u³, en 25 puntos al azar:
* R₀ ∈ [1.05, 60], α, β ∈ [0, 6], ρ ∈ [0, 80];
* μ_s ∈ {0.25, 1, 4.1, 12};
* Re λ ∈ [−0.5, 1], Im λ ∈ [0, 40].

Diferencia máxima: **1.6·10⁻¹²**. → `model.py` implementa correctamente (4.5)–(4.8), incluidos a₀₁ = −B*, la convención de signos de Â₀₁ y Â₁₁ y la normalización (2.8).

I_S con u³ y nGL = max(300, 3ΩT + 150), comparada con la expresión hipergeométrica (mpmath `hyp1f1`, 30 dígitos), para μ_s ∈ {0.25, 0.5, 1, 4.1, 7, 12} y |λ| ≤ 400: error máximo **4.2·10⁻¹⁴**. La afirmación "within 10⁻¹³" de la Sec. 5.1 se confirma. Gauss–Legendre plano con n = 200 (el que usan `count_rhp`, `leading_root` y `roots_near`) da 5·10⁻⁸ para μ_s = 0.25: irrelevante para los resultados.

### 2.2 Espectro del esquema de la EDP (`chk/chk_pde_eig.py`)

Este chequeo no depende de la fórmula de Δ. Calculé el equilibrio **discreto** exacto de `pde.py` (punto fijo del paso, resolviendo una ecuación escalar en K), la jacobiana analítica del paso pⁿ → pⁿ⁺¹ y sus autovalores μ, con λ_N = log μ / Δa:

* Equilibrio discreto vs exacto, N = 3600: error relativo en K* de 1.97·10⁻⁴ (R₀ = 1.3) y 8.1·10⁻⁵ (R₀ = 4). Es exactamente lo que `verif_pde.py` obtiene con corridas largas (P* 1.99·10⁻⁴ / 8.4·10⁻⁵): la simulación converge al equilibrio discreto. Escala como O(Δa): 7.9·10⁻⁴ → 3.95·10⁻⁴ → 1.97·10⁻⁴.
* Autovalor dominante del esquema (N = 900, 1800) con extrapolación de Richardson de orden 1, comparado con la raíz de Δ:

| R₀ | raíz de Δ | Richardson (esquema) |
|---|---|---|
| 3.0 | −0.37425 + 14.60872i | −0.37423 + 14.60873i |
| 5.5 | 0.05879 + 14.77565i | 0.05880 + 14.77566i |
| 7.0 | 0.19386 + 14.82768i | 0.19387 + 14.82769i |

  En R₀ = 4 y 4.5 la parte real coincide igual de bien (−0.14906 y −0.06775). La parte imaginaria de la extrapolación salió mal (≈ 44) porque mi script emparejó modos distintos entre N = 900 y N = 1800; es un defecto de mi script, no del código del repo.
* **Umbral de Hopf del esquema discreto** (Re λ_N = 0): **N = 900: 4.9738; N = 1800: 4.9851; N = 3600: ≈4.9908** (interpolando Re λ_N = −3.5·10⁻⁴ en 4.988 y +2.8·10⁻⁴ en 4.993). Extrapolado: **4.9964**, frente a R₀^c = 4.9967 del conteo. Esto valida de forma independiente R₀^c y el período (Im λ = 14.752 en el umbral, contra 14.753).

### 2.3 Cotas y conteo (`chk/chk_bounds.py`; salidas en `chk/out_bounds_partA.txt` y `chk/out_bounds.txt`)

* **(a) Validez empírica de Φ y L.** En 10 conjuntos de parámetros extremos (ρ = 80 con R₀ = 60; solo seniors; solo adultos; R₀ = 1.0001; μ_s = 0.25 y 12; a† = 1.5; R₀ = 3000) muestreé 12 000 puntos de Re λ ≥ 0. Cocientes máximos:
  * max |Δ−1|/Φ(|λ|) ≤ 0.75, salvo R₀ = 1.0001, donde vale 1.000;
  * max |Δ'|/L ≤ 0.54, salvo R₀ = 1.0001, donde vale 1.000.

  El 1.000 es esperable: con B* → 0 la cota de |Â₀₀'| es exacta en λ = 0 (media de la edad de reproducción), y |Â₀₀|·|λ|/c₀₀ → 1 asintóticamente. No hay violaciones.
* **(c) Conteo.** Comparé el conteo controlado con (i) la fuerza bruta (fase desenrollada con paso 5·10⁻⁴ hasta 2Ω, sin usar L) y (ii) la enumeración de raíces con Re > 0 por Newton desde una grilla. Coincidencia en los 10 conjuntos: conteos 6, 10, 2, 0, 2, 0, 4, 0, 0, 0. Por ejemplo, en R₀ = 5, ρ = 20 hay una única raíz 0.0004 + 14.7534i, consistente con R₀^c = 4.9967.
* **(b) Rangos de Ω, L y η sobre los conjuntos de los umbrales** (filas de las Figs. 1 y 3 y del texto, 2385 evaluaciones, sin incluir R₀ > 60): Ω ∈ [8.1, **205.7**], L ∈ [0.445, **4.26**], η ≤ 2.1·10⁻¹¹, criterio de muestreo satisfecho siempre. Junto con el L mínimo de 0.37 que da `out_verif_counts_sec6.txt`, se obtiene el "8 ≤ Ω ≤ 210, 0.37 ≤ L ≤ 4.3, η < 10⁻¹⁰" del texto. **Ninguna salida versionada contiene esos máximos** (ver M3).
* **(d) Hydra juvenil (Sec. 6.2, R₀ > 60), conteo controlado:**
  * α = 0: conteo 2 en 12 puntos de R₀ ∈ [42.2, 400];
  * α = 0.05: conteo 2 en R₀ ∈ [61.5, 400];
  * α = 0.3: conteo 0 en 12 puntos de R₀ ∈ [906, 5000].

  → Las afirmaciones "inestable" / "estable" son correctas. En R₀ = 3000 (α = 0.3) L = 4.43, fuera del rango "≤ 4.3" declarado.

### 2.4 Sec. 6 (chequeos rápidos)

* Prop. 6.4 (fórmulas de `sens.prop7`) frente a diferencias finitas (`sens.fd_all`), en 30 parámetros al azar: discrepancia máxima **4.5·10⁻¹⁰**. La identidad alternativa `d_j2` coincide.
* Fig. 7: la curva R₀^(a)(ρ) (`hydra_onset.json`) queda por debajo de R₀^c(ρ) (`thresholds.json`, α = 1) en todo el rango de solapamiento; margen mínimo 0.64. Sobre una grilla de 40 × 60 en (ρ, R₀) ⊂ [0.3, 80] × [1, 62], max ∂ln P*/∂μ_j = −0.0043 < 0: "no Hydra effect in μ_j in this range" se confirma.
* Fig. 1: los umbrales decrecen con ρ para α = 1, 3, 5, y las curvas están anidadas (α = 1 < 3 < 5), como dice el texto.
* Monte Carlo con otras semillas (`chk/chk_mc_seeds.py`, semillas 3–8, mismo muestreo):

| semilla | estables | ∂P*/∂μ_s > 0 | ∂P*/∂μ_a > 0 | ∂P*/∂μ_j > 0 | R₀ mínimo con Hydra en μ_a |
|---|---|---|---|---|---|
| 3 | 1080 | 1011 | 239 | 0 | **2.21** |
| 4 | 1059 | 987 | 227 | 0 | 2.45 |
| 5 | 1071 | 1004 | 234 | 0 | 2.60 |
| 6 | 1079 | 997 | 242 | 0 | 2.44 |
| 7 | 1091 | 1013 | 238 | 0 | 2.78 |
| 8 | 1097 | 1043 | 257 | 0 | 2.51 |

  Las conclusiones cualitativas son robustas: Hydra juvenil nunca; Hydra adulta en ~21–23 % de los estables. Los rangos numéricos citados (1054–1069, 985–995, "todos con R₀ ≥ 2.34") son propios de las semillas 0, 1, 2 (ver m6).

---

## 3. Tabla: número del manuscrito vs número recalculado

Fuente del recálculo: mi re-ejecución de los scripts (idéntica a los `out_*` versionados) y, donde se indica, mis chequeos independientes. "OK" significa que el valor coincide al redondeo publicado.

| Lugar (manuscrito corregido) | Manuscrito | Recalculado | Fuente | Estado |
|---|---|---|---|---|
| Tabla 1, b_A | 4.0436 | 4.043602 | verif_char | OK |
| Sec. 5.1: tiempo medio senior | ≈0.059 | 0.0588 | cálculo | OK |
| Sec. 5.1: Ω | 8 ≤ Ω ≤ 210 | [8.05, 205.7] (umbrales) ∪ [8, 128] (Sec. 6) | chk_bounds (b), out_verif_counts_sec6 | OK (no trazable, M3) |
| Sec. 5.1: L | 0.37 ≤ L ≤ 4.3 | [0.37, 4.26]; 4.43 en R₀ = 3000, α = 0.3 | ídem | OK (ver M3) |
| Sec. 5.1: η | < 10⁻¹⁰ | máx 2.1·10⁻¹¹ | ídem | OK |
| Sec. 5.1: I_S vs ₁F₁ | ≤ 10⁻¹³, \|λ\| ≤ 400 | 4.2·10⁻¹⁴ | chk_delta | OK (sin script en el repo) |
| Sec. 5.2: ρ_min (α = 1, 3, 5) | 7.42, 14.24, 21.27 | 7.4154, 14.2391, 21.2664 | thresholds_controlled | OK |
| Sec. 5.2: Im λ en los umbrales de la Fig. 1 | [14.58, 15.80] | [14.583, 15.796] | ídem | OK |
| Sec. 5.2: período | 0.40–0.43 | 0.398–0.431 | ídem | OK |
| Sec. 5.2: cambio de dominancia | entre 1.45 y 1.50 (pico ≈1.47) | entre 1.46 y 1.47 | verif_char, leading.json | OK |
| Sec. 5.2: R₀^c (α = β = 1, ρ = 20) | 4.997 | 4.99674 | ídem; espectro de la EDP: 4.9964 | OK |
| Sec. 5.2: Im λ en R₀^c | 14.75 | 14.7533 | ídem | OK |
| Sec. 5.2: dRe λ/dR₀ | ≈0.13 | 0.1258 | verif_char | OK |
| Sec. 5.2: pares en el semiplano derecho, R₀ = 30 | 3 pares | conteo 6 | verif_char | OK |
| Sec. 5.2: mínimos de R₀^c en μ_s | 7.51 (ρ = 10, μ_s ≈ 1); 4.37 (ρ = 20, ≈2); 3.33 (ρ = 40, ≈3) | 7.5100; 4.3747; 3.3308, mínimos de la grilla en esos μ_s | thr_vs_mus.json | OK |
| Fig. 3: ρ = 10, μ_s ≥ 7 sin inestabilidad | — | None para μ_s = 7..12 (grilla de 0.5); conteo 0 en R₀ = 60 | ídem | OK |
| Sec. 5.2: a† = 1.5 | R₀^c = 6.72; período ≈1.67 en R₀ = 10 (vs ≈0.42) | 6.7163; 1.6706 (0.4218) | verif_char, timing | OK |
| Sec. 5.2: participación senior | 0.614 (R₀ = 2), 0.606 (R₀ = 5) | 0.61406, 0.60584 | cálculo | OK |
| Tabla 2 (tab:timing), bloque A | 0.443/9.51/0.408; 0.614/5.00/0.426; 0.761/6.00/0.442; 0.827/6.72/1.754 | 0.4431/9.5110/0.4081; 0.6141/4.9967/0.4259; 0.7609/5.9978/0.4422; 0.8268/6.7163/1.7544 | timing_vs_weight | OK |
| Tabla 2, bloque B | ρ = 40/20/10/6.67; 4.31/5.00/12.8/54.8; 0.415/0.426/0.437/1.382 | 4.3126/4.9967/12.838/54.790; 0.4152/0.4259/0.4366/1.3820 | ídem | OK |
| Sec. 5.2: períodos con a† ≤ 1.2 | 0.41–0.44 | 0.408–0.442 | ídem | OK |
| Sec. 5.3: error del equilibrio, N = 3600 | ≤ 2·10⁻⁴ | P* 1.99·10⁻⁴, K* 1.97·10⁻⁴ (R₀ = 1.3) | verif_pde; equilibrio discreto (chk) | OK (justo en el límite) |
| Tabla 3 (tab:pde), las 6 filas | p. ej. 3.0: −0.3743, −0.3712/−0.3727/−0.3735, 0.4301/0.4301 | idénticos en las 6 filas | verif_pde | OK |
| Tabla 3: convergencia de orden 1 | — | diferencias 0.0015 → 0.0008 (cociente ≈2); el espectro discreto da el mismo sesgo | verif_pde, chk_pde_eig | OK |
| Sec. 5.3: período del ciclo | ≈0.425 | 0.4252 | verif_pde | OK |
| Sec. 5.3: Δamplitud máxima entre N = 900 y 3600 | 0.063 (R₀ = 5.05) | 0.0628 | hopf_refinement | OK |
| Sec. 5.3: amplitudes de orden 1 | — | 5.05: 0.0409 → 0.0219 (×1.87); 5.5: 0.0156 → 0.0079 (×1.98) | ídem | OK |
| Sec. 5.3: ajuste libre | 1.82·√(R₀−R₀,N^c) | c = 1.815 (los tres N) | ídem | OK |
| Sec. 5.3: R₀,N^c | 4.964, 4.976, 4.983 | 4.9640, 4.9764, 4.9827 (ajuste) / **4.9738, 4.9851, ≈4.9908 (umbral real del esquema)** | ídem / chk_pde_eig | número OK; interpretación, ver m1 |
| Sec. 5.3: c con R₀^c exacto | 1.92, 1.88, 1.86 | 1.918, 1.881, 1.862 (3 puntos, 5.1–5.5); con los 4 puntos: 1.938/1.893/1.869 | ídem | OK (ambiguo, m2) |
| Leyenda de la Fig. 4c | 1.88 | 1.8804 (`pde_amp.json`, 3 puntos) | make_figs | OK |
| Sec. 5.3: B/B* en R₀ = 5.5 | 0.47–1.78 | 0.473–1.777 (N = 1800) | verif_pde | OK |
| Sec. 5.3: decaimiento en R₀ = 4.8 con 50 % de perturbación | decae | max\|B/B*−1\| = 0.534 → 0.076 → 0.022 → 0.0026 | verif_pde | OK |
| Sec. 6.1: K*(1.3), θ | 0.2281, 0.5414 | 0.228143, 0.541384 | verif_char | OK |
| Sec. 6.1: ρ_c (a, b, c/d) | 1.46, 2.46, 2.83 | 1.4586, 2.4586, 2.8345 | ídem | OK |
| Fig. 5: estabilidad, μ_s ∈ [0.5, 12] | estable | 800/800 conteos = 0 | verif_counts_sec6 | OK |
| Sec. 6.2: s_A, e^{s_A/h}, e^{1+μ₁a₁} | 0.1448, 1.62, 3.16 | 0.14475, 1.6201, 3.1582 | verif_char | OK |
| Figs. 6 y 8: estabilidad en todas las curvas | estable | 598 + 598 conteos = 0 | verif_counts_sec6 | OK |
| Sec. 6.2: R₀^(a) para ρ = 5, 10, 20, 60 | 22.5, 5.61, 3.22, 2.31 | 22.514, 5.614, 3.2205, 2.3106 | verif_char | OK |
| Sec. 6.2: solo seniors | R₀^(a) = 1.98, R₀^c = 2.43 | 1.9770; 2.4305 | ídem | OK |
| Sec. 6.2: solo adultos | 10.54; 11.37 | 10.536; 11.369 (controlado) / 11.371 (original) | ídem | OK |
| Sec. 6.2: Monte Carlo | estables 1054–1069; Hs 985–995; Ha 227–247; R₀ ≥ 2.34; Hj 0 | idénticos con las semillas 0, 1, 2 | verif_char, verif_counts_sec6 | OK (dependiente de la semilla, m6) |
| Sec. 6.2: umbral de Hydra juvenil | 42.2 (α = 0), 61.5 (α = 0.05), 906 (α = 0.3) | 42.242, 61.527, 906.43 | verif_char | OK |
| ídem: estabilidad asociada | inestable / inestable / estable | conteo controlado 2 / 2 / 0 en todos los puntos probados | chk_bounds (d) | OK (no trazable en el repo, M3) |
| Fig. 8 / Sec. 6.2 | +1.6 %, 0.509 → 0.517 en μ_a ≈ 2.2; 0.243 → 0.772 en μ_s | +1.56 %, 0.50933 → 0.51726 en 2.209; 0.24290 → 0.77239 | verif_char | OK |
| Fig. 7: R₀^(a) < R₀^c; sin Hydra en μ_j | — | confirmado (margen 0.64; max d_j < 0) | chk (§2.4) | OK |
| Figs. 1–8 | — | regeneradas, visualmente idénticas | make_figs (con workaround) | OK |

**No hay ninguna discrepancia numérica** entre el manuscrito corregido y lo recalculado.

---

## 4. Hallazgos

### Críticos

Ninguno.

### Mayores

**M1. Rutas absolutas codificadas; el README de `codigo` afirma lo contrario.** [EJECUTADO + LECTURA]
* *Dónde:*
  * `correcciones/codigo/thresholds_controlled.py:15,22`
  * `verif_counts_sec6.py:10`
  * `timing_vs_weight.py:18,76`
  * `hopf_refinement.py:16,58`
  * `verif_char.py:11,90,144`
  * `verif_pde.py:12,58`
* *Descripción:* `sys.path.insert(0, '/home/user/hydra-con-edad-continua')` y, en 4 scripts, `json.dump(..., open('/home/user/hydra-con-edad-continua/correcciones/codigo/out_*.json','w'))`. El README dice "Run from any folder with `python3 <script>`".
* *Consecuencias:*
  * En un clon ubicado en otra ruta, `from model import Model` falla, salvo que se ejecute desde la raíz.
  * Si existe una copia en `/home/user/...`, los scripts importan **ese** `model.py` y **sobrescriben** las salidas versionadas de esa copia, no las del clon. Por eso tuve que trabajar en un clon y parchear con `sed`.
* *Corrección:* usar `ROOT = Path(__file__).resolve().parents[2]` y `HERE = Path(__file__).parent` para importar, leer y escribir.

**M2. La cadena de la raíz (`compute_data.py` → `make_figs.py`) no corre tal como dice el README.** [EJECUTADO]
* *Dónde:* `README.txt:7-9`, `compute_data.py:9`, `make_figs.py:12-13`.
* *Descripción:*
  * El README habla de `figdata/` y `figures/`, pero ninguna de las dos carpetas existe. Los JSON están en la raíz y las figuras en la raíz y en `correcciones/figures/`.
  * `python3 make_figs.py` en un clon limpio da `FileNotFoundError: [Errno 2] No such file or directory: 'figdata/thresholds.json'`.
  * `make_figs.py` escribe en `OUT='../figures'`, **fuera del repositorio**.
  * El README dice que el código "reproduces every number, table and figure of the manuscript". Eso vale para la versión enviada; los números nuevos de la revisión salen de `correcciones/codigo/`, y el README de la raíz no lo menciona.
  * El README menciona "mpmath only for the 1F1 check", pero ningún script usa mpmath (`grep` vacío).
* *Evidencia de que el contenido sí es reproducible:* con `mkdir figdata; cp *.json figdata/` las 8 figuras se regeneran idénticas, y `compute_data.py` reproduce los 6 JSON exactamente.
* *Corrección:* unificar las rutas (`D = OUT = '.'` o crear `figdata/`), escribir las figuras dentro del repo (p. ej. `correcciones/figures/`), actualizar el README y añadir un `requirements.txt` con versiones y un script `run_all.sh`.

**M3. Afirmaciones del manuscrito sin respaldo en código o salidas versionados (trazabilidad).** [EJECUTADO + LECTURA]
* *Descripción y evidencia:* comprobé todas y son correctas, pero un lector no puede verificarlas con lo versionado.
  * (a) "8 ≤ Ω ≤ 210" y "0.37 ≤ L ≤ 4.3" (Sec. 5.1, `manuscrito_corregido.tex:418,422`; repetido en la respuesta R2.2). `out_verif_counts_sec6.txt` solo llega a Ω ≤ 128 y L ≤ 3.49. `out_thresholds_controlled.json` no guarda W ni L. Los máximos (205.7, en R₀ = 60, ρ = 40, μ_s = 10.5; y 4.26, en R₀ = 60, ρ = 40, μ_s = 0.25) solo aparecen al recalcular (chk_bounds (b)).
  * (b) "agrees with the hypergeometric expression to within 10⁻¹³ for all μ_s and |λ| ≤ 400": no hay script. Mi chequeo da 4.2·10⁻¹⁴.
  * (c) La estabilidad para α = 0.3 y R₀ > 906 (Sec. 6.2) solo la evaluó `verif_char.py`, con el conteo **original no controlado** (`count_rhp`, W = 150) y en **un único** R₀ = 3000 (el `thr(..., hi=3000)` devuelve `None`). La inestabilidad para α = 0.05 y R₀ > 61.5 queda fuera de la grilla R₀ ≤ 60 de `thresholds_controlled.py`. Sin embargo, la Sec. 5.1 dice "every stability statement below relies on [the controlled count]". Con el conteo controlado obtuve 0 en 12 puntos de [906, 5000] y 2 en [61.5, 400], así que las afirmaciones se sostienen. En R₀ = 3000, L = 4.43 > 4.3: si se incluye este caso, el rango de L citado debe ampliarse.
  * (d) `sens.fd_all` (verificación por diferencias finitas de la Prop. 6.4, anunciada en el README) y `Model.Delta_quad` nunca se llaman desde ningún script. Mis chequeos dan 4.5·10⁻¹⁰ y 1.6·10⁻¹² respectivamente.
* *Corrección:* añadir a `codigo/` un script de diagnósticos que guarde W, L y η de todos los conjuntos, el chequeo ₁F₁, los conteos controlados para R₀ > 60 de la Sec. 6.2 y el chequeo por diferencias finitas. Actualizar el rango de L (o acotar el enunciado a R₀ ≤ 60).

### Menores

**m1. Interpretación de R₀,N^c en la Sec. 5.3 y en la respuesta R2.3.** [EJECUTADO]
* *Dónde:* `manuscrito_corregido.tex:508`; `respuesta_a_los_referis.tex:150`; `hopf_refinement.py` (ajuste `np.polyfit(R0, A**2, 1)`).
* *Descripción:* los valores 4.964/4.976/4.983 se presentan como "the threshold of the discretized problem", consistentes con el corrimiento O(Δa). Los umbrales de Hopf reales del esquema (espectro de la jacobiana del paso, §2.2) son **4.9738/4.9851/≈4.9908**, entre 0.008 y 0.010 más altos. La diferencia se debe a que A² no es lineal en [5.05, 5.5]: con N = 3600, las pendientes son 3.51 → 3.40 → 3.20. El ajuste lineal extrapola entonces por debajo del verdadero punto de bifurcación. El corrimiento real (0.023 → 0.012 → 0.006) sí es O(Δa). La extrapolación local desde 5.05 (pendiente ≈3.55) da ≈4.990, consistente con que la amplitud tiende a 0 en el umbral discreto: **esto refuerza el carácter supercrítico**.
* *Corrección sugerida:* reportar los umbrales discretos calculados con el espectro (o con la tasa de crecimiento lineal de la EDP), y presentar el ajuste A² ∝ (R₀ − R₀,N^c) como una estimación que incluye curvatura. Alternativa: ajustar solo con los puntos más cercanos.

**m2. Ambigüedad del coeficiente "con R₀^c exacto".** `manuscrito_corregido.tex:508`. Los valores 1.92/1.88/1.86 corresponden al ajuste con 3 puntos (5.1–5.5, `c_fig4`); con los 4 puntos calculados son 1.94/1.89/1.87 (`c_all`). Conviene decir "fitted to R₀ ∈ {5.1, 5.25, 5.5}".

**m3. "Riguroso salvo redondeo" es algo optimista.** `count_controlled.py:105`; `manuscrito_corregido.tex:422`. η es una *estimación* heurística (10 × el cambio al duplicar nodos), no una cota. Además, L se calcula con `quad` (tolerancias de 10⁻¹¹ a 10⁻¹³). La rigurosidad depende entonces también de esas estimaciones de error de cuadratura, no solo del redondeo. Sugiero: "rigorous up to floating-point rounding and quadrature errors, which are estimated a posteriori".

**m4. Chequeos vacíos o faltantes en el código del conteo** [LECTURA]:
* `strip_ok = m_low > L*eps` (`count_controlled.py:131`) es trivialmente verdadero con eps = 0. El mensaje "strip check failed: []" de `thresholds_controlled.py:102` no aporta información.
* No se verifica que `N_raw` esté cerca de un entero antes del `round` (`count_controlled.py:124`).
* `thresholds_controlled.thr` (l. 34–36) calcula el conteo en lo = 1.0001 pero no comprueba que sea 0, a diferencia de `compute_data.thr`.
* Si `count_rhp_controlled` devuelve `count=None`, `rm['count'] > 0` lanza `TypeError` en vez de un diagnóstico.
* *Corrección:* `assert abs(N_raw - round(N_raw)) < 1e-6`, comprobar el conteo en lo y manejar `None` explícitamente.

**m5. `pde.py:40`: la marca de tiempo está desfasada un paso.** Se registra `(n*da, Bn, ...)`, pero `Bn` es el nacimiento en t = (n+1)Δa. No afecta tasas ni períodos (desfase constante), pero conviene registrar `(n+1)*da`.

**m6. Monte Carlo: rangos dependientes de la semilla y trazabilidad de las semillas.**
* *Dónde:* `codigo/README.md`, `verif_char.py:6-7`, `verif_counts_sec6.py:5`; `manuscrito_corregido.tex:648`.
* *Descripción:* el commit `c909240` decía "the seeds of the original runs are not recorded"; después se cambió a semillas 0, 1, 2 "which reproduce exactly the ranges". Con las semillas 3–8: estables 1059–1097, Hs 987–1043, Ha 227–257 y R₀ mínimo con Hydra en μ_a = **2.21** (< 2.34). El "(all with R₀ ≥ 2.34)" es propio de esas tres muestras; el mínimo teórico sobre todos los pesos es 1.98 (solo seniors, Sec. 6.2).
* *Corrección:* declarar en el texto que se trata de tres muestras con semillas fijas, preferir proporciones (p. ej. "≈92–95 % y ≈21–23 % de los equilibrios estables"), y aclarar en el README que las semillas se eligieron porque coinciden con los rangos de la versión enviada.

**m7. Disponibilidad del código: incoherencia entre manuscrito y respuesta.** `manuscrito_corregido.tex:422` dice "available from the corresponding author"; la respuesta (`respuesta_a_los_referis.tex:201`) dice que los scripts "are collected ... in the folder `codigo` that accompanies the revision". Recomiendo un repositorio público con DOI (Zenodo) citado en el manuscrito.

**m8. Dependencias y entorno.** No hay `requirements.txt` ni versiones; scipy no está instalado en el entorno de partida. Las salidas `.txt` contienen reprs `np.float64(...)` (numpy ≥ 2), lo que indica que dependen de la versión. Los tiempos del README no coinciden con los medidos (`verif_counts_sec6` ~10 min → 2.8 min; `hopf_refinement` ~5 min → 2.1 min).

**m9. `pde_amp.json` (Fig. 4c) no está del todo asentado en R₀ = 5.1:** las ventanas dan 0.6379 y 0.6370 (T = 250), frente a 0.6385 en `hopf_refinement` con N = 1800. Efecto despreciable sobre el 1.88.

**m10. `leading_root` solo busca en Im λ < 40** (`model.py:131`). Es correcto aquí porque los conteos controlados cubren todo el eje y los pares críticos tienen Im ≈ 15; conviene mencionarlo en un comentario.

---

## 5. Revisión del código frente al manuscrito [LECTURA, confirmada por EJECUCIÓN donde se indica]

* **`model.py`:**
  * El equilibrio (b_A de (2.8), K* de (3.4), m, J̃, Ã, S̃, v y B* = K*/v) coincide con el manuscrito.
  * Â₀₀ = R₀ b_A e^{−K} E F, equivalente a e^{−λa₁}F/F(0) por la normalización.
  * Â₁₀, Â₀₁ = −B*μ₁ g Â₀₀ y Â₁₁ siguen (4.7). El término β de Â₁₁ está escrito de otra manera, pero es algebraicamente igual a g·β E F.
  * a₀₁ = −B*.
  * Confirmado numéricamente contra las definiciones (§2.1).
* **`count_controlled.py`:**
  * `phi_tail` implementa (A.6)–(A.7) término a término (c₀₀, c₁₀, c₁₁, e₁₁).
  * `lipschitz_bound` implementa (A.9) con los momentos (A.8): n₀₀ = 1, n₀₀' = a₁ + s_A, etc.; H(a) = a(a∧a₁) − (a∧a₁)²/2. La suma es la misma que en (A.9) usando B*v = K*.
  * La fórmula del conteo `N = -(ΣArg − Arg Δ_n)/π` coincide con (A.11), con Arg Δ(0) = 0 porque Δ(0) = ln R₀ > 0.
  * El criterio de refinamiento implica (A.10), que se re-verifica explícitamente (`sampling_ok`).
  * La grilla inicial (0.02), θ = 0.45 y Φ(Ω) ≤ 0.9 coinciden con el texto.
* **`pde.py`:**
  * El transporte exacto con Δa = Δt es correcto.
  * La supervivencia exacta por tramos, incluida la integral de μ_s/(a†−a) en forma logarítmica, es correcta. La última celda se anula (la supervivencia en a† es 0).
  * El término denso-dependiente solo actúa sobre juveniles, como en (2.3).
  * Nacimientos y tamaño con regla del punto medio; K congelado al inicio del paso (esquema explícito de orden 1), como describe el texto.
  * El esquema converge al equilibrio discreto, que está a O(Δa) del exacto (§2.2).
* **`sens.py`:** `prop7` implementa (6.6)–(6.8): δ, la covarianza, w̄_AS, τ̄_J y s_A. Verificado contra diferencias finitas.
* **Bisección y muestreo:** la bisección geométrica en [1.0001, 60] con tolerancia relativa 2·10⁻⁴ coincide con el texto. Los extremos finales tienen conteos 0 y > 0. La monotonía se comprueba sobre 40 puntos, como declara honestamente el texto. Los umbrales quedan cuantizados por la bisección, lo que explica valores repetidos idénticos (p. ej. 13.677… en dos filas de `thr_vs_mus.json`); es un artefacto inocuo.

---

## 6. Afirmaciones de la respuesta a los referís sobre el código

* R2.2: "0.37 ≤ L ≤ 4.3, η < 10⁻¹⁰" → correctas para R₀ ≤ 60, pero no trazables (M3). L = 4.43 en el caso R₀ = 3000 de la Sec. 6.2.
* R2.2: "los umbrales coinciden a 2·10⁻⁴ salvo los puntos iniciales de la Fig. 1 (< 10⁻³)" → **correcto** (2.5·10⁻⁴, 5.0·10⁻⁴ y 9.99·10⁻⁴). Las otras dos diferencias > 2·10⁻⁴, a† = 1.5 y solo seniors, se deben a que los valores antiguos estaban redondeados a 2 decimales.
* R2.3: refinamiento de grilla (0.063, orden 1, 1.82, 4.964/4.976/4.983, 1.92/1.88/1.86) → números correctos; interpretación de R₀,N^c, ver m1.
* "Other changes" (a): 0.47B* y 1.78B* → correcto (0.473 / 1.777).
* "Other changes" (b): "the code uses Newton's method" → correcto (`model.roots_near`).
* "Code. ... collected in the folder `codigo`" → existe y corre, pero solo después de corregir las rutas (M1). Contradice el "available from the corresponding author" del manuscrito (m7).

---

## 7. Archivos de esta revisión

* Chequeos independientes: `correcciones/revision_chequeos/chk_delta.py`, `correcciones/revision_chequeos/chk_pde_eig.py`, `correcciones/revision_chequeos/chk_eig3600.py`, `correcciones/revision_chequeos/chk_bounds.py`, `correcciones/revision_chequeos/chk_mc_seeds.py`
* Salidas: `correcciones/revision_chequeos/out_pde_eig.txt`, `correcciones/revision_chequeos/out_bounds_partA.txt`, `correcciones/revision_chequeos/out_bounds.txt`, `correcciones/revision_chequeos/out_mc_seeds.txt`
* Logs de la re-ejecución: `(clon temporal de la revisión, no versionado) work/repo/correcciones/codigo/log_*.txt`; figuras regeneradas en `(clon temporal de la revisión, no versionado) work/figs/figures/`
