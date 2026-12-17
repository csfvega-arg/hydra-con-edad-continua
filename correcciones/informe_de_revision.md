# Informe de revisión interna — manuscrito corregido y código

**Artículo:** *Non-local vital rate dynamics in a three-stage population* (`correcciones/manuscrito_corregido.tex`, commit `6bb285a`)
**Fecha:** 17 de diciembre de 2026

## Equipo y método

| Revisor | Modelo que corrió | Alcance | Informe completo |
|---|---|---|---|
| Matemático | Fable 5.1 (`claude-fable-5-1`, confirmado por la sesión) | Enunciados, demostraciones, cotas del apéndice, consistencia numérica, respuesta a los referís | `informe_revision_matematico.md` |
| Programador | Opus 5.5 | Lectura de todo el código, re-ejecución, reproducibilidad, chequeos independientes | `informe_revision_programador.md` |

Los dos trabajaron de forma independiente, sin ver el informe del otro y sin modificar el repo. Cada uno escribió código propio para recalcular los resultados clave. Los chequeos del programador están en `revision_chequeos/`. El coordinador comprobó directamente en el repo los hallazgos marcados con ✔ más abajo.

## Veredicto

**El manuscrito está en condiciones de reenviarse tras correcciones menores.** Ninguno de los dos revisores encontró errores matemáticos, bugs que afecten resultados, ni números falsos:

- Todas las demostraciones se rehicieron a mano y son correctas, incluidas las cotas nuevas del apéndice (A.4)–(A.11), que son el núcleo de la respuesta al referí 2.
- Todos los números del texto, las tablas y las leyendas (unos 45) se reprodujeron, por dos vías independientes entre sí.
- Los 7 scripts de `correcciones/codigo` y los 6 trabajos de `compute_data.py` reproducen exactamente las salidas versionadas, y las 8 figuras regeneradas son visualmente idénticas.
- Los cambios prometidos en la respuesta a los referís están todos en el manuscrito.

Lo que queda son dos lagunas de justificación en el texto, tres problemas de reproducibilidad del código y una serie de precisiones menores.

## Hallazgos mayores

### Manuscrito

**A1. Las hipótesis de los teoremas citados de Iannelli–Milner no se enuncian ni se verifican** (Prop. 2.2 y Teorema 4.1(b)).
- Con ψ(x)=x la mortalidad es solo localmente Lipschitz en la talla; la existencia global necesita la cota a priori de K(t), que se tiene pero no se dice.
- El principio de estabilidad linealizada suele requerir más que C¹ (derivada localmente Lipschitz, o C²).
- "Estable si todas las raíces tienen Re λ<0" presupone sup Re λ<0; es cierto aquí (finitas raíces en cada franja vertical) pero falta decirlo.
- Corrección: un párrafo que enuncie las hipótesis y muestre que se cumplen; si hace falta, reforzar la Asunción 2.1 a C² o C^{1,1}_loc, que el caso (2.5) cumple.
- Es el único punto del referí 1 (R1.4) atendido en la forma pero no del todo en el fondo. Ninguno de los revisores tuvo acceso al libro, así que la hipótesis exacta queda por contrastar.

**A2. "Rigorous up to rounding errors" dice algo más de lo probado** (Sec. 5.1, línea 422, y Conclusiones) ✔.
- η es una estimación heurística del error de cuadratura de I_S (diez veces el cambio al duplicar nodos), no una cota. Lo señalaron los dos revisores por separado.
- Corrección: decir "salvo redondeo y salvo la estimación del error de cuadratura", o acotar ese error rigurosamente (por ejemplo, evaluando ₁F₁ con mpmath a precisión controlada).
- Importa porque el referí 2 pidió precisamente estos controles.

### Código

**B1. Rutas absolutas en 6 scripts de `correcciones/codigo`** ✔.
- `/home/user/hydra-con-edad-continua` está fijo en los imports, y cuatro scripts escriben sus salidas en esa ruta (`timing_vs_weight.py:76`, `hopf_refinement.py:58`, `verif_char.py:144`, `verif_pde.py:58`).
- En otra máquina fallan, aunque el README dice "run from any folder".
- Corrección: derivar la raíz de `__file__`.

**B2. La cadena de figuras de la raíz no funciona como dice el README** ✔.
- `make_figs.py` lee de `figdata/`, que no existe, y escribe en `../figures`, fuera del repo. Los JSON están sueltos en la raíz.
- El README menciona un chequeo ₁F₁ con mpmath que no está en ningún script, y `sens.fd_all` nunca se llama.

**B3. Cuatro afirmaciones del manuscrito no tienen respaldo en ningún script o salida versionados.** Los revisores las recalcularon y todas se sostienen, pero hoy no son trazables:
- El rango "8 ≤ Ω ≤ 210, 0.37 ≤ L ≤ 4.3": las salidas versionadas solo llegan a Ω ≤ 128 y L ≤ 3.49 (recalculado: 205.7 y 4.26).
- El acuerdo 10⁻¹³ con ₁F₁ (recalculado: 4.2·10⁻¹⁴).
- La estabilidad para α = 0.3 y R₀ > 906: se evaluó con el conteo original no controlado y en un único R₀ = 3000, aunque el texto dice que toda afirmación de estabilidad usa el conteo controlado. Con el conteo controlado da 0 raíces en [906, 5000]. En R₀ = 3000 resulta L = 4.43, fuera del rango declarado.
- El chequeo por diferencias finitas de la Prop. 6.4.

## Hallazgos menores

**Texto**
- **Sec. 5.2:** "At every computed threshold … Im λ ∈ [14.58, 15.80]" vale solo para la Fig. 1; en la Tabla 2 hay Im λ = 3.58 (a† = 1.5). Escribir "at every threshold of Figure 1".
- **Sec. 5.3, coeficientes 1.92/1.88/1.86:** salen del ajuste con tres puntos (5.1, 5.25, 5.5), sin el 5.05 recién introducido; con los cuatro dan 1.94/1.89/1.87. Decir qué puntos se ajustan.
- **Sec. 5.3, R₀,N^c = 4.964/4.976/4.983:** son extrapolaciones del ajuste de amplitud², no los umbrales de Hopf del esquema discretizado, que son 4.974/4.985/4.991 (extrapolado: 4.9964 frente a R₀^c = 4.9967). La diferencia viene de la curvatura de A²(R₀). La conclusión supercrítica no cambia y de hecho se refuerza; conviene reportar los umbrales del esquema, también en la respuesta R2.3.
- **Sec. 6.2, Monte Carlo** ✔: los rangos citados (1054–1069 estables, Hydra adulta solo con R₀ ≥ 2.34) dependen de las semillas 0–2. Con las semillas 3–8 se obtienen 1059–1097 estables y un mínimo de R₀ = 2.21. Las conclusiones cualitativas se mantienen (Hydra juvenil nunca; Hydra adulta en 21–23 % de los estables). Redactar los rangos como propios de esas tres muestras o ampliar el muestreo.
- **Prop. 5.1:** está restringida al caso (2.5), pero la misma prueba da Δ(0) = K*(κ_φ + κ_ψ μ₁a₁) > 0 en general.
- **Sec. 6.1, Fig. 5:** el panel (b) usa α = 2 y el texto no lo dice.
- **Teorema 6.1:** falta R₀ > 1 en el enunciado.
- **Sec. 6.2:** "el mínimo R₀ se alcanza en α = β = 0" se presenta como numérico y es demostrable en una línea.
- **Tabla 2:** agregar la comparación de períodos a R₀ fijo (R₀ = 10: 1.67 frente a 1.59), que ya está en las salidas.
- **Errata, tras (4.8):** el corchete tiende a 0; lo que tiene el límite indicado es el cociente del corchete por λ.
- **Disponibilidad del código** ✔: el manuscrito dice "available from the corresponding author" y la respuesta a los referís dice que va en la carpeta `codigo`. Unificar.
- **Respuesta R1.3:** "278 → 227 palabras"; `wc -w` da 284 → 227.

**Código**
- `count_controlled.py`: `strip_ok` es trivial con ε = 0; falta comprobar que el conteo bruto sea casi entero, y un `count=None` produce `TypeError`.
- `pde.py:40`: la marca de tiempo está desfasada un paso (no afecta tasas ni períodos).
- Falta `requirements.txt`, y los tiempos de ejecución del README están desactualizados.
- `thresholds_controlled.py` no guarda Ω y L por umbral.

El detalle completo, con ubicación exacta y evidencia de cada punto, está en los dos informes individuales.

## Atención a los referís

| Referí | Puntos | Evaluación |
|---|---|---|
| 1 | R1.0–R1.7 | Todos atendidos. R1.4 queda parcial en el fondo (hallazgo A1). |
| 2 | R2.1–R2.6 | Todos atendidos. R2.2 está bien resuelto con las cotas del apéndice; queda el matiz de "rigorous" (A2). En R2.3 conviene precisar los umbrales discretos y los puntos del ajuste. |

Las tres referencias nuevas y la de Sierra et al. se verificaron por búsqueda bibliográfica y son correctas.

## Orden sugerido antes del reenvío

1. Corregir en el texto A1, A2 y los menores de las Sec. 5.2, 5.3 y 6.2 (Monte Carlo).
2. Corregir B1 y B2, y agregar a `codigo/` los scripts que respaldan B3 (pueden partir de `revision_chequeos/`).
3. Unificar la frase de disponibilidad del código entre manuscrito y respuesta.
4. Incorporar el resto de los menores y la errata.

## Lo que no se verificó

- Las hipótesis exactas de los teoremas 5.1 y 6.1 de Iannelli–Milner (sin acceso al libro).
- Las páginas de las referencias clásicas que no cambiaron.
- La compilación LaTeX: el entorno de revisión no tiene `pdflatex` ni la clase `aims.cls`; se revisaron el `.tex` y el PDF versionado.
