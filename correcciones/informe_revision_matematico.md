# Informe del revisor matemático

**Modelo del revisor (según `get_session`): `session_context.model` = `claude-fable-5-1`; `last_served_model` = `claude-fable-5-1`.**

Material revisado: `correcciones/manuscrito_corregido.tex` (y PDF, 28 págs.), `correcciones/respuesta_a_los_referis.tex`, el manuscrito original `Moreno_SanchezdelaVega_MBE.tex`, los dos informes de los referís, y las salidas `correcciones/codigo/out_*.txt/json`. Revisión de solo lectura: no se modificó nada del repo.

---

## 0. Método y alcance

- Rehíce **a mano** todas las derivaciones analíticas: equilibrio (Lema 3.2, Teorema 3.4), linealización (4.1)–(4.2), solución de la ecuación de autofunciones (4.9), sistema (4.10) y determinante (4.5), formas cerradas (4.7)–(4.8) y (A.1)–(A.3), identidad de Kummer, Proposición 5.1 (Δ(0)=ln R₀, decaimiento, principio del argumento), **todas las cotas del Apéndice** (A.4)–(A.11) incluida la demostración del criterio de muestreo, Teorema 6.1, Corolario 6.2, Proposición 6.4 (las tres sensibilidades) y Corolario 6.5.
- Escribí **código propio independiente** (no importa `model.py` ni nada del repo; cuadratura de Gauss–Jacobi con peso s^{μ_s} para I_S en lugar de la sustitución s=u³ de los autores; conteo por fase desenrollada en grilla densa en lugar del criterio de refinamiento de los autores; Newton propio; EDP propia por características) y recalculé: Δ por cuadratura directa de las definiciones (4.4) vs. formas cerradas, Δ(0), I_S vs. ₁F₁ de mpmath, raíces dominantes de la Tabla 3, R₀ᶜ(ρ=20), transversalidad, raíces en R₀=30, ρ_min a R₀=60, Tabla 2 completa, mínimos de la Fig. 3, caso a†=1.5, cotas Φ y L frente a los valores reales de |Δ−1| y |Δ'|, rangos de Ω y L, participación senior 0.614/0.606, fórmulas de sensibilidad por diferencias finitas, todos los números de la Sección 6.2 (R₀^(a), umbrales en μ_j, Fig. 8), un Monte Carlo propio, y tasas de crecimiento/período/ciclo límite de la EDP.
- Distingo explícitamente abajo **[VERIFICADO]** (rehecho por mí) de **[NO VERIFICADO / SOSPECHA]**.

---

## 1. Verificación de enunciados y demostraciones

### Sección 2 (modelo, buena postura)
- (2.8)–(2.9): supervivencia por tramos **[VERIFICADO]** (∫_{a₂}^{a} μ_s/(a†−σ)dσ = μ_s ln((a†−a₂)/(a†−a))).
- (2.10): b_A = μ_a e^{μ_j a₁}/(1−e^{−μ_a h}) = 4.04360 **[VERIFICADO]**.
- Asunción 2.1 ⇒ μ(·,x) ∈ C¹(ℝ₊; L¹_loc), b(·,x) ∈ C¹(ℝ₊; L^∞): correcto.
- **Proposición 2.2**: se apoya en [Iannelli–Milner, Thm 5.1] sin enunciar sus hipótesis. **[NO VERIFICADO]** (no tengo el libro). Observación matemática: con ψ(x)=x, μ(a,·) es solo *localmente* Lipschitz en la talla; la existencia global requiere una cota a priori de K(t), que aquí sí se tiene (b acotada ⇒ crecimiento a lo sumo exponencial de P y K). El texto dice "locally Lipschitz … uniformly in age" pero no cierra el argumento. Ver hallazgo **M1**.

### Sección 3 (equilibrio)
- Lema 3.2: R(x)=R₀φ(x)e^{−μ₁a₁ψ(x)}; R estrictamente decreciente por Asunción 3.1; K* único ⇔ R₀>1; K*=ln R₀/(1+μ₁a₁) **[VERIFICADO]**. K*(1.3)=0.22814 ✓.
- (3.4): J̃, Ã, S̃ (S̃ por sustitución u=(a†−a)/(a†−a₂): ∫₀¹u^{μ_s}du=1/(μ_s+1)) **[VERIFICADO]**.
- Teorema 3.4, Proposición 3.5 **[VERIFICADO]**; la observación 3.3 (K* independiente de pesos y de μ_s, a†) es correcta para toda ψ, φ de la Asunción 3.1.

### Sección 4 (linealización y ecuación característica)
- (4.1): ∂ₓμ = ψ'(K*)μ₁ =: κ_ψμ₁; ∂ₓb = (φ'/φ)(K*) b =: −κ_φ b **[VERIFICADO]**.
- (4.2): el término de natalidad usa ∫∂ₓb p* = −κ_φB*R(K*) = −κ_φB* **[VERIFICADO]**.
- (4.9): U = Π e^{−λa}[η₀ − κ_ψB*k₀G(a,λ)] resuelve U'+(λ+μ)U = −κ_ψμ₁B*Πk₀ **[VERIFICADO]** (sustitución U=Πe^{−λa}W ⇒ W' = −κ_ψB*k₀μ₁e^{λa}).
- (4.10) y (4.5): el determinante de [[1−Â₀₀, −(a₀₁+Â₀₁)],[−Â₁₀, 1−Â₁₁]] es exactamente Δ **[VERIFICADO]**. El argumento "U≢0 ⇔ (η₀,k₀)≠0" es correcto.
- Corolario 4.2 (invariancia por reescalado): Â₁₀→cÂ₁₀, (a₀₁+Â₀₁)→(a₀₁+Â₀₁)/c, Â₀₀ y Â₁₁ invariantes **[VERIFICADO]**.
- Formas cerradas (4.7)–(4.8) y Apéndice (A.1)–(A.3) **[VERIFICADO]** a mano y numéricamente: Δ por cuadratura directa de (4.4) coincide con la forma cerrada en 5 cifras (p.ej. λ=−0.5+14.7i: cerrada −0.340619+0.031693i, directa −0.340648+0.031680i, diferencia = error de la regla del punto medio). I_S por Gauss–Jacobi coincide con (T/(μ_s+1))e^{−λa†}₁F₁(μ_s+1;μ_s+2;λT) de mpmath en 15 cifras. Identidad de Kummer M(a,b,z)=Γ(b)/(Γ(a)Γ(b−a))∫₀¹e^{zs}s^{a−1}(1−s)^{b−a−1}ds con a=μ_s+1, b=μ_s+2 ⇒ factor μ_s+1 ✓.
- **Teorema 4.1(b)**: cita [Iannelli–Milner, Thm 6.1]. **[NO VERIFICADO]**. Dos observaciones: (i) "estable si todas las raíces tienen Re λ<0" requiere en realidad sup Re λ<0; esto se cumple porque Δ→1 uniformemente en franjas verticales (núcleos de soporte compacto y variación acotada ⇒ hay finitas raíces en toda franja), pero el manuscrito no lo dice; (ii) el principio de estabilidad linealizada suele requerir regularidad algo mayor que C¹ en la talla (derivada localmente Lipschitz) para que el resto no lineal sea o(‖u‖) de manera uniforme; con ψ, φ ∈ C¹([0,∞)) solamente, conviene verificar la hipótesis exacta del teorema citado o pedir C². Ver **M1**.

### Sección 5 (Proposición 5.1 y método numérico)
- Δ entera, Δ(λ̄)=Δ(λ)‾, Δ(0)=B*v(1+μ₁a₁)=K*(1+μ₁a₁)=ln R₀ **[VERIFICADO]** (numéricamente Δ(10⁻⁷)=1.60943878 vs ln 5=1.60943791). Para ψ, φ generales la misma cuenta da Δ(0)=K*(κ_φ+κ_ψμ₁a₁)>0, de modo que la proposición podría enunciarse sin restringirse a (2.5) (sugerencia, no error).
- Decaimiento Δ→1 en Re λ≥0 y el argumento de la semi-circunferencia **[VERIFICADO]**.
- Convención del número de rotación: N = −(1/π)[Δarg de Δ(iω) en ω∈[0,∞)] = −(winding de ω↦Δ(iω), ω∈ℝ) **[VERIFICADO]** (orientación: la región Re λ>0 queda a la derecha de la recta recorrida hacia arriba).

### Apéndice: cotas para el conteo (lo nuevo de la revisión) — **[VERIFICADO íntegramente]**
- (i) Decaimiento. Para Re λ≥0: |λ+m|,|λ+μ_a|≥|λ|; |1−E|≤1+e^{−ma₁}; |1−e^{−(λ+μ_a)h}|≤1+e^{−μ_ah}. La integración por partes para el término senior: ∫e^{−λ(t−s)}w dt = e^{−λ(a₂−s)}w(a₂)/λ + (1/λ)∫e^{−λ(t−s)}w'dt, con |·|≤1/|λ|+(1/|λ|)∫|w'| = 2/|λ| (w monótona de 1 a 0, absolutamente continua incluso si μ_s<1; a₂−s≥0 para s≤a₁) ✓. Las compensaciones gÂ₀₀=λ⁻¹(1−e^{−λa₁})F/F(0), gE=e^{−ma₁}λ⁻¹(1−e^{−λa₁}), gI_S=λ⁻¹(e^{λa₁}I_S−I_S) ✓. Constantes c₀₀, c₁₀, c₁₁ y e₁₁ en (A.4)–(A.5) ✓. La descomposición Δ−1 = −Â₀₀−Â₁₁+Â₀₀Â₁₁+B*Â₁₀(1+μ₁gÂ₀₀) ✓ y Φ en (A.6) ✓, Φ decreciente ✓.
- (ii) Lipschitz. Cada transformada es ∫e^{−λτ}×(núcleo≥0), τ≥0 (para Â₀₁, Â₁₁: e^{−λa}G(a,λ)=μ₁∫₀^{a∧a₁}e^{−λ(a−s)}ds) ✓. |Â₀₀'|≤a₁+s_A (edad media de reproducción) ✓; |Â₀₁|≤B*μ₁a₁, |Â₀₁'|≤B*μ₁a₁(a₁/2+s_A) ✓ (∫₀^{a₁}(a−s)ds=aa₁−a₁²/2); q₀, q₁ en (A.8) ✓; L en (A.9) con |1−Â₀₀|≤2, |a₀₁+Â₀₁|≤B*(1+μ₁a₁), B*v=K* ✓.
- (iii) Criterio de muestreo. t_k∈[0,δ_k] por Lipschitz; Lt_k<d_k y L(δ_k−t_k)<d_{k+1} ⇔ Lδ_k<d_k+d_{k+1}; en cada disco el argumento varía menos de π/2 ⇒ cambio total en (−π,π) ⇒ coincide con el valor principal ✓. Cota inferior |Δ|≥(d_k+d_{k+1}−Lδ_k)/2>Lε y extensión a la franja 0≤x≤ε ✓. Fórmula (A.11) ✓ (la cola aporta −Arg Δ(z_n) porque |Δ−1|<1 en la cola).
- Validación numérica de las cotas (mi código): en 6 juegos de parámetros extremos (p.ej. R₀=60, α=5, ρ=60; α=β=0; a†=1.5), max|Δ−1|/Φ sobre semicírculos |λ|=r fue 0.42–0.57 y max|Δ'|/L sobre el eje imaginario fue 0.40–0.50: **las cotas se cumplen con margen ≈2 y no son vacuas**.
- El criterio implementado "Lδ_k+2η ≤ 0.45|Δ(iω_k)|" implica (A.10) con ε=0 (de hecho implica que toda la imagen del intervalo está en un disco de radio 0.45d_k centrado en Δ(iω_k)) ✓. Rangos declarados: recalculé Ω=205.7 para (R₀=60, ρ=40, μ_s=12) y L=4.16 para (R₀=60, ρ=40, μ_s=0.5): consistentes con "8≤Ω≤210", "0.37≤L≤4.3".

### Sección 6 (Hydra y sensibilidades) — **[VERIFICADO]**
- (6.2): ∂P*/∂μ_s = K*∂S̃[(α−ρ)J̃+(β−ρ)Ã]/v² con ∂S̃/∂μ_s=−S̃/(μ_s+1) ✓; signo de ∂B*, ∂S* ✓; límite μ_s→∞ ✓; Corolario 6.2 (b),(c) ✓ (igualdad ρ=ρ_c con ρ≥max{α,β} fuerza α=β=ρ).
- Proposición 6.4: identidad ∂ln P* = ∂ln K* − Cov_f(δ,w)/w̄ ✓; ∂_m ln J̃=−τ̄_J, ∂_m ln Ã=∂_m ln S̃=−a₁ ✓; (b) ∂_{μ_j}m=c ✓, Cov de variable bivaluada ✓; (c) δ_A=a₁cμ₁s_A−s_A=−cs_A ✓, δ_S=−h+cμ₁a₁s_A ✓. **Confirmado por diferencias finitas** (F fija) en tres juegos de parámetros con coincidencia a 6 decimales (p.ej. (1,1,20,R₀=4): fórmula (0.105087, −0.175484, 0.019278) = numérico).
- Corolario 6.5: (a) w̄−(1−f_J)(w̄_AS−α)=α≥0 ✓ ⇒ término ≤cf_J(a₁−τ̄_J)<ca₁ ✓; (b) δ_J>0>δ_A>δ_S (δ_A−δ_S=h−s_A>0) ✓, Chebyshev ✓, diferencia de dos medias ≤δ_J−δ_S<h ✓. Umbrales e^{s_A/h}=1.620, e^{1+μ₁a₁}=3.158 ✓.
- Afirmación "el mínimo R₀^(a) sobre todos los pesos se alcanza en α=β=0": presentada como numérica, pero es **demostrable en una línea** porque f_i no dependen de los pesos y −Cov/w̄ = Σf_iδ_i − Σ(w_if_i/w̄)δ_i es máxima cuando la media ponderada por w_if_i/w̄ se concentra en S (δ_S mínimo). Sugiero agregarlo (ver m8).

---

## 2. Consistencia interna: números recalculados de forma independiente

| Cantidad (ubicación) | Manuscrito | Mi recálculo | Estado |
|---|---|---|---|
| b_A (Tabla 1) | 4.0436 | 4.04360 | ✓ |
| K*(1.3), θ (Cor. 6.2, Fig. 5) | 0.2281, 0.5414 | 0.228143, 0.541384 | ✓ |
| ρ_c Fig. 5 (a),(b),(c-d) | 1.46, 2.46, 2.83 | 1.4586, 2.4586, 2.8345 | ✓ (ver m4: (b) usa α=2) |
| s_A, a₁+s_A | 0.1448, 0.445 | 0.144754, 0.444754 | ✓ |
| (a†−a₂)/(μ_s+1) | ≈0.059 | 0.05882 | ✓ |
| Tabla 3, Re λ₁ (R₀=3,4,4.5,5.5,6,7) | −0.3743, −0.1491, −0.0678, 0.0588, 0.1095, 0.1939 | −0.37425, −0.14908, −0.06777, 0.05879, 0.10950, 0.19386 | ✓ |
| Tabla 3, períodos raíz | 0.4301…0.4237 | 0.43010, 0.42753, 0.42663, 0.42524, 0.42468, 0.42375 | ✓ |
| R₀ᶜ(ρ=20), Im λ, dReλ/dR₀ | 4.997, 14.75, ≈0.13 | 4.99653 (Re λ=0 por brentq), 14.7533, 0.1258 | ✓ (4.9967 del código es el extremo superior de la bisección; diferencia 3×10⁻⁵ relativa) |
| Cambio de dominancia (Fig. 2) | entre 1.45 y 1.50 | a 1.45 domina raíz real −1.146 (par −1.204); a 1.50 domina el par −1.154 (real −1.311) | ✓ |
| Pares en Re λ>0 a R₀=30 | 3 | conteo 6; raíces 0.749+15.08i, 0.047+24.58i, 0.025+5.15i | ✓ |
| ρ_min a R₀=60 (α=1,3,5) | 7.42, 14.24, 21.27 | conteo 0 en ρ=7.3/14.1/21.1, 2 en ρ=7.5/14.4/21.4 | ✓ |
| Fig. 3 mínimos | 7.51 (ρ=10,μ_s=1), 4.37 (20,2), 3.33 (40,3) | 7.5086, 4.3741, 3.3306 | ✓ |
| ρ=10, μ_s≥7: estable hasta 60 | sí | conteo 0 en R₀=60, μ_s=7 | ✓ |
| a†=1.5: R₀ᶜ, período en R₀=10 | 6.72, ≈1.67 | 6.7160, 1.6706 | ✓ |
| Participación senior ρS̃/v (R₀=2, 5) | 0.614, 0.606 | 0.61406, 0.60584 | ✓ |
| Tabla 2 completa (ρ, participación, R₀ᶜ, período) | — | 0.443/9.511/0.408; 0.614/4.997/0.426; 0.761/5.998/0.442; 0.827/6.716/1.754; 0.614/4.313/0.415; 0.614/12.838/0.437; 0.614/54.789/1.382 | ✓ todas |
| R₀^(a)(ρ=5,10,20,60) | 22.5, 5.61, 3.22, 2.31 | 22.514, 5.614, 3.2205, 2.3106 | ✓ |
| R₀^(a) solo seniors / solo adultos | 1.98 / 10.54 | 1.97696 / 10.5362 | ✓ |
| Hydra en μ_j (β=ρ=1; α=0, 0.05, 0.3) | 42.2, 61.5, 906 | 42.242, 61.527, 906.43 | ✓ |
| Fig. 8: P*(base), máx. en μ_a, rango en μ_s | 0.509→0.517 (μ_a≈2.2, +1.6%); 0.243→0.772 | 0.50933→0.51726 (μ_a=2.208, +1.56%); 0.24290→0.77239 | ✓ |
| EDP R₀=5.5, N=900: tasa, período | 0.0616, 0.4253 | 0.0616, 0.4253 (mi solver) | ✓ |
| EDP R₀=4.0, N=900 | −0.1461 | −0.1461 | ✓ |
| Ciclo R₀=5.5: B/B* | 0.47–1.78 (N=1800) | 0.466–1.792 (N=900, mío) vs 0.466–1.792 (N=900, out_hopf) | ✓ coherente con O(Δa) |
| Monte Carlo (signos, sin estabilidad, semilla propia) | Hydra μ_j: ninguno; μ_a solo con R₀≥2.34 | 0 casos en μ_j sobre 1500; mín. R₀ con Hydra en μ_a = 2.41 | ✓ consistente |
| Abstract: 278→227 palabras (carta R1.3) | | 284→227 (`wc -w` sobre el .tex; 278 plausible según cómo se cuente) | ✓ |
| Carta R2.2: umbrales coinciden a 2×10⁻⁴ salvo inicios de curva (<10⁻³) | | out_thresholds: máx. dif. rel. 9.99×10⁻⁴ (fila inicial Fig. 1) | ✓ |
| Numeración citada en la carta (Thm 3.4, 4.1, Cor 4.2, Prop 5.1, Thm 6.1, Cor 6.2, Rem 6.3, Prop 6.4, Cor 6.5; (4.4)–(4.8) sin cambio; (A.4)–(A.11); Tabla 2 nueva, Tabla 3 EDP) | | coincide con el .tex y el PDF | ✓ |
| Bibliografía nueva (Greenman–Chou PRE 93 012112; Menale–Venturino CAM 43 art. 216; Bondesan et al. Nonlinearity 38 075026; Sierra et al. Sci. Adv. 11 eadw0685) | | confirmada por búsqueda web | ✓ |

No encontré ningún número del texto, tablas o leyendas que no reproduzca.

---

## 3. Hallazgos

### Críticos (errores matemáticos o afirmaciones falsas)
**Ninguno.** No encontré errores en ningún enunciado ni demostración, ni afirmaciones numéricas falsas.

### Mayores

**M1. Proposición 2.2 y Teorema 4.1(b) descansan en dos citas cuyas hipótesis no se enuncian ni se verifican (Sec. 2, párrafo tras Prop. 2.2; Sec. 4, prueba de Thm 4.1 (b)).**
Problema: (a) Con ψ(x)=x, la mortalidad es solo localmente Lipschitz en la talla; el texto afirma "locally Lipschitz … uniformly in age" pero no dice por qué eso basta para existencia *global* (hace falta la cota a priori de K(t), que sí se tiene porque b≤R₀‖b₀‖_∞). (b) El principio de estabilidad linealizada de [IM17, Thm 6.1] se invoca para ψ, φ ∈ C¹ únicamente; en la mayoría de las formulaciones se necesita que la no linealidad sea C¹ con derivada (localmente) Lipschitz, o C², para que el resto sea o(‖u‖_{L¹}) uniformemente. (c) "Estable si todas las raíces tienen Re λ<0" presupone sup Re λ<0; es cierto aquí (Δ→1 uniformemente en franjas verticales, luego hay finitas raíces en cualquier franja), pero debe decirse.
Sugerencia: enunciar en una frase las hipótesis de [IM17, Thm 5.1 y 6.1] y mostrar que se cumplen (cota a priori de K; si hace falta, reforzar la Asunción 2.1 a ψ, φ ∈ C²([0,∞)) o C^{1,1}_loc, que (2.5) cumple), y añadir la observación sobre finitud de raíces en franjas (se deduce de (A.6) extendida a Re λ≥−c o de Riemann–Lebesgue). *Clasificación: laguna de justificación, no error; un referí de análisis la pedirá.*

**M2. "Rigurosa salvo errores de redondeo" sobreestima ligeramente lo probado (Sec. 5.1, párrafo del método; Conclusiones).**
Problema: η es una *estimación a posteriori heurística* del error de cuadratura de I_S (10× el cambio al duplicar nodos), no una cota; además las constantes L (momentos v₁, q₀, q₁) y Φ se calculan numéricamente. El procedimiento es, por tanto, "riguroso salvo redondeo **y salvo la estimación del error de cuadratura de I_S**". Sugerencia: o bien decirlo así, o bien acotar rigurosamente el error de I_S (p.ej. evaluar ₁F₁ con mpmath a precisión controlada, o usar la cota clásica de Gauss–Jacobi), con lo cual la frase actual sería exacta. Dado que R2.2 pedía precisamente controles, conviene cerrar este punto.

### Menores

**m1. Teorema 4.1 / Proposición 5.1: generalidad inconsistente.** Thm 4.1 vale para ψ, φ generales, pero Prop. 5.1 se restringe a (2.5) solo para Δ(0)=ln R₀. La misma prueba da Δ(0)=K*(κ_φ+κ_ψμ₁a₁)>0 en general; conviene enunciarlo así (fortalece "λ=0 nunca es raíz" para toda la clase).

**m2. Sec. 5.2, afirmación "At every computed threshold … Im λ∈[14.58,15.80]".** Es cierta para los umbrales de la Fig. 1 (μ_s=4.1), pero no para la Fig. 3 ni la Tabla 2 (p.ej. Im λ=3.58 en a†=1.5; 7.49 para α=ρ=0). Escribir "at every threshold of Figure 1".

**m3. Sec. 5.3, coeficientes 1.92/1.88/1.86.** Según `hopf_refinement.py`, estos ajustes usan solo los puntos R₀∈{5.1,5.25,5.5} (los de la Fig. 4c), excluyendo 5.05, que es el más cercano a R₀ᶜ y acaba de introducirse en la frase anterior; con los cuatro puntos salen 1.94/1.89/1.87. Indicar qué puntos se ajustan (la leyenda de la Fig. 4 sí lo hace).

**m4. Sec. 6.1, texto de la Fig. 5.** Se dan solo β y ρ_c por panel; el panel (b) usa α=2 (ρ_c=2.46 no sale con α=1: daría 1.92). Explicitar los tres pesos por panel en el texto (la figura los muestra).

**m5. Definición de R₀ᶜ y bisección (Sec. 5.1).** La bisección sobre un conteo no monótono localiza *un* cruce; la verificación en 40 valores de R₀ está bien explicada. Sugiero añadir que la condición "conteo 0 en todos los puntos de la grilla por debajo" se cumplió para los 145 umbrales (está en `out_thresholds_controlled.json`, `monotone: True`), para que el lector no lo tome como afirmación genérica.

**m6. Sec. 6.1, Teorema 6.1.** Añadir R₀>1 en el enunciado (está solo en el preámbulo de la sección) y, en el Corolario 6.2(a), el caso límite m→0 para τ̄_J∈(0,a₁/2) (si μ_j=μ₁=0, τ̄_J=a₁/2).

**m7. Apéndice (iii), frase "the argument changes by less than π/2 on each piece".** Correcta pero conviene precisar "respecto del centro del disco correspondiente"; así queda claro por qué el cambio total está en (−π,π).

**m8. Sec. 6.2: "Over all weights, the smallest R₀ with a Hydra effect in adult mortality is attained for α=β=0".** Presentada como observación numérica, es un hecho demostrable en una línea (los f_i no dependen de los pesos; el término composicional es una diferencia de dos medias de δ, máxima al concentrar el peso en S). Incluirlo refuerza la Sección 6.2 sin costo.

**m9. Interpretación (Sec. 5.2).** "Changing a† changes both the timing and the senior contribution": la Tabla 2 responde bien a R2.3, pero en el bloque inferior, a†=1.5 cambia simultáneamente ρ (6.67) y R₀ᶜ (54.8), por lo que la comparación de períodos en el cruce no es a R₀ fijo. Agregar la comparación de períodos a R₀ fijo (p.ej. R₀=10, que `out_timing_vs_weight` ya tiene: 1.67 vs 1.59) haría la conclusión más robusta.

**m10. Tabla 1.** "μ_s … varied in Figure 3 and Section 6": también varía a† en la Tabla 2; agregar "a† varied in Table 2".

### Erratas

**E1. Sec. 4, párrafo "Closed forms", tras (4.8):** "the bracket multiplying α/λ in Â₁₁ is replaced by its limit −d/dm[(1−e^{−ma₁})/m]". El corchete tiende a 0; lo que tiene ese límite es (corchete)/λ. Escribir "the quotient of the bracket by λ is replaced by its limit".

**E2. Sec. 5.1:** "(ten times the change produced by doubling the number of quadrature nodes; η<10⁻¹⁰ in all cases)": las salidas dan η≤1.0×10⁻¹¹; "<10⁻¹⁰" es correcto pero holgado. Sin cambio obligatorio.

**E3. Sec. 5.2, Tabla 2, encabezado:** "ρS*/K*" y leyenda "evaluated at R₀=2" están bien; sugiero poner "(R₀=2)" en el encabezado de la columna para que la tabla sea autocontenida.

**E4. Leyenda Fig. 4(c):** "the dashed curve is 1.88√(R₀−R₀ᶜ), fitted to the three points closest to R₀ᶜ" — correcto para los puntos de la figura (5.1, 5.25, 5.5); ver m3 para el texto.

**E5. Carta de respuesta, R1.3:** "from 278 to 227 words": `wc -w` da 284→227; irrelevante, pero si se cita un número conviene que sea el del recuento usado.

**E6. Carta, R2.2:** "(A.5)–(A.6)" para Φ y "(A.9)" para L, "(A.10)", "(A.11)": coinciden con el .tex ✓ (sin errata).

No encontré palabras repetidas, "an unique", ni la frase "converge, with first order" (ya corregida).

---

## 4. Atención a los referís, punto por punto

### Referí 1
| Punto | Pedido | Estado en el manuscrito | Evaluación |
|---|---|---|---|
| R1.0 | Presentación más clara y concisa | Secciones 2–4 reorganizadas (Asunción 2.1, Prop. 2.2, (E), Asunción 3.1, Thm 3.4, Thm 4.1 + esquema de prueba + prueba al final, Cor. 4.2, Prop. 5.1 movida), frases de transición al final de Secs. 3 y 4 | **Atendido.** El paper sigue siendo largo (28 págs.) y la Sec. 5 es densa; aceptable. |
| R1.1 | Sin fórmulas en el abstract | Abstract sin símbolos | **Atendido.** |
| R1.2 | R₀ solo si es comprensible | "net reproduction number" en palabras | **Atendido.** |
| R1.3 | Abstract más corto | 227 palabras | **Atendido.** |
| R1.4 | Asunciones de regularidad + Prop. de existencia/unicidad | Asunción 2.1 (incluye las clases C¹(ℝ₊;L¹_loc) y C¹(ℝ₊;L^∞) pedidas), Prop. 2.2 | **Atendido en forma; parcialmente en fondo** (ver M1: la Prop. 2.2 sigue siendo una cita sin verificación de hipótesis). |
| R1.5 | Asunción de monotonía + Teorema (p*,K*,B*) con ecuaciones de equilibrio | Asunción 3.1 con ∂ₓμ≥0, ∂ₓb≤0 y límites; ecuaciones (E); Thm 3.4 | **Atendido.** |
| R1.6 | Linealizar en general; Teorema con Δ y estabilidad; Corolario de reescalado; prueba al final | (4.1)–(4.2) con κ_ψ, κ_φ; Thm 4.1; Cor. 4.2; prueba al final; frase hacia Sec. 5 | **Atendido.** (Los autores mantienen la forma μ₀+μ₁ψ(x), lo cual es legítimo porque la necesitan para las formas cerradas; la respuesta lo explica.) |
| R1.7 | Mover Prop. 4.1 a Sec. 5 | Prop. 5.1 | **Atendido.** |

### Referí 2
| Punto | Pedido | Estado | Evaluación |
|---|---|---|---|
| R2.1 | Qué agrega la estructura continua vs. compartimental; modelos cinéticos (3 refs); relación con (2.7) | Dos párrafos nuevos en la Introducción; 3 referencias con datos bibliográficos correctos (verificados) | **Atendido.** La descripción de los tres trabajos es prudente y correcta en lo que pude contrastar. |
| R2.2 | Control de truncamiento en frecuencia, del cambio de argumento entre muestras, raíces cerca del eje; si no, presentar como estimaciones | Cotas explícitas (A.4)–(A.11) **correctas** (verificadas analítica y numéricamente), muestreo en el eje con ε=0, criterio de refinamiento, umbrales presentados como estimaciones, "certified" eliminado | **Atendido y bien resuelto.** Queda el matiz de M2 ("rigurosa salvo redondeo" debería incluir el error de cuadratura estimado). |
| R2.3a | Calificar "Hopf supercrítica" en todo el manuscrito | Abstract, Intro (ii), Sec. 5.3, Conclusiones: "consistent with a supercritical…", "numerical observation, not a proven result" | **Atendido** (greps de "supercritical" confirman que no queda ninguna afirmación sin calificar). |
| R2.3b | Refinamiento de grilla de amplitudes | Párrafo en 5.3 con N=900/1800/3600, R₀,Nᶜ→R₀ᶜ, coeficientes | **Atendido** (ver m3 sobre qué puntos se ajustan). |
| R2.3c | Variar duración manteniendo la contribución ponderada | Tabla 2 (nueva) y párrafo; frase "must arise from the timing" suavizada | **Atendido**; números verificados. Ver m9 para hacerlo más contundente. |
| R2.4 | Alcance del criterio Hydra (forma común, umbral dependiente de ψ, φ); abstract con "ρ>0" | Abstract, Intro (iii), Rem. 3.3, Cor. 6.2(a), Rem. 6.3, Conclusiones | **Atendido** con precisión. |
| R2.5 | Perspectivas futuras | Último párrafo de Conclusiones, (a)–(c) | **Atendido.** |
| R2.6 | Erratas | Tres entradas bibliográficas completadas, "converge, with"→"at", dos números corregidos (0.47/1.78; Newton en vez de SciPy root) | **Atendido**; quedan las erratas E1–E3 de este informe. |

**Puntos mal o parcialmente atendidos:** ninguno sustancialmente mal atendido. Parcial: R1.4 en el fondo (M1) y el matiz de R2.2 sobre la palabra "rigorous" (M2).

---

## 5. Claridad, sobreinterpretación, bibliografía

- **Sobreinterpretación:** el manuscrito ahora es cuidadoso. Las únicas frases que un referí exigente podría marcar son "rigorous up to rounding errors" (M2) y "every computed threshold" (m2). La atribución del cambio de modo a la duración del estadio senior (Tabla 2) está adecuadamente acotada con "within this comparison".
- **Hopf:** transversalidad (dRe λ/dR₀=0.126>0) y simplicidad del par en el cruce están verificadas numéricamente; llamar "Hopf" al cruce es estándar, y el tipo queda explícitamente sin probar. Correcto.
- **Bibliografía:** las tres referencias nuevas y la de Sierra et al. (Sci. Adv. 11, eadw0685, 2025) son correctas. No verifiqué las páginas de las referencias clásicas no modificadas.
- **Código de la revisión:** las salidas `out_*.txt` reproducen todos los números citados; `thresholds_controlled.py` no registra Ω y L por umbral (solo `verif_counts_sec6` lo hace), por lo que el rango "8≤Ω≤210, 0.37≤L≤4.3" no es trazable directamente desde las salidas, aunque mis recálculos lo hacen plausible (Ω=205.7 y L=4.16 en casos extremos de la Fig. 3). Sugerencia: guardar Ω y L en el JSON de umbrales.

---

## 6. Veredicto global

**Aceptar con correcciones menores.** No encontré errores matemáticos ni afirmaciones numéricas falsas: todas las demostraciones (incluidas las nuevas cotas del Apéndice, que son el núcleo de la respuesta a R2.2) son correctas y todos los números del texto, tablas y leyendas se reproducen con código independiente. Las respuestas a ambos referís son correctas y los cambios prometidos están efectivamente en el manuscrito. Las dos observaciones mayores (M1: hipótesis de los teoremas citados de Iannelli–Milner y finitud de raíces en franjas; M2: alcance exacto de "riguroso") son lagunas de justificación/redacción que se resuelven con un párrafo cada una, no cambios de fondo. Recomiendo incorporar M1, M2, m1–m4 y E1 antes del reenvío.
