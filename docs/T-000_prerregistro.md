# Protocolo de Prerregistro Metodológico (`T-000`) — OP-2026-01

- **Estudio:** `OP-2026-01` — *Octahedron-Deformed 3D Pascal Pyramid: Critical Phase Transition, ACSV Asymptotics, and Modular Fractals*
- **Versión del protocolo:** `v1.0.0` — **CONGELADO** (Aprobado en Puerta Humana 1 el 2026-12-18)
- **Fecha:** 2026-12-18
- **Estudio padre:** `none` (estudio raíz — Oleada 0)
- **Especificación base:** [`docs/specs/RESEARCH_SPEC_00.md`](../../../docs/specs/RESEARCH_SPEC_00.md)

---

## 1. Pregunta Central y Definición Matemática Exacta (SSOT)

**Pregunta central:** ¿Qué transición de fase exacta gobierna el crecimiento, la positividad y la estructura modular ($\pmod p$) de la pirámide de Pascal 3D deformada por interferencia octaédrica al variar el parámetro $\alpha$ a través del umbral crítico $\alpha_c = 4$?

Sea $V_\alpha(i,j,k)$ el campo discreto sobre $(i,j,k) \in \mathbb{Z}_{\ge 0}^3$ (capa $n = i+j+k$), definido por:
- **Condición inicial y frontera:** $V_\alpha(0,0,0) = 1$, y $V_\alpha(i,j,k) = 0$ si $\min(i,j,k) < 0$.
- **Recurrencia exacta ($\gamma=1, \beta=0$):**
  $$V_\alpha(i,j,k) = V_\alpha(i-1,j,k) + V_\alpha(i,j-1,k) + V_\alpha(i,j,k-1) - \alpha\, V_\alpha(i-1,j-1,k-1).$$
- **Función generatriz racional:**
  $$G_\alpha(x,y,z) = \frac{1}{1 - (x+y+z) + \alpha xyz} = \frac{1}{1 - e_1(x,y,z) + \alpha e_3(x,y,z)}.$$
- **Forma explícita en suma alternada finita** (base para recálculo independiente en `T-030`):
  $$V_\alpha(i,j,k) = \sum_{r=0}^{\min(i,j,k)} (-\alpha)^r \frac{(i+j+k-2r)!}{r!\,(i-r)!\,(j-r)!\,(k-r)!}.$$

### Separación obligatoria de observables (Checklist Anti-Trampas #1)
1. **Suma de capa 1D:** $S_\alpha(n) = \sum_{i+j+k=n} V_\alpha(i,j,k)$, con generatriz univariada $G_\alpha(t,t,t) = (1 - 3t + \alpha t^3)^{-1}$.
2. **Diagonal central 3D ($n=3m$):** $C_\alpha(m) = V_\alpha(m,m,m)$, serie D-finita genuinamente tridimensional (distinta de $S_\alpha(n)$).
3. **Campo de signos por capa:** $P_\alpha(n) = |\{(i,j,k): n, V_\alpha>0\}|$, $M_\alpha(n) = |\{(i,j,k): n, V_\alpha<0\}|$ y ceros exactos.
4. **Soporte modular ($\pmod p$):** $N_{\alpha,p}(n) = |\{(i,j,k): i+j+k=n,\, V_\alpha(i,j,k) \not\equiv 0 \pmod p\}|$ y conteo acumulado $T_{\alpha,p}(N) = \sum_{n=0}^{N} N_{\alpha,p}(n)$.

---

## 2. Delimitación de Frontera (*Scoping Matrix*) y Novedad vs. Literatura Clásica

| Dimensión | *In-Scope* (`OP-2026-01`) | *Out-of-Scope* (excluido explícitamente) |
| :--- | :--- | :--- |
| **Operador** | Escalar $(\gamma=1, \beta=0, \alpha \in \mathbb{Z})$ en $\mathbb{Z}$ y $\mathbb{F}_p$; extensión analítica $d$-dimensional de $\alpha_c(d)$. | Canal dual $\beta \neq 0$ (`OP-2026-02`), operadores matriciales/cuánticos/tropicales (`OP-2026-03..13`), marco unificado (`OP-2026-FIN`). |
| **Aritmética** | Precisión arbitraria exacta (`int`, `Fraction`, `mod p`) en el motor y secuencias. Flotante solo en raíces/regresiones post-hoc. | Uso de `int64` o `float64` dentro de la recurrencia $V_\alpha$. |
| **Literatura clásica** | Identificar y citar con DOI verificado en `T-010`: positividad racional de $G_4$ (Szegő / Gillis–Reznick–Zeilberger / Kauers–Zeilberger / Scott–Sokal), ACSV en puntos cónicos (Pemantle–Wilson), Lucas/Kummer y $p$-automaticidad (Christol/Salon). | Presentar como propios teoremas clásicos de positividad racional o ACSV. |
| **Modulación $\alpha(n)$** | Estudio **estrictamente exploratorio** en horizonte finito ($n \le 80$) para primos y $\mu(n)$. | Cualquier afirmación, sugerencia o conjetura sobre la Hipótesis de Riemann o asintótica de Mertens. |

---

## 3. Hipótesis Confirmatorias y Criterios de Refutación (Congelar antes de `T-020`)

Todas las afirmaciones finales se etiquetarán estrictamente como **`[TEOREMA]`**, **`[COMPUTACIONAL]`** (con horizonte $N$ declarado) o **`[CONJETURA]`**.

| ID | Hipótesis confirmatoria | Categoría objetivo | Métrica cuantitativa | Umbral de confirmación | Criterio de refutación |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **H1** | **Bifurcación espectral de $S_\alpha(n)$ y ley dimensional $\alpha_c(d)=(d-1)^{d-1}$:** para $d=3$, $S_\alpha(n)=3S_\alpha(n-1)-\alpha S_\alpha(n-3)$ tiene bifurcación exacta en $\alpha_c=4$ con forma cerrada $S_4(n)=\frac{(3n+4)2^{n+1}+(-1)^n}{9} > 0$. Para $0 \le \alpha < 4$ la raíz dominante es real positiva simple ($S_\alpha(n)>0$); para todo $\alpha > 4$, el par conjugado $t_{1,2}=\rho e^{\pm i\theta}$ cumple estrictamente $|t_{1,2}| < |t_3|$ ($t_3^2=\rho^2+3/\alpha$, $0<\theta<\pi/3$), imponiendo oscilación infinita con envolvente $\rho(\alpha)^{-n}$. | `[TEOREMA]` + `[COMPUTACIONAL]` ($n \le 60$) | Exactitud simbólica (`SymPy`), error entero exacto de $S_\alpha(n)$ y tasa empírica $\|S_\alpha(n)\|^{1/n}$ vs. $\rho(\alpha)^{-1}$ en $\alpha \in \{-1,0,1,2,3,4,5,6\}$. | Demostración verificada en `SymPy`; 0 discrepancias enteras hasta $n=60$; desviación relativa de envolvente $< 2\%$ en el tramo final (fuera de ceros de fase) para $\alpha \in \{0,2,3,4,5,6\}$. | Cualquier discrepancia entera en $S_\alpha(n)$, contraejemplo a $|t_{1,2}|<|t_3|$ para $\alpha > 4$, o ausencia de cambios de signo en $S_\alpha(n)$ para $\alpha \in \{5,6\}$ en $n \le 60$. |
| **H2** | **Punto cónico 3D en $\alpha=4$, positividad y nucleación de signos en $\alpha > 4$:** en $\alpha=4$, $H(x,y,z)=1-e_1+4e_3=0$ tiene un punto cónico cuadrático aislado de signatura Lorentziana $(1,2)$ en $(1/2,1/2,1/2)$, donde el campo es no negativo ($V_4(i,j,k) \ge 0$) y la diagonal central escala como $C_4(m) \sim c \cdot 8^m \cdot m^{-1}$ (frente a $27^m m^{-1}$ en $\alpha=0$). Para todo $\alpha > 4$, nuclean entradas negativas ($M_\alpha(n)>0$) y $C_\alpha(m)$ cambia de signo. | `[TEOREMA]` (punto cónico) + `[COMPUTACIONAL]` ($n \le 60$, $m \le 20$) | Conteo exacto $M_\alpha(n)$ para $\alpha \in \{-1,\dots,6\}$; estabilidad de $c_m = m \cdot C_4(m) / 8^m$; primer nivel de nucleación $n_{\text{neg}}(\alpha)$ para $\alpha \in \{5,6\}$ y barrido fino $\alpha = 4 + \varepsilon$. | $M_\alpha(n)=0$ en todo $n \le 60$ para $\alpha \le 4$; $M_\alpha(n)>0$ y $\ge 1$ cambio de signo en $C_\alpha(m)$ para $\alpha \in \{5,6\}$; variación relativa de $c_m$ $< 5\%$ en $m \in [14,20]$ hacia constante $c > 0$. | Aparición de cualquier $V_\alpha(i,j,k)<0$ con $\alpha \le 4$; ausencia de nodos negativos para $\alpha=5$ en $n \le 60$; o deriva monótona no convergente de $m \cdot C_4(m)/8^m$. |
| **H3** | **Restauración modular exacta ($p \mid \alpha$) y salto de dimensión fractal ($p \nmid \alpha$):** para $p \in \{2,3,5,7\}$, el baseline $\alpha=0$ cumple $N_{0,p}(n)=\prod_r \binom{n_r+2}{2}$ y $D_{0,p}=\log_p\binom{p+2}{3}$. Si $p \mid \alpha$, $N_{\alpha,p}(n) \equiv N_{0,p}(n)$ exactamente para todo $n$. Si $p \nmid \alpha$, la interferencia rompe la factorización de Lucas y eleva el soporte acumulado $T_{\alpha,p}(N)$ y el exponente empírico $\hat{D}_{\alpha,p} > D_{0,p}$. | `[TEOREMA]` ($p \mid \alpha$ y $D_{0,p}$) + `[COMPUTACIONAL]` / `[CONJETURA]` ($N=256$) | Discrepancia exacta $\max_{n \le 256} |N_{\alpha,p}(n)-N_{0,p}(n)|$ para $p \mid \alpha$; cociente $T_{\alpha,p}(256)/T_{0,p}(256)$ y pendiente log-log $\hat{D}_{\alpha,p}$ en $n \in [16, 256]$ para $\alpha \in \{1,2,3,4\}$, $p \in \{2,3,5,7\}$. | Discrepancia exactamente $0$ para todos los pares con $p \mid \alpha$ (p. ej. $\alpha=4, p=2$; $\alpha=3, p=3$); para todos los pares con $p \nmid \alpha$: $T_{\alpha,p}(256) > T_{0,p}(256)$ y $\hat{D}_{\alpha,p} - D_{0,p} > 0.05$. | Cualquier discrepancia en $p \mid \alpha$; o existencia de un par con $p \nmid \alpha$ donde $\hat{D}_{\alpha,p} \le D_{0,p} + 0.01$ (en cuyo caso se documentará explícitamente la refutación parcial y el comportamiento observado). |
| **H4** | **Puerta de novedad combinatoria (OEIS):** las secuencias enteras candidatas de `OP-2026-01` ($C_\alpha(m)$ para $\alpha \in \{1..6\}$, $N_{\alpha,p}(n)$ para $p \nmid \alpha$, y conteos de nodos negativos) se auditan en OEIS vía VPN; al menos una familia resulta no registrada o aporta una caracterización nueva sobre el *Octet Truss*. | `[COMPUTACIONAL]` (auditoría `T-010`/`T-020`) | Conteo de coincidencias exactas en `oeis.org` vía `core/oeis_checker.py` para el catálogo completo de secuencias candidatas. | Registro reproducible (JSON con IDs `Axxxxxx` existentes y ausencias verificadas) con $\ge 1$ familia novedosa o caracterización inédita documentada. | Si el 100% ya existe en OEIS con idéntica interpretación combinatoria, se reenfoca el alcance del manuscrito hacia el análisis modular $D_{\alpha,p}$ y la unificación ACSV/geométrica antes de `T-199`. |

---

## 4. Rama Exploratoria Acotada (No Confirmatoria)

De acuerdo con la Fase 4 de `RESEARCH_SPEC_00.md`, se ejecutará una exploración descriptiva hasta horizonte $n = 80$ con $\alpha$ dependiente de la capa:
- **Experimento A (activación en capas primas):** $\alpha(n) = 4$ si $n$ es primo, $0$ en caso contrario.
- **Experimento B (interferencia de Möbius):** $\alpha(n) = 4\,\mu(n)$.

**Regla de honestidad y anti-sobreventa:** Esta sección no tiene hipótesis confirmatoria de asintótica infinita. Se reportan únicamente tasa de crecimiento empírica, cambios de signo y fracción de nodos negativos en $n \le 80$ comparados con los baselines constantes $\alpha=0$ y $\alpha=4$. Queda prohibida cualquier extrapolación hacia la Hipótesis de Riemann.

---

## 5. Baselines Justos, Invariantes Obligatorios y Reglas de Verificación

### Baselines exactos ($\alpha = 0$, verificación obligatoria en `T-015` y `T-030`)
1. $S_0(n) = 3^n$ para todo $n \ge 0$.
2. $C_0(m) = \frac{(3m)!}{(m!)^3}$ (`1, 6, 90, 1680, 34650, ...`).
3. Simetría exacta del grupo $S_3$: $V_\alpha(i,j,k)$ invariante bajo toda permutación de $(i,j,k)$.
4. Baseline modular Kummer–Lucas: $N_{0,p}(n) = \prod_r \binom{n_r+2}{2}$, con $N_{0,2}(n) = 3^{\operatorname{popcount}_2(n)}$ y dimensiones exactas $D_{0,2}=2.0$, $D_{0,3}=\log_3 10 \approx 2.0959$, $D_{0,5}=\log_5 35 \approx 2.2091$, $D_{0,7}=\log_7 84 \approx 2.2768$.

### Controles de integridad y reproducibilidad
- **Aritmética exacta obligatoria:** todo cálculo de $V_\alpha$, $S_\alpha$, $C_\alpha$, $M_\alpha$ y $N_{\alpha,p}$ emplea `int` de precisión arbitraria o reducción modular exacta `mod p` mediante `core/recurrence_engine.py` (con ventana deslizante $O(n^2)$).
- **Recálculo independiente en `T-030`:** la suma explícita en forma cerrada $V_\alpha(i,j,k) = \sum_{r=0}^{\min(i,j,k)} (-\alpha)^r \frac{(n-2r)!}{r!(i-r)!(j-r)!(k-r)!}$ servirá como oráculo independiente sin compartir código con el motor DP.
- **Inmutabilidad de umbrales:** ningún umbral de la tabla de la Sección 3 puede modificarse tras observar resultados de `T-020`. Todo resultado negativo, nulo o parcial se reporta íntegramente.

---

## 6. Criterio de Cierre — 🛑 Puerta Humana 1
Este protocolo se congela como `v1.0.0` (desbloqueando `T-010`) cuando se cumplan:
1. Revisión y aprobación explícita del usuario sobre `STUDY.md` y este documento.
2. Recepción de `REPORT_001_baseline_check.md` (ejecutado por el Agente Local) confirmando `pytest tests/test_core_invariants.py` al **100% PASS** y estado del proxy VPN para `T-010`.
