---
study_id: "OP-2026-01"
slug: "deformed_pascal"
title: "Octahedron-Deformed 3D Pascal Pyramid: Critical Phase Transition, ACSV Asymptotics, and Modular Fractals"
status: publicado_congelado            # idea | borrador | en_curso | en_revision | publicado_congelado
created_at: "2026-12-17"
parent_studies:
  - id: "none"
    doi: "none (root study)"
    git_tag: "v0.1-baseline"
    evidence_paths: []
ip_policy: publicacion_defensiva   # publicacion_defensiva | evaluar_antes_de_publicar
target_github_repo: "jlcostumero/Octet-Pascal-Deformed"
shared_core_modules:
  - "core/__init__.py"
  - "core/recurrence_engine.py"
  - "core/oeis_checker.py"
publication_registry:
  published_date: "2026-12-21"
  github_repo: "https://github.com/jlcostumero/Octet-Pascal-Deformed"
  github_release_tag: "v1.0.0"
  zenodo_concept_doi: "10.5281/zenodo.25465861"
  zenodo_version_dois:
    v1.0.0: "10.5281/zenodo.25465862"
    v1.0.1: "10.5281/zenodo.25466200"
  orcid: "0009-0009-6913-6954"
  airr_case_id: "SUB-145CEDF41108DC31"
  airr_status: "under_review"
  airr_pdf_sha256: "f2f0c0a76f495a4a243b72c9d587161b7da0830562520cb82994058214c0b6a3"
  airr_ark_or_url: "https://submit.airr.science/case/SUB-145CEDF41108DC31"
  secret_key_file: "airr_OP-2026-01.secret"     # IGNORADO por Git (*.secret)
---

# OP-2026-01 — Octahedron-Deformed 3D Pascal Pyramid: Critical Phase Transition, ACSV Asymptotics, and Modular Fractals

> **Ficha de entrada única para agentes (Antigravity / Agente Local).**
> Lee [`AGENTS.md`](../../AGENTS.md) (reglas globales del programa) + este archivo + [`estado.md`](estado.md). **No modifiques estudios con estado `publicado_congelado`.**

## 1. Pregunta Científica y Motivación

¿Cómo transforma la interferencia octaédrica escalar de intensidad $\alpha$ en la celosía dirigida del *Octet Truss* 3D —definida por la función generatriz racional $G_\alpha(x,y,z) = (1 - (x+y+z) + \alpha xyz)^{-1}$— el régimen asintótico de la suma de capa $S_\alpha(n)$ y de la diagonal central 3D $C_\alpha(m) = V_\alpha(m,m,m)$ alrededor del umbral crítico $\alpha_c = 4$, así como la estructura fractal y dimensión de escalado $D_{\alpha,p}$ de sus residuos módulo $p$?

**Papel en el programa (`Oleada 0 — Tronco`):**
Estudio raíz independiente que fija la notación base, audita rigurosamente la frontera entre resultados clásicos de combinatoria analítica/positividad racional (Szegő, Gillis–Reznick–Zeilberger, Pemantle–Wilson ACSV, Kummer–Lucas) y patrones novedosos verificados con aritmética exacta y OEIS, y acuña el primer Concept DOI del programa.

## 2. Alcance Estricto (*Scoping Matrix*)

- **In-Scope:**
  - Recurrencia escalar entera/racional $V_\alpha(i,j,k) = V_\alpha(i-1,j,k)+V_\alpha(i,j-1,k)+V_\alpha(i,j,k-1) - \alpha V_\alpha(i-1,j-1,k-1)$ ($\gamma=1, \beta=0$) con aritmética exacta (`int`, `Fraction`, `mod p`).
  - Separación analítica y computacional entre la recurrencia 1D de capa $S_\alpha(n)$ (y su generalización dimensional $\alpha_c(d) = (d-1)^{d-1}$), la diagonal central 3D $C_\alpha(m) = V_\alpha(m,m,m)$ (asintótica ACSV en el punto cónico $(1/2,1/2,1/2)$) y la nucleación de signos en el campo completo $V_\alpha(i,j,k)$ para $\alpha > 4$.
  - Análisis modular $\pmod p$ ($p \in \{2,3,5,7\}$, $\alpha \in \{0,1,2,3,4\}$, horizonte $N = 256$): restauración exacta cuando $p \mid \alpha$ y estimación de dimensión fractal empírica $D_{\alpha,p}$ cuando $p \nmid \alpha$ frente al baseline exacto $D_{0,p} = \log_p \binom{p+2}{3}$.
  - Contraste exhaustivo de secuencias candidatas en OEIS (`core/oeis_checker.py`) y bibliografía verificada vía CrossRef/arXiv.
  - Rama **estrictamente exploratoria** (no confirmatoria, $n \le 80$) de modulación por capa $\alpha(n)$: capas primas ($\alpha(n)=4\cdot\mathbf{1}_{\text{primo}}(n)$) e interferencia de Möbius ($\alpha(n)=4\mu(n)$).
- **Out-of-Scope:**
  - Canal dual de la Fluorita $\beta \neq 0$ (`OP-2026-02`), dispersión $(2+1)$D / EP2 (`OP-2026-03`), tomografía angular de Miller (`OP-2026-04`), homología cubical persistente (`OP-2026-05`), caminatas cuánticas (`OP-2026-06`), problema inverso (`OP-2026-07`), Temperley–Lieb (`OP-2026-08`), tropical/KPZ (`OP-2026-09`), juegos de Wythoff (`OP-2026-10`) y análogos de Oleada 3 (`OP-2026-11..13`).
  - Cualquier adelanto de la síntesis funtorial de 7 álgebras (regla editorial anti-spoiler reservada a `OP-2026-FIN`).
  - **Prohibición absoluta:** cualquier insinuación o afirmación sobre la Hipótesis de Riemann, la función de Mertens asintótica o equivalencias físicas con agujeros negros.

## 3. Evidencias Heredadas (Solo Lectura)
- **Estudio padre:** `none` (estudio raíz; línea base del repositorio en tag Git `v0.1-baseline`).
- **Especificación fuente:** [`docs/specs/RESEARCH_SPEC_00.md`](../../docs/specs/RESEARCH_SPEC_00.md).
- **Motor compartido:** [`core/recurrence_engine.py`](../../core/recurrence_engine.py) y [`core/oeis_checker.py`](../../core/oeis_checker.py).

## 3bis. Reglas de Empaquetado y Licencia (anti-duplicación, anti-fuga entre papers)
- **Un repo = un paper.** `publication/build_release.py` exporta SOLO el paquete limpio de este estudio a `jlcostumero/Octet-Pascal-Deformed`; prohibido incluir archivos, cifras o figuras de otro estudio (en particular de `OP-2026-01B`).
- **Núcleo compartido:** `shared_core_modules` (`core/__init__.py`, `core/recurrence_engine.py`, `core/oeis_checker.py`) se copia tal cual; no duplicar copias locales de `core/`.
- **LICENSE:** el paquete debe llevar su propio `publication/LICENSE` con título `Multi-License Notice — Octet-Pascal-Deformed (Release v1.0.0)` y las rutas reales de ESTE paquete. Prohibido copiar el LICENSE de la raíz del monorepo o de otro proyecto hermano (p. ej. Tetra-Coil-Research) sin renombrar título y rutas.
- **Cruce de papers:** este es el tronco; los hijos (`OP-2026-01B`, ...) lo citan vía Concept DOI, no al revés. Nunca copiar tablas/figuras de hijos dentro de `publication/`.

## 4. Puertas Humanas Obligatorias
1. **Puerta Humana 1 (`T-000`):** Aprobación del prerregistro, hipótesis falsables y baseline `pytest` (`docs/T-000_prerregistro.md` + `REPORT_001`).
2. **Puerta Humana 2 (`T-015` + Piloto):** Validación de estado del arte real (OEIS/CrossRef/arXiv), invariantes extendidos y piloto fail-fast.
3. **Puerta Humana 3 (`T-030`):** QA integral + recálculo independiente sin código compartido + `publication/manifest.json` SHA-256.
4. **Puerta Final (`T-199`):** Redacción LaTeX `amsthm`, 4 rondas adversariales, paquete limpio → repo propio `jlcostumero/Octet-Pascal-Deformed` → Zenodo Concept DOI propio → AIRR.SCIENCE + ORCID.
