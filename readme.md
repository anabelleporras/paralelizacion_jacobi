# Paralelización del método de Jacobi para sistemas lineales

MA-1006 Introducción al Análisis Numérico, Universidad de Costa Rica, II ciclo 2026 — Grupo 3

## Autoras
Arianna Leiton Quesada | C24214

Anabelle Porras Carrillo | A03252

## Pregunta de investigación
¿Para qué dimensiones del sistema y para qué cantidad de procesos la implementación paralela del
método de Jacobi obtiene una aceleración real respecto de la implementación secuencial, sin
sacrificar la convergencia, en un procesador de 8 núcleos heterogéneos (4 de rendimiento y 4 de
eficiencia) con 8 GB de memoria?

## Requisitos
- MATLAB con Parallel Computing Toolbox (se usó R2026a en macOS).
- No se necesita ningún otro toolbox: los cuartiles se calculan con `cuartiles.m`.
- Memoria: con n = 10 000 la matriz A ocupa 0,8 GB y su transpuesta otro tanto.

## Cómo reproducir
1. Abrir MATLAB en la carpeta `src/`.
2. Revisar la sección 0 de `principal.m` (`equipo` y `lista_p`).
3. Ejecutar `principal.m` completo con **Run**. El tiempo estimado en el Apple M2 es de unos 30 minutos.

El script valida las versiones con residuo barato (n = 500), corre los tres experimentos, escribe los CSV en
`resultados/<equipo>/` y guarda las figuras en `figs/`. No requiere otros ajustes manuales.

**Cada ejecución sobrescribe los CSV y las figuras de ese equipo.** Para conservar los resultados
publicados, cambiar el valor de `equipo` antes de volver a correrlo. Los tiempos varían entre
ejecuciones y equipos.

## Equipo usado
| Elemento | Valor |
|---|---|
| Procesador | Apple M2: 4 núcleos de rendimiento + 4 de eficiencia |
| Memoria | 8 GB unificada |
| MATLAB | R2026a |
| `equipo` | `"mac"` |
| `lista_p` | `[1 2 4 6 8]` |

## Parámetros
| Parámetro | Valor |
|---|---|
| Matriz de prueba | `A = rand(n) + n*eye(n)` (dominancia diagonal estricta) |
| Solución exacta | `x = ones(n, 1)`, `b = A*x` |
| Vector inicial | `x0 = zeros(n, 1)` |
| Tolerancia | `R_k < 1e-10` |
| Máximo de iteraciones | 500 |
| Semilla | `rng(2026)` |
| Tamaños | n = 500, 1000, 2000, 4000, 6000, 8000, 10 000 |
| Hilos del cliente | `maxNumCompThreads(1)` |
| Pool | `parpool("Threads", p)`, con una llamada de calentamiento (n = 50) por pool |
| Repeticiones, experimentos 1 y 3 | 10 (mediana y Q1–Q3) |
| Repeticiones, experimento 2 | 5 series de 34 llamadas a `parfor` (mediana) |

## Experimentos
1. **Residuo completo:** versiones secuencial, paralela y vectorizada con
   `R_k = ‖Ax − b‖₂ / ‖b‖₂`. En la versión paralela el residuo se calcula fuera del `parfor`.
2. **Sobrecosto de `parfor`:** tiempo por llamada con un cuerpo casi vacío, con un cuerpo que
   extrae `At(:, i)` y con uno que lee la columna desde `parallel.pool.Constant`. Los dos últimos
   incluyen la copia de la columna, así que no miden sobrecosto puro.
3. **Residuo barato:** versiones `*_rd.m`, con el residuo `D(x⁽ᵏ⁺¹⁾ − x⁽ᵏ⁾)`, O(n). En la versión
   paralela se acumula dentro del `parfor`. El criterio va una iteración atrasado.

La aceleración `S_p = T_1 / T_p` usa como `T_1` la versión secuencial con el mismo tipo de
residuo. La eficiencia es `η_p = S_p / p`.

## Archivos
### Código (`src/`)
| Archivo | Qué hace |
|---|---|
| `principal.m` | Archivo principal: validación, experimentos 1 a 3, tablas y figuras |
| `generar_sistema.m` | Construye A, b y la solución exacta |
| `jacobi_seq.m` | Jacobi secuencial con ciclo sobre las componentes |
| `jacobi_par.m` | Jacobi paralelo con `parfor`; residuo fuera del `parfor` |
| `jacobi_vec.m` | Jacobi vectorizado (referencia) |
| `jacobi_seq_rd.m`, `jacobi_par_rd.m`, `jacobi_vec_rd.m` | Las mismas tres versiones con residuo barato |
| `sobrecosto_parfor.m` | Mide el costo por llamada a `parfor` (experimento 2) |
| `medir_rep.m` | Repite una corrida y devuelve todos los tiempos |
| `cuartiles.m` | Q1, mediana y Q3 sin toolboxes adicionales |
| `medir.m`, `fila.m` | Auxiliares de una versión anterior; `principal.m` no los usa |

### Resultados (`resultados/mac/`)
| Archivo | Contenido |
|---|---|
| `exp1_exp3_tiempos.csv` | Todas las versiones: tiempos (s), iteraciones, residuo, error frente a la solución exacta y `‖x − x_sec‖₂` |
| `exp1_exp3_aceleracion.csv` | Solo la versión paralela, con `T1`, `Sp` y `eta` |
| `exp2_sobrecosto.csv` | Tiempo por llamada a `parfor` (ms) y creación de la `Constant` (s) |
| `tiempo_pool.csv` | Arranque de cada pool (s); la sesión ya había abierto un pool en la validación |

### Figuras (`figs/`)
| Archivo | Contenido |
|---|---|
| `mac_aceleracion_residuos.png` | Aceleración con residuo completo y barato |
| `mac_tiempos_iqr.png` | Tiempos con residuo completo, mediana y Q1–Q3 |
| `mac_sobrecosto_parfor.png` | Sobrecosto de `parfor` con p = 4 |

### Documentos (`doc/`)
- `Presentacion_Jacobi_Paralelo.html`: presentación de la exposición del 24 de noviembre. Muestra
  resultados preliminares; las cifras finales son las de `resultados/mac/`.

## Uso de herramientas de IA
Parte del código y de la planificación de los experimentos se desarrolló con apoyo de Claude
(Anthropic). Las autoras revisaron, ejecutaron y validaron todo el código y los resultados.
