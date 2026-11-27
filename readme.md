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
- MATLAB con Parallel Computing Toolbox (se usó R2026a en la Mac y R2026b en la PC).
- No se necesita ningún otro toolbox: los cuartiles se calculan con `cuartiles.m`.
- Memoria: con n = 10 000 la matriz A ocupa 0,8 GB y su transpuesta otro tanto.

## Cómo reproducir
Abrir MATLAB en la carpeta `src/`.

1. **Experimento principal:** ejecutar `main.mlx`. Valida las tres versiones con n = 500, mide
   tiempo, aceleración y eficiencia, y escribe `resultados.csv`, `aceleracion.csv` y
   `tiempo_pool.csv`. Fijar antes `lista_p` según el equipo (ver tabla de equipos).
2. **Experimentos complementarios:** ejecutar `experimentos_extra.m` después de fijar `equipo` y
   `lista_p` en la sección 0. Escribe en `resultados/<equipo>/` y guarda las figuras en `figs/`.

Ninguno requiere ajustes manuales fuera de esos parámetros.

## Parámetros comunes
| Parámetro | Valor |
|---|---|
| Matriz de prueba | `A = rand(n) + n*eye(n)` (dominancia diagonal estricta) |
| Solución exacta | `x = ones(n, 1)`, `b = A*x` |
| Vector inicial | `x0 = zeros(n, 1)` |
| Tolerancia | `R_k = ‖Ax − b‖₂ / ‖b‖₂ < 1e-10` |
| Máximo de iteraciones | 500 |
| Semilla | `rng(2026)` |
| Tamaños | n = 500, 1000, 2000, 4000, 6000, 8000, 10 000 |
| Hilos del cliente | `maxNumCompThreads(1)`, para que T₁ sea secuencial |
| Pool | `parpool("Threads", p)` |
| Repeticiones | 3 en `main.mlx` (mediana); 10 en `experimentos_extra.m` (mediana y Q1–Q3) |

## Equipos
| | Mac (equipo principal) | PC (experimento complementario) |
|---|---|---|
| Procesador | Apple M2: 4 núcleos de rendimiento + 4 de eficiencia | AMD Ryzen 5 7535HS: 6 núcleos, 12 hilos |
| Memoria | 8 GB unificada | 8 GB (7,32 GB utilizables) |
| MATLAB | R2026a | R2026b |
| `lista_p` | `[1 2 4 6 8]` | `[1 2 4 6 8 10 12]` |

## Archivos
### Código (`src/`)
| Archivo | Qué hace |
|---|---|
| `main.mlx` | Experimento principal: validación, tiempos, aceleración, eficiencia y gráficas |
| `experimentos_extra.m` | Experimentos 1 a 3 (ver abajo) |
| `generar_sistema.m` | Construye A, b y la solución exacta |
| `jacobi_seq.m` | Jacobi secuencial con ciclo sobre las componentes |
| `jacobi_par.m` | Jacobi paralelo con `parfor`; residuo fuera del `parfor` |
| `jacobi_vec.m` | Jacobi vectorizado (referencia) |
| `jacobi_seq_rd.m`, `jacobi_par_rd.m`, `jacobi_vec_rd.m` | Las mismas tres versiones con residuo barato `D(x⁽ᵏ⁺¹⁾ − x⁽ᵏ⁾)`, O(n) |
| `sobrecosto_parfor.m` | Mide el costo de una llamada a `parfor` sin el cálculo útil |
| `medir.m`, `medir_rep.m` | Repiten una corrida y devuelven la mediana o todos los tiempos |
| `cuartiles.m` | Q1, mediana y Q3 sin toolboxes adicionales |
| `fila.m` | Arma una fila de la tabla de resultados |

### Experimentos complementarios
1. **Más repeticiones:** las tres versiones originales con 10 repeticiones, mediana y rango
   intercuartílico.
2. **Sobrecosto de `parfor`:** tiempo por llamada con un cuerpo vacío, con un cuerpo que solo
   reparte `At(:, i)` y con uno que lee la matriz de `parallel.pool.Constant`.
3. **Residuo barato:** las versiones `*_rd.m`. El residuo se calcula dentro del `parfor`, así que
   la fracción secuencial deja de ser un producto matriz-vector. Se espera una iteración más
   (35 en lugar de 34), porque el residuo corresponde al iterado anterior.

### Resultados
| Archivo | Equipo | Contenido |
|---|---|---|
| `src/resultados_mac.csv`, `src/aceleracion_mac.csv`, `src/tiempo_pool_mac.csv` | Mac | Experimento principal |
| `src/resultados.csv`, `src/aceleracion.csv`, `src/tiempo_pool.csv` | PC | Experimento principal |
| `resultados/<equipo>/` | según la carpeta | Experimentos complementarios |
| `figs/` | según el prefijo | Figuras de los experimentos complementarios |

### Documentos (`doc/`)
- `Presentacion_Jacobi_Paralelo.html`: presentación de la exposición del 24 de noviembre.

## Uso de herramientas de IA
Parte del código y de la planificación de los experimentos se desarrolló con apoyo de Claude
(Anthropic). Las autoras revisaron, ejecutaron y validaron todo el código y los resultados.
