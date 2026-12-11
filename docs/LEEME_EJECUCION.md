# Proyecto Talara - MPC adaptativo de caldera de domo (MATLAB R2026a)

## Como empezar
1. Extrae el zip en una carpeta NUEVA (por ejemplo `talara_matlab_final`).
2. En MATLAB: `cd` a esa carpeta.
3. Siempre empieza cada comando con:  `bdclose all; clear all; clear functions;`

## Que correr y en que orden

### Camino corto (recomendado, lo unico que falta)
| Orden | Comando | Tarda (aprox.) | Que genera | Que me mandas |
|---|---|---|---|---|
| 1 | `estudio_adaptativo` | 10-20 min (no medido) | tablas A, B, C, D en pantalla + 2 figuras | `resultados_adaptativo.zip` |
| 2 (opcional) | `demo_didactica` | 1-3 min | 7 figuras intuitivas en pantalla | `resultados_didactica.zip` |

### Todo de golpe (un solo comando)
`bdclose all; clear all; clear functions; correr_final`
- Corre 13 pasos seguidos. En tu PC los pasos 00-12 tardaron ~48 min en total; el 13 (adaptativo) suma 10-20 min mas.
- Muestra `[k/13]` con el avance. Termina con `=== LISTO. Envia este unico archivo: ...\RESULTADOS_FINAL.zip`.
- Si se corta o cierras MATLAB: `correr_final('reanudar')` salta los pasos ya terminados.
- **Envia solo `RESULTADOS_FINAL.zip`.**

### Pasos sueltos (si quieres repetir uno)
| Comando | Tarda | Que hace |
|---|---|---|
| `analisis_lazo_abierto` | 6 s | Bode, polos, ceros, escalones lineal vs no lineal |
| `validar_paper` | 2 s | Validacion contra las Figs. 4-7 de Astrom-Bell |
| `estudio_mpc_plc` | 30 s | MPC explicito (ley fija) vs MPC con QP; exporta matrices a `resultados/mpc_plc` |
| `estudio_pi2dof` | 11 min | PI con ponderacion de consigna b vs MPC |
| `main_talara` | 45 s | 4 escenarios: PI, PI+desacoplador, MPC |
| `verifica_bloques` | 18 s | Verifica el cableado de Simulink sin Simulink |
| `correr_simulink(1)` ... `(4)` | 0.6-2 min c/u | Simulink vs codigo, 4 escenarios |
| `estudio_horizontes(1)` / `(3)` | 40 s c/u | Efecto de P y M del MPC |
| `estudio_robustez(1)` / `(3)` | 95 s c/u | Error de parametros +-20 % |
| `estudio_nmpc` | 10 min | MPC no lineal vs lineal, 6 escenarios |
| `estudio_ruido(3,3)` | 16 min | Ruido de sensor, sesgo y deriva |
| `estudio_adaptativo` | 10-20 min | **Control adaptativo** (estimacion de parametros en linea) |

## Donde quedan los resultados
Carpeta `resultados/`: un `.txt` por paso (tablas), figuras `.png` (fondo claro), `codigo_actual/`
(copia del codigo usado), y `mpc_plc/` (matrices del MPC explicito para el PLC).
