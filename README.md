# Control predictivo (MPC) lineal, no lineal y adaptativo de una caldera de domo tipo Talara

Simulación en MATLAB/Simulink (R2026a) del control de nivel y presión de una caldera de domo.
Modelo no lineal de cuatro estados de Åström y Bell (2000), escalado a 150 t/h y 8 MPa.

> **Aviso sobre los datos.** No hay datos públicos de las calderas de la Refinería Talara.
> Los parámetros de la planta se obtienen escalando los de la planta sueca P16-G16 del paper,
> y varios valores son supuestos (ver `codigo/talara_params.m`). Los resultados describen el
> comportamiento de ese modelo, no el de la caldera real.

## Contenido
- `codigo/`  Código MATLAB (modelo, controladores, estudios) y `verificacion_python/` (réplica en Python usada para contrastar).
- `resultados/`  Logs (`.txt`) y figuras (`.png`) de la corrida final, y matrices del MPC explícito.
- `docs/`  Informe final, guía de imágenes y códigos, y guías de ejecución.

## Cómo reproducir
En MATLAB, dentro de `codigo/`:
```matlab
bdclose all; clear all; clear functions; correr_final
```
`correr_final('reanudar')` salta los pasos ya terminados. Requiere Simulink, Control System Toolbox
y Model Predictive Control Toolbox (el QP, los filtros y los diseños son propios).
El estudio del controlador adaptativo se corre solo con `estudio_adaptativo`.

## Resultados principales (planta no lineal)
- El MPC lineal reduce el IAE de nivel un 62 % frente al PI en el escalón de nivel (3,78 contra 9,99).
- El MPC no lineal no mejora de forma apreciable al lineal en 6–10,5 MPa y ±40 % de carga; lo que limita son los actuadores.
- El NMPC adaptativo, que estima el rendimiento del calor, tiene J = 3 844 frente a 7 504 del mejor MPC no adaptativo ante una caída brusca del 15 %.

## Limitaciones
Parámetros supuestos; polinomios de vapor válidos solo entre 6 y 10,5 MPa; el MPC no lineal usa linealización sucesiva;
`talara_sim.slx` (verificado) contiene solo los PI y el MPC lineal. Detalle en la sección 11 del informe.

### Simulink ordenado con los 5 controladores (sin probar)
`codigo/build_simulink_ordenado.m` crea `talara_sim_ord.slx` con cuatro bloques (Escenario, Controlador, Planta, Visualización) y un selector `ctrl_sel` (1 PI, 2 PI + desacoplador, 3 MPC lineal, 4 MPC no lineal, 5 MPC no lineal adaptativo). `correr_simulink_ordenado` lo corre y compara con la simulación por código. **Se ejecutó en Simulink** (log en `resultados/14_simulink_ordenado.txt`, capturas en `resultados/simulink_ordenado/`): los controladores 1 a 4 coinciden con la simulación por código (diferencia máxima entre 1e-15 y 1,4e-3); el adaptativo da J = 3 709 contra 3 844 por código (3,5 % menos), diferencia cuya causa no se identificó. Solo se probaron dos escenarios de los controladores 1 a 4 y uno del adaptativo. `herramientas/verifica_cableado.py` revisa estáticamente las conexiones del modelo. Los resultados principales del informe son los de MATLAB por código.

## Referencia principal
K. J. Åström y R. D. Bell, «Drum-boiler dynamics», Automatica, vol. 36, pp. 363–378, 2000.
