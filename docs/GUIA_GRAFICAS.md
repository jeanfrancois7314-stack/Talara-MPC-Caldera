# Guia de graficas: que muestra cada una y que mirar

## Modelo y analisis
- `01_lazo_abierto_fig1.png`  Escalones de +5 % en calor, agua y vapor, SIN controlador: no lineal (azul) vs lineal (rojo). Coinciden al principio y se separan con el tiempo.
- `01_lazo_abierto_fig2.png`  Bode del canal de la perturbacion (vapor -> nivel y presion).
- `01_lazo_abierto_fig3.png`  Bode 2x2 del proceso. Mirar: fase de qf->nivel cae hasta -300 grados (cero de fase no minima en 0.062 rad/s).
- `02_validacion_paper_fig1.png`  Escalones del paper con P16-G16: combustible +10 MW (arriba) y vapor +10 kg/s (abajo). El vapor da swell de 5.17 cm y coincide con el paper.

## Controladores clasicos y MPC lineal
- `fig_escenario1..4.png`  PI, PI+desacoplador y MPC en cada escenario (1 nivel +5 cm, 2 presion +0.1 MPa, 3 carga +10 %, 4 carga -30 %). Mirar: sobrepaso del PI (~30 %) vs MPC (0.2 %).
- `08_simulink_escN_fig1.png`  Lo mismo simulado en Simulink; debe coincidir con el codigo.
- `pi2dof_fig1.png`  (puede faltar en la corrida grande; sale en `estudio_pi2dof` suelto) PI con distintos b contra el MPC.
- `04_mpc_explicito_plc_fig1.png`  MPC con QP (azul) vs ley explicita (rojo, negro): iguales en el esc. 1; distintos en la caida de carga (esc. 4), donde los limites del actuador se activan.

## MPC no lineal, ruido y adaptativo
- `11_nmpc_fig1.png` y `fig2.png`  Escenarios 6 y 4: PI, PI+D, MPC lineal, NMPC-A y NMPC-B. El calor Q baja hasta su piso (~37 MW): limitan los actuadores, no el modelo.
- `12_ruido_esc3_fig1.png`  Respuesta con ruido de sensor x2: la salida verdadera casi no cambia; la orden de calor tiembla.
- `adaptativo_A_cambio_brusco.png`  El poder calorifico del combustible baja 15 % en t=300 s. Paneles: nivel, presion, orden de calor, y rendimiento real (negro) vs estimado (verde). El adaptativo (verde) recupera y los MPC no adaptativos se quedan con error.
- `adaptativo_C_deriva.png`  Igual pero con degradacion gradual: el estimado sigue al real.

## Figuras didacticas (`demo_didactica`)
did1 sin controlador | did2 sin vs con MPC | did3 con y sin medir el vapor | did4 prediccion del MPC |
did5 el estimador aprende el error del modelo | did6 la dinamica cambia poco con la carga | did7 ruido de sensor.
