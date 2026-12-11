# MPC multivariable explicito - algoritmo por ciclo

Modelo: Astrom-Bell (2000), Ec. 24-26, linealizado en el punto nominal (caldera Talara, parametros supuestos).
Periodo de ciclo: Ts = 5 s.  P = 40, M = 8.

## Variables (todas en DESVIACION respecto al equilibrio)
- y  = [nivel - nivel_nom (m) ; presion (MPa) - p0]
- r  = [ref_nivel (m) ; ref_presion (MPa) - p0]
- d  = qs - qs_nom (kg/s)   (vapor medido; anticipacion)
- uprev = [qf - qf0 ; Q - Q0] aplicado en el ciclo anterior (kg/s ; MW)
- xa = estado del observador, vector de 8 (inicia en 0)

## Cada ciclo (en este orden)
```
1) xa  = xa + Lc*(y - Ca*xa)
2) x = xa(1..6);  dy = xa(7..8)
3) du = Kr*(r - dy) - Kx*x - Ku*uprev - Kq*d
4) u  = uprev + du
   u  = MIN(MAX(u, uprev - dumax), uprev + dumax)     (velocidad)
   u  = MIN(MAX(u, umin), umax)                         (rango)
5) xa  = Aa*xa + Bau*u + Baq*d          (usa la u APLICADA: anti-windup)
6) qf_cmd = qf0 + u(1) ;  Q_cmd = Q0 + u(2) ;  uprev = u
```

## Costo y memoria
- ~142 multiplicaciones-acumulaciones por ciclo; 148 constantes REAL.
- Sin inversion de matrices ni optimizador en linea. Usar LREAL (o REAL, validado en single).

## Arranque / manual-automatico
- Al pasar a automatico: uprev = (orden actual - u0); xa = 0 (el observador converge en pocos ciclos).
- Si falla un sensor o se pasa a manual: congelar xa, mantener uprev = orden real.
