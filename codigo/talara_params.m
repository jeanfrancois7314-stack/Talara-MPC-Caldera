function P = talara_params()
%TALARA_PARAMS  Parametros de una caldera de domo tipo Refineria Talara.
%
%   *** IMPORTANTE ***  No existen datos publicos de volumenes/masas del
%   domo de las calderas de Talara. Los parametros se OBTIENEN ESCALANDO
%   los de la planta sueca P16-G16 (Astrom & Bell 2000, Sec. 5.1) segun el
%   flujo de vapor nominal. Todo lo marcado [SUPUESTO] debe reemplazarse
%   por datos de placa / diseno cuando se consigan.
%
%   Unidades SI: m, m2, m3, kg, s, Pa, J, W.

    P.g = 9.81;

    % ---- planta de referencia P16-G16 (160 MW, Sydkraft) ---------------
    ref.Vd  = 40;      ref.Vr  = 37;     ref.Vdc = 11;      % m3
    ref.Ad  = 20;                                           % m2
    ref.mt  = 300000;  ref.mr  = 160000;                    % kg
    ref.k   = 25;      ref.beta = 0.3;   ref.Td = 12;       % -, -, s
    ref.qs  = 110;     % kg/s a plena carga (leido de las Figs. 10-13 del paper)

    % ---- punto de operacion de la caldera Talara [SUPUESTO] -------------
    P.qs0  = 150e3/3600;    % 150 t/h = 41.67 kg/s  (una caldera de la planta)
    P.p0   = 8.0e6;         % presion nominal del domo  [Pa]
    P.hf   = 991.25e3;      % entalpia agua alim. (230 C, 8 MPa) [J/kg]
    P.Cp   = 500;           % calor especifico del acero [J/kg/K]

    % ---- escalado geometrico --------------------------------------------
    s = P.qs0/ref.qs;
    P.escala = s;
    P.Vd  = ref.Vd *s;   P.Vr  = ref.Vr *s;   P.Vdc = ref.Vdc*s;
    P.Ad  = ref.Ad *s^(2/3);                 % superficie del domo ~ s^(2/3)
    P.mt  = ref.mt *s;   P.mr  = ref.mr *s;
    P.md  = P.mt - P.mr;                     % [SUPUESTO] masa metalica del domo
    P.k   = ref.k;  P.beta = ref.beta;  P.Td = ref.Td;
    P.Vt  = P.Vd + P.Vr + P.Vdc;             % volumen total (Ec. 4)

    % ---- actuadores (no estan en el paper) [SUPUESTO] -------------------
    P.tauQ = 15;     % retardo combustible -> calor a risers [s]
    P.tauF = 4;      % constante de tiempo valvula de agua de alimentacion [s]

    % ---- parametros derivados del punto nominal -------------------------
    S  = steam_props(P.p0);
    hc = S.h_s - S.h_w;
    Q0 = P.qs0*(S.h_s - P.hf);               % calor nominal [W]

    % A_dc: se fija para que la calidad de vapor nominal sea alpha_r = 0.05
    % (relacion de circulacion ~ 20-25, como en las Figs. 4-7 del paper).
    ar_nom = 0.05;
    qdc    = Q0/(ar_nom*hc);
    av     = abar_nominal(ar_nom, S);
    P.Adc  = P.k*qdc^2/(2*S.rho_w*(S.rho_w-S.rho_s)*P.g*av*P.Vr);

    % Nivel de referencia: domo medio lleno, y V_sd nominal = 12.5 % de Vd
    P.lref = P.Vd/(2*P.Ad);
    Vsd0   = 0.125*P.Vd;
    % V0_sd (Ec. de equilibrio, Sec. 4.8):  V_sd = V0 - Td (hw-hf) qf/(rho_s hc)
    P.V0sd = Vsd0 + P.Td*(S.h_w - P.hf)/(S.rho_s*hc)*P.qs0;
end

function av = abar_nominal(ar, S)
    rs = S.rho_s;  rw = S.rho_w;
    av = rw/(rw-rs)*(1 - rs/((rw-rs)*ar)*log(1 + (rw-rs)/rs*ar));
end
