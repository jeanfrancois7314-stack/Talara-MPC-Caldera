function R = analyze_rga(L, w)
%ANALYZE_RGA  Matriz de Ganancias Relativas del proceso 2x2.
%
%   Lazos:   y1 = nivel l  <-  u1 = agua de alimentacion qf
%            y2 = presion p <-  u2 = calor/combustible Q
%
%   Como el proceso es integrador (el nivel y la presion no tienen ganancia
%   estatica finita), la RGA estatica no existe. Se calcula:
%     (a) la RGA en funcion de la frecuencia  Lambda(jw) = G .* inv(G).'
%     (b) la RGA de la ganancia de velocidad  K = lim_{s->0} s*G(s)
%
%   Para un sistema 2x2:   lambda11 = 1 / (1 - g12*g21/(g11*g22))

    if nargin < 2, w = logspace(-3, 0, 40); end
    n = size(L.A, 1);  I = eye(n);

    lam11 = zeros(size(w));
    G = cell(size(w));
    for i = 1:numel(w)
        Gi = L.C*((1i*w(i)*I - L.A)\L.B);
        G{i} = Gi;
        lam11(i) = 1/(1 - Gi(1,2)*Gi(2,1)/(Gi(1,1)*Gi(2,2)));
    end
    R.w = w;  R.lam11 = lam11;  R.G = G;

    % ganancia de velocidad (integradores): K = s*G(s) con s pequeno
    ws = 1e-3;
    Gs = L.C*((1i*ws*I - L.A)\L.B);
    K  = real(1i*ws*Gs);
    R.K = K;
    R.Lambda_K = K .* inv(K).';
end
