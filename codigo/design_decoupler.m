function D = design_decoupler(L, wd)
%DESIGN_DECOUPLER  Red de desacoplamiento  u = D*v,  D = [1 d12; d21 1].
%
%   Se busca  Q(s) = G(s)*D diagonal:
%       d21 = -g21/g22     (agua de alimentacion -> presion, compensada con Q)
%       d12 = -g12/g11     (combustible -> nivel, compensado con qf)
%
%   - g21/g22 es CONSTANTE en frecuencia (ambos canales comparten la misma
%     dinamica), asi que d21 es un desacoplamiento exacto [MW por kg/s].
%   - g12/g11 depende fuertemente de la frecuencia (efecto swell, cero de
%     fase no minima) y su inverso exacto es inestable; se usa su valor real
%     en la frecuencia de diseno wd (desacoplador "a frecuencia elegida").
%
%   wd tipico: 0.02 - 0.05 rad/s (banda del lazo de nivel).

    if nargin < 2, wd = 0.03; end
    n = size(L.A, 1);  I = eye(n);

    G1 = L.C*((1i*0.01*I - L.A)\L.B);
    d21 = real(-G1(2,1)/G1(2,2));

    Gd  = L.C*((1i*wd*I - L.A)\L.B);
    d12 = real(-Gd(1,2)/Gd(1,1));

    D = [1, d12; d21, 1];
end
