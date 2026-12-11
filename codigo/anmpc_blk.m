function out = anmpc_blk(u)
%ANMPC_BLK  Un paso del NMPC ADAPTATIVO para el bloque "Interpreted MATLAB Function".
%   u   = [s (156); u_previo (2); y_dev (2); r_dev (2); dqs (1)]
%   out = [u_nuevo (2); s_siguiente (156); eta_estimado (1)]
%   s = [z (6); d_y (2); theta (4); Pk (144 = covarianza 12x12 por columnas)]
    persistent A
    if isempty(A), A = evalin('base', 'anmpc_obj'); end
    ns = 156;
    s     = u(1:ns);
    uprev = u(ns+1:ns+2);
    ydv   = u(ns+3:ns+4);
    rdv   = u(ns+5:ns+6);
    dqs   = u(ns+7);
    st.z = s(1:6);  st.dy = s(7:8);  st.th = s(9:12);  st.Pk = reshape(s(13:156), 12, 12);
    [un, st] = anmpc_paso(A.M, st, ydv, rdv, A.ff*dqs, uprev, A.adapt, A.mask, A.qth, A.Rn, A.h);
    out = [un(:); st.z(:); st.dy(:); st.th(:); st.Pk(:); st.th(4)];
end
