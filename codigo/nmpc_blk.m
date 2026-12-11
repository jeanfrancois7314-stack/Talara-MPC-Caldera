function out = nmpc_blk(u)
%NMPC_BLK  Un paso del MPC no lineal (NMPC-B) para el bloque "Interpreted MATLAB Function".
%   u   = [xa (8); u_previo (2); y_dev (2); r_dev (2); dqs (1)]     xa = [z (6); d_y (2)]
%   out = [u_nuevo (2); xa_siguiente (8)]
    persistent nm ff n
    if isempty(nm)
        nm = evalin('base', 'nmpc_obj');
        ff = double(evalin('base', 'nmpc_ff'));
        n  = numel(nm.xa0);
    end
    xa    = u(1:n);
    uprev = u(n+1:n+2);
    ydv   = u(n+3:n+4);
    rdv   = u(n+5:n+6);
    dqs   = u(n+7);
    [un, xan] = nmpc_step(nm, xa, ydv, rdv, ff*dqs, uprev);
    out = [un(:); xan(:)];
end
