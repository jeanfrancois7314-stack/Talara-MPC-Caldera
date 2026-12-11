function out = mpc_blk(u)
%MPC_BLK  Un paso del MPC para el bloque "Interpreted MATLAB Function".
%   u = [xa (n+2); u_previo (2); y_dev (2); r_dev (2); dqs (1)]
%   out = [u_nuevo (2); xa_siguiente (n+2)]
%   El estado (xa, u_previo) lo guardan bloques Unit Delay en el diagrama.
    persistent mpc lim ff n
    if isempty(mpc)
        mpc = evalin('base', 'mpc_obj');
        lim = evalin('base', 'lim_obj');
        ff  = double(evalin('base', 'mpc_ff'));
        n   = size(mpc.Aa, 1);
    end
    xa    = u(1:n);
    uprev = u(n+1:n+2);
    ydv   = u(n+3:n+4);
    rdv   = u(n+5:n+6);
    dqs   = u(n+7);
    [un, xan] = mpc_move(mpc, xa, ydv, rdv, ff*dqs, uprev);
    un = min(max(un, uprev - lim.dumax(:)), uprev + lim.dumax(:));
    un = min(max(un, lim.umin(:)), lim.umax(:));
    out = [un; xan];
end
