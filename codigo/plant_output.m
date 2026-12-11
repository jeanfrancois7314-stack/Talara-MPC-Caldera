function [y, aux] = plant_output(z, P)
%PLANT_OUTPUT  Salidas medidas: y = [nivel l (m, desviacion); presion p (MPa)]
    [~, aux] = boiler_core(z(1:4), z(6), z(5)*1e6, 0, P);
    y = [aux.l; z(2)/1e6];
end
