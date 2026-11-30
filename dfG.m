function g = dfG(species, T)
% DFG  Gibbs energy of formation, J/mol, for T in kelvin (298.15-1500 K).
%   Source: NIST-JANAF tables, fG column (kJ/mol). Elements in their usual
%   forms (H2, N2, C graphite) are zero by definition.
Tt = [298.15 300 400 500 600 700 800 900 1000 1100 1200 1300 1400 1500];
switch species
    case 'CH4'
        Gt = [-50.768 -50.618 -42.054 -32.741 -22.887 -12.643 -2.115 8.616 19.492 30.472 41.524 52.626 63.761 74.918];
    case 'CO'
        Gt = [-137.163 -137.328 -146.338 -155.414 -164.486 -173.518 -182.497 -191.416 -200.275 -209.075 -217.819 -226.509 -235.149 -243.740];
    case 'CO2'
        Gt = [-394.389 -394.394 -394.675 -394.939 -395.182 -395.398 -395.586 -395.748 -395.886 -396.001 -396.098 -396.177 -396.240 -396.288];
    case 'H2O'
        Gt = [-228.582 -228.500 -223.901 -219.051 -214.007 -208.812 -203.496 -198.083 -192.590 -187.033 -181.425 -175.774 -170.089 -164.376];
    case {'H2','N2','C'}
        g = zeros(size(T));
        return
    otherwise
        error('dfG: no table for %s', species)
end
g = interp1(Tt, Gt*1000, T, 'linear');
if any(isnan(g(:)))
    error('dfG: T outside %g-%g K', Tt(1), Tt(end))
end
end