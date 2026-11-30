function s = gibbs_CHON(T, form, b, P, delta)
% GIBBS_CHON  Equilibrium of H2, CH4, CO, CO2, H2O, N2 and one pure solid carbon.
%   T in K; form = 'graphite' or 'CNT'; b = [C H O N] atom totals (mol/h);
%   P in bar; delta = extra CNT offset in J/mol (optional, default 0).
%   Three equilibrium relations + three atom balances, solved by Newton iteration.
if nargin < 5
    delta = 0;
end
R  = 8.314;
gC = 0;                                                  % graphite is the reference
if strcmp(form, 'CNT')
    gC = 8250 - 11.72*T + delta;                         % J/mol, Gozzi 2007 + offset
end
dG1 = gC - dfG('CH4',T);                                 % CH4 -> C + 2 H2
dG2 = dfG('CO2',T) - dfG('CO',T) - dfG('H2O',T);         % CO + H2O -> CO2 + H2
dG3 = dfG('H2O',T) + gC - dfG('CO',T);                   % CO + H2 -> C + H2O
K   = exp(-[dG1 dG2 dG3] / (R*T));
z   = [log(0.5*b(2)/2); log(1e-3*b(1)); log(0.5*b(3)); log(0.1*b(3)); log(0.1*b(3)); 0.8*b(1)];
for it = 1:200
    F = resid(z, K, b, P);
    if max(abs(F)) < 1e-11, break, end
    J = zeros(6);
    for j = 1:6                                          % finite-difference Jacobian
        h = 1e-7*max(1, abs(z(j)));
        zp = z; zp(j) = zp(j) + h;
        J(:,j) = (resid(zp, K, b, P) - F) / h;
    end
    dz = -J \ F;
    step = 1;
    m = max(abs(dz(1:5)));
    if m > 2, step = 2/m; end                            % limit the step in log-moles
    z = z + step*dz;
end
if max(abs(resid(z, K, b, P))) > 1e-8
    error('gibbs_CHON did not converge at T = %g K', T)
end
if z(6) < 0
    error('No solid carbon at equilibrium (T = %g K): a gas-only solve is needed', T)
end
s.nH2 = exp(z(1)); s.nCH4 = exp(z(2)); s.nCO = exp(z(3));
s.nCO2 = exp(z(4)); s.nH2O = exp(z(5)); s.nC = z(6); s.iter = it;
end

function F = resid(z, K, b, P)
nH2 = exp(z(1)); nCH4 = exp(z(2)); nCO = exp(z(3)); nCO2 = exp(z(4)); nH2O = exp(z(5));
nC  = z(6);
ng  = nH2 + nCH4 + nCO + nCO2 + nH2O + b(4)/2;           % total gas incl. N2
F = [ nCH4 + nCO + nCO2 + nC - b(1);                     % carbon balance
    4*nCH4 + 2*nH2 + 2*nH2O - b(2);                    % hydrogen balance
    nCO + 2*nCO2 + nH2O - b(3);                        % oxygen balance
    2*z(1) - z(2) - log(ng) + log(P) - log(K(1));      % CH4 = C + 2 H2
    z(4) + z(1) - z(3) - z(5) - log(K(2));             % water-gas shift
    z(5) + log(ng) - z(3) - z(1) - log(P) - log(K(3))];   % CO + H2 = C + H2O
end