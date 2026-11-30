% test_thermo.m - checks the combined thermo table (dfG.m)
clear; clc;
R = 8.314;
dG_wgs = @(T) dfG('CO2',T) + dfG('H2',T) - dfG('CO',T) - dfG('H2O',T);   % CO + H2O -> CO2 + H2, J/mol
fprintf('WGS dG at 298.15 K: %.2f kJ/mol\n', dG_wgs(298.15)/1000)
K1000 = exp(-dG_wgs(1000)/(R*1000));
fprintf('WGS K at 1000 K: %.2f\n', K1000)
Tx = fzero(dG_wgs, 1100);
fprintf('WGS dG = 0 at %.0f K\n', Tx)
dG_smr = @(T) dfG('CO',T) + 3*dfG('H2',T) - dfG('CH4',T) - dfG('H2O',T);   % CH4 + H2O -> CO + 3 H2
fprintf('SMR K at 1000 K: %.1f\n', exp(-dG_smr(1000)/(R*1000)))
assert(abs(dG_wgs(298.15)/1000 + 28.6) < 0.2)
assert(abs(K1000 - 1.4) < 0.2)
assert(abs(Tx - 1100) < 30)
assert(abs(dfG('CH4',1173.15)/1000 - 38.56) < 0.2)
disp('Thermo tests passed')