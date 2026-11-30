% kim_data.m - Kim et al. (2024) CVD feed: SI Table S6 -> atom flows
clear; clc;
names = {'H2','CH4','C2H4','C2H2','C2H6','C3H6','C3H8','C3H4','C4H8','C5H10','CO','CO2','N2'};
vol   = [2.285 4.625 4.055 0.095 0.34 0.865 0.02 0.08 0.34 0.12 0.965 0.52 85.69];
atoms = [0 2 0 0;  1 4 0 0;  2 4 0 0;  2 2 0 0;  2 6 0 0;  3 6 0 0;  3 8 0 0; ...
    3 4 0 0;  4 8 0 0;  5 10 0 0; 1 0 1 0;  1 0 2 0;  0 0 0 2];   % [C H O N]
Q_Lmin = 1.3; P = 101325; T0 = 298.15; R = 8.314;     % ASSUMPTION: ambient flow
n_tot = P * (Q_Lmin*60/1000) / (R*T0);
fprintf('Sum of vol%% = %.2f\n', sum(vol))
y = vol / sum(vol);
n = n_tot * y;
atomflow = n * atoms;
fprintf('Total gas: %.3f mol/h\n', n_tot)
fprintf('Atoms (mol/h): C %.4f  H %.4f  O %.4f  N %.4f\n', atomflow)
fprintf('H/C = %.2f, O/C = %.3f, N2 = %.1f %%\n', atomflow(2)/atomflow(1), ...
    atomflow(3)/atomflow(1), 100*y(end))
iCO = strcmp(names,'CO'); iCO2 = strcmp(names,'CO2');
C_oxy = n(iCO) + n(iCO2);
C_hc  = atomflow(1) - C_oxy;
fprintf('C in CO+CO2: %.4f mol/h; C in hydrocarbons: %.4f mol/h\n', C_oxy, C_hc)
C_cnt = 2.54/12.011;
fprintf('Kim CNT (2.54 g/h) = %.4f mol C/h = %.1f %% of all C, %.1f %% of hydrocarbon C\n', ...
    C_cnt, 100*C_cnt/atomflow(1), 100*C_cnt/C_hc)