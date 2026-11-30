% ceiling_all.m - PRELIMINARY equilibrium ceiling for Kim's gas (one file, MATLAB order)
% Hydrocarbons -> C(s) + H2 + CH4 only. N2, CO and CO2 are treated as inert here.
clear; clc; close all
assert(abs(fzero(@(T) dG_decomp(T,'graphite'), 800) - 819) < 5)   % thermo gate (Gozzi Fig. 8)

%% 1. Gas composition: Kim SI Table S6 (mid-points of the ranges, vol%)
names = {'H2','CH4','C2H4','C2H2','C2H6','C3H6','C3H8','C3H4','C4H8','C5H10','CO','CO2','N2'};
vol   = [2.285 4.625 4.055 0.095 0.34 0.865 0.02 0.08 0.34 0.12 0.965 0.52 85.69];
atoms = [0 2 0 0;  1 4 0 0;  2 4 0 0;  2 2 0 0;  2 6 0 0;  3 6 0 0;  3 8 0 0; ...
    3 4 0 0;  4 8 0 0;  5 10 0 0; 1 0 1 0;  1 0 2 0;  0 0 0 2];   % [C H O N]

%% 2. Flow (ASSUMPTION: 1.3 L/min at 298.15 K and 1 atm)
n_tot    = 101325 * (1.3*60/1000) / (8.314*298.15);   % mol/h
n        = n_tot * vol / sum(vol);                    % mol/h of each species
atomflow = n * atoms;                                 % [C H O N] mol/h
C_oxy    = n(strcmp(names,'CO')) + n(strcmp(names,'CO2'));
C_hc     = atomflow(1) - C_oxy;                       % carbon in hydrocarbons
H_tot    = atomflow(2);
n_inert  = n(strcmp(names,'N2')) + C_oxy;             % N2 + CO + CO2 (inert here)
C_cnt    = 2.54/12.011;                               % Kim: 2.54 g/h CNT as mol C/h
P_bar    = 1.01325;
fprintf('C in hydrocarbons %.4f mol/h; Kim CNT = %.1f %% of that\n', C_hc, 100*C_cnt/C_hc)

%% 3. Ceiling vs temperature
forms = {'graphite','CNT'};
TC = 500:25:925;  T = TC + 273.15;                    % stays inside the 1200 K table
frac = zeros(2, numel(T));
for k = 1:2
    for j = 1:numel(T)
        frac(k,j) = solve_x(T(j), forms{k}, C_hc, H_tot, n_inert, P_bar) / C_hc;
    end
end
for k = 1:2
    x = solve_x(1173.15, forms{k}, C_hc, H_tot, n_inert, P_bar);
    fprintf('%s at 900 C: ceiling %.1f %% of hydrocarbon C (%.2f g/h)\n', ...
        forms{k}, 100*x/C_hc, x*12.011)
end
figure
plot(TC, 100*frac(1,:), 'k-', TC, 100*frac(2,:), 'r--', 'LineWidth', 1.5); hold on
plot([500 925], 100*C_cnt/C_hc*[1 1], 'b:', 'LineWidth', 1.5)
xlabel('Temperature (deg C)'); ylabel('Solid carbon / hydrocarbon carbon (%)')
legend('graphite','CNT (Gozzi)','Kim measured','Location','southeast'); grid on

%% Local functions (MATLAB needs them at the END of the file)
function x = solve_x(T, form, C_hc, H_tot, n_inert, P_bar)
lo = max(0, C_hc - H_tot/4) + 1e-9;
hi = C_hc - 1e-9;
x  = fzero(@(x) balance(x, T, form, C_hc, H_tot, n_inert, P_bar), [lo hi]);
end

function f = balance(x, T, form, C_hc, H_tot, n_inert, P_bar)
nCH4 = C_hc - x;                        % methane left, mol/h
nH2  = (H_tot - 4*nCH4)/2;              % hydrogen balance
ng   = nCH4 + nH2 + n_inert;            % total gas
K    = exp(-dG_decomp(T, form)/(8.314*T));
f    = nH2^2 * P_bar / (nCH4 * ng) - K;
end

function d = dmu_CNT(T)
d = 8250 - 11.72 .* T;                  % J/mol, Gozzi 2007 via Jaworski 2018
end

function g = dfG_CH4(T)
Tt = [298.15 300 350 400 450 500 600 700 800 900 1000 1100 1200];
Gt = [-50.768 -50.618 -46.445 -42.054 -37.476 -32.741 -22.887 -12.643 ...
    -2.115 8.616 19.492 30.472 41.524] * 1000;   % NIST-JANAF C-067, J/mol
g = interp1(Tt, Gt, T, 'linear');
if any(isnan(g(:)))
    error('dfG_CH4: T outside table range (%g to %g K)', Tt(1), Tt(end));
end
end

function dG = dG_decomp(T, form)
dG = -dfG_CH4(T);
if strcmp(form, 'CNT')
    dG = dG + dmu_CNT(T);
end
end