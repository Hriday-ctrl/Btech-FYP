% ceiling_full.m - equilibrium ceiling for Kim's gas WITH oxygen (CH4, H2, CO, CO2, H2O, N2, solid C)
% Needs dfG.m (your JANAF table file). No toolboxes. Local functions are at the END (MATLAB order).
clear; clc; close all

%% 1. Kim's gas (SI Table S6, mid-points) -> atom totals
names = {'H2','CH4','C2H4','C2H2','C2H6','C3H6','C3H8','C3H4','C4H8','C5H10','CO','CO2','N2'};
vol   = [2.285 4.625 4.055 0.095 0.34 0.865 0.02 0.08 0.34 0.12 0.965 0.52 85.69];
atoms = [0 2 0 0;  1 4 0 0;  2 4 0 0;  2 2 0 0;  2 6 0 0;  3 6 0 0;  3 8 0 0; ...
         3 4 0 0;  4 8 0 0;  5 10 0 0; 1 0 1 0;  1 0 2 0;  0 0 0 2];   % [C H O N]
n_tot = 101325 * (1.3*60/1000) / (8.314*298.15);     % mol/h (ASSUMPTION: ambient flow)
b     = (n_tot * vol / sum(vol)) * atoms;            % [C H O N] mol/h
P_bar = 1.01325;
C_cnt = 2.54/12.011;                                 % Kim CNT as mol C/h
fprintf('Atoms (mol/h): C %.4f  H %.4f  O %.4f  N %.4f\n', b)
fprintf('Kim CNT = %.1f %% of all carbon\n', 100*C_cnt/b(1))

%% 2. GATE: with almost no oxygen, the full model must match the reduced CH4/H2/C model
T900 = 1173.15;
s_full = gibbs_CHON(T900, 'graphite', [b(1) b(2) 1e-6*b(3) b(4)], P_bar);
s_red  = reduced_ceiling(T900, 'graphite', b(1), b(2), b(4)/2, P_bar);
fprintf('Gate: full %.5f vs reduced %.5f mol C/h\n', s_full.nC, s_red)
assert(abs(s_full.nC - s_red) / s_red < 1e-3)

%% 3. Kim's case at 900 C
forms = {'graphite','CNT'};
for k = 1:2
    s = gibbs_CHON(T900, forms{k}, b, P_bar);
    fprintf('%s, 900 C: solid carbon %.1f %% of all C (%.2f g/h), %d iterations\n', ...
            forms{k}, 100*s.nC/b(1), s.nC*12.011, s.iter)
end
s = gibbs_CHON(T900, 'graphite', b, P_bar);
fprintf('Equilibrium gas (mol/h): H2 %.4f  CH4 %.4f  CO %.4f  CO2 %.4f  H2O %.4f\n', ...
        s.nH2, s.nCH4, s.nCO, s.nCO2, s.nH2O)
% Kim outlet from SI Table S7 (per kg CNT, converted with 2.54 g/h; treat with care)
fprintf('Kim outlet (S7, derived, mol/h): CH4 %.4f  CO %.4f  CO2 %.4f\n', ...
        0.81*2.54/16.043, 0.68*2.54/28.010, 0.12*2.54/44.010)

%% 4. Ceiling vs temperature
TC = 500:25:925;  T = TC + 273.15;
frac = zeros(2, numel(T));
for k = 1:2
    for j = 1:numel(T)
        frac(k,j) = gibbs_CHON(T(j), forms{k}, b, P_bar).nC / b(1);
    end
end
figure
plot(TC, 100*frac(1,:), 'k-', TC, 100*frac(2,:), 'r--', 'LineWidth', 1.5); hold on
plot([500 925], 100*C_cnt/b(1)*[1 1], 'b:', 'LineWidth', 1.5)
xlabel('Temperature (deg C)'); ylabel('Solid carbon / all feed carbon (%)')
legend('graphite','CNT (Gozzi)','Kim measured','Location','southeast'); grid on
disp('Stage 3b done')

%% Local functions (MATLAB needs them at the END of the file)
function s = gibbs_CHON(T, form, b, P)
% Equilibrium of H2, CH4, CO, CO2, H2O, N2 and one pure solid carbon.
% b = [C H O N] atom totals (mol/h). Three equilibrium relations + three atom balances.
    R  = 8.314;
    gC = 0;
    if strcmp(form, 'CNT'), gC = dmu_CNT(T); end            % J/mol
    dG1 = gC - dfG('CH4',T);                                % CH4 -> C + 2 H2
    dG2 = dfG('CO2',T) - dfG('CO',T) - dfG('H2O',T);        % CO + H2O -> CO2 + H2
    dG3 = dfG('H2O',T) + gC - dfG('CO',T);                  % CO + H2 -> C + H2O
    K   = exp(-[dG1 dG2 dG3] / (R*T));
    z   = [log(0.5*b(2)/2); log(1e-3*b(1)); log(0.5*b(3)); log(0.1*b(3)); log(0.1*b(3)); 0.8*b(1)];
    for it = 1:200
        F = resid(z, K, b, P);
        if max(abs(F)) < 1e-11, break, end
        J = zeros(6);
        for j = 1:6                                         % finite-difference Jacobian
            h = 1e-7*max(1, abs(z(j)));
            zp = z; zp(j) = zp(j) + h;
            J(:,j) = (resid(zp, K, b, P) - F) / h;
        end
        dz = -J \ F;
        step = 1;
        m = max(abs(dz(1:5)));
        if m > 2, step = 2/m; end                           % limit the step in log-moles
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
    ng  = nH2 + nCH4 + nCO + nCO2 + nH2O + b(4)/2;          % total gas incl. N2
    F = [ nCH4 + nCO + nCO2 + nC - b(1);                    % carbon balance
          4*nCH4 + 2*nH2 + 2*nH2O - b(2);                   % hydrogen balance
          nCO + 2*nCO2 + nH2O - b(3);                       % oxygen balance
          2*z(1) - z(2) - log(ng) + log(P) - log(K(1));     % CH4 = C + 2 H2
          z(4) + z(1) - z(3) - z(5) - log(K(2));            % water-gas shift
          z(5) + log(ng) - z(3) - z(1) - log(P) - log(K(3))];  % CO + H2 = C + H2O
end

function x = reduced_ceiling(T, form, C_tot, H_tot, n_inert, P)
% The earlier reduced model: only C, H2, CH4 (no oxygen). Returns solid carbon, mol/h.
    lo = max(0, C_tot - H_tot/4) + 1e-9;
    hi = C_tot - 1e-9;
    x  = fzero(@(x) red_balance(x, T, form, C_tot, H_tot, n_inert, P), [lo hi]);
end

function f = red_balance(x, T, form, C_tot, H_tot, n_inert, P)
    gC = 0;
    if strcmp(form, 'CNT'), gC = dmu_CNT(T); end
    nCH4 = C_tot - x;
    nH2  = (H_tot - 4*nCH4)/2;
    ng   = nCH4 + nH2 + n_inert;
    K    = exp(-(gC - dfG('CH4',T)) / (8.314*T));
    f    = nH2^2 * P / (nCH4 * ng) - K;
end

function d = dmu_CNT(T)
    d = 8250 - 11.72 .* T;                                  % J/mol, Gozzi 2007 via Jaworski 2018
end