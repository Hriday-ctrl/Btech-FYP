% sweeps.m - sensitivity of the equilibrium ceiling for Kim's gas
% Needs dfG.m and gibbs_CHON.m in the same folder. Local functions at the END (MATLAB order).
clear; clc; close all

%% 1. Kim's gas -> atom totals (same as ceiling_full.m)
names = {'H2','CH4','C2H4','C2H2','C2H6','C3H6','C3H8','C3H4','C4H8','C5H10','CO','CO2','N2'};
vol   = [2.285 4.625 4.055 0.095 0.34 0.865 0.02 0.08 0.34 0.12 0.965 0.52 85.69];
atoms = [0 2 0 0;  1 4 0 0;  2 4 0 0;  2 2 0 0;  2 6 0 0;  3 6 0 0;  3 8 0 0; ...
    3 4 0 0;  4 8 0 0;  5 10 0 0; 1 0 1 0;  1 0 2 0;  0 0 0 2];   % [C H O N]
n_tot   = 101325 * (1.3*60/1000) / (8.314*298.15);     % mol/h (ASSUMPTION: ambient flow)
n       = n_tot * vol / sum(vol);
b0      = n * atoms;
iN2     = strcmp(names, 'N2');
f0      = vol(iN2) / sum(vol);                         % Kim's N2 fraction (0.857)
n_nonN2 = n_tot - n(iN2);                              % mol/h of everything except N2
P0 = 1.01325;  T900 = 1173.15;  C_cnt = 2.54/12.011;
base = ceil_pct(T900, 'CNT', f0, 1, P0, 0, b0, n_nonN2);
fprintf('Base case (CNT, 900 C, Kim gas): ceiling %.1f %% of all C\n', base)

%% 2. Sweep: N2 fraction at 900 C (reactive gas flow kept fixed)
f = 0:0.05:0.95;
pg = zeros(size(f));  pc = pg;
for j = 1:numel(f)
    pg(j) = ceil_pct(T900, 'graphite', f(j), 1, P0, 0, b0, n_nonN2);
    pc(j) = ceil_pct(T900, 'CNT',      f(j), 1, P0, 0, b0, n_nonN2);
end
fprintf('N2 fraction 0 -> 0.95: graphite %.1f -> %.1f %%\n', pg(1), pg(end))
figure
plot(100*f, pg, 'k-', 100*f, pc, 'r--', 'LineWidth', 1.5); hold on
plot(100*f0*[1 1], [min(pg) 100], 'b:')
xlabel('N_2 in feed gas (vol %)'); ylabel('Ceiling: solid carbon / all feed carbon (%)')
legend('graphite','CNT (Gozzi)','Kim gas','Location','southeast'); grid on

%% 3. Sweep: CNT offset delta vs temperature
TC = 500:25:925;  T = TC + 273.15;
deltas = [-5 0 5 10] * 1000;                           % J/mol
res = zeros(numel(deltas), numel(T));  gr = zeros(1, numel(T));
for j = 1:numel(T)
    gr(j) = ceil_pct(T(j), 'graphite', f0, 1, P0, 0, b0, n_nonN2);
    for k = 1:numel(deltas)
        res(k,j) = ceil_pct(T(j), 'CNT', f0, 1, P0, deltas(k), b0, n_nonN2);
    end
end
figure
plot(TC, gr, 'k-', TC, res', '--', 'LineWidth', 1.3); hold on
plot([500 925], 100*C_cnt/b0(1)*[1 1], 'b:', 'LineWidth', 1.5)
xlabel('Temperature (deg C)'); ylabel('Ceiling (% of all C)')
legend('graphite','delta -5','delta 0','delta +5','delta +10 kJ/mol','Kim measured','Location','southeast'); grid on
i500 = find(TC == 500);  i900 = find(TC == 900);
fprintf('delta -5..+10 kJ/mol: ceiling at 500 C %.1f..%.1f %%, at 900 C %.1f..%.1f %%\n', ...
    res(1,i500), res(end,i500), res(1,i900), res(end,i900))

%% 4. Flow basis: how Kim's measured share of carbon changes (the ceiling does not)
fprintf('Kim measured share of all C (2.54 g/h): flow x0.5 %.1f %%, x1 %.1f %%, x2 %.1f %%\n', ...
    100*C_cnt/(0.5*b0(1)), 100*C_cnt/b0(1), 100*C_cnt/(2*b0(1)))
fprintf('Using Fig. 7 (0.92 g/h): %.1f %%\n', 100*(0.92/12.011)/b0(1))

%% 5. Tornado: effect on the 900 C CNT ceiling when one input changes
labels = {'Temperature 800 / 925 C', 'N2 fraction 0.50 / 0.95', 'CNT offset -5 / +10 kJ/mol', ...
    'Pressure 0.5 / 2 bar', 'Oxygen x0.8 / x1.2'};
lo = [ceil_pct(1073.15,'CNT',f0,1,P0,0,b0,n_nonN2), ceil_pct(T900,'CNT',0.50,1,P0,0,b0,n_nonN2), ...
    ceil_pct(T900,'CNT',f0,1,P0,-5000,b0,n_nonN2), ceil_pct(T900,'CNT',f0,1,0.5,0,b0,n_nonN2), ...
    ceil_pct(T900,'CNT',f0,0.8,P0,0,b0,n_nonN2)];
hi = [ceil_pct(1198.15,'CNT',f0,1,P0,0,b0,n_nonN2), ceil_pct(T900,'CNT',0.95,1,P0,0,b0,n_nonN2), ...
    ceil_pct(T900,'CNT',f0,1,P0,10000,b0,n_nonN2), ceil_pct(T900,'CNT',f0,1,2,0,b0,n_nonN2), ...
    ceil_pct(T900,'CNT',f0,1.2,P0,0,b0,n_nonN2)];
for k = 1:numel(labels)
    fprintf('%-28s %.1f / %.1f %%\n', labels{k}, lo(k), hi(k))
end
figure
[~, order] = sort(abs(hi - lo));
barh([lo(order) - base; hi(order) - base]');
set(gca, 'YTick', 1:numel(labels), 'YTickLabel', labels(order)); grid on
legend('low value', 'high value', 'Location', 'southeast')
xlabel('Change in ceiling vs base (percentage points)'); title('Tornado: 900 C CNT ceiling')
disp('Sweeps done')

%% Local functions (MATLAB needs them at the END of the file)
function p = ceil_pct(T, form, f, oscale, P, delta, b0, n_nonN2)
nN2 = f/(1-f) * n_nonN2;                           % N2 set by the dilution fraction
b   = [b0(1) b0(2) oscale*b0(3) 2*nN2];            % [C H O N]
s   = gibbs_CHON(T, form, b, P, delta);
p   = 100 * s.nC / b(1);
end