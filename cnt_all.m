% cnt_all.m - everything in one file (MATLAB: local functions go at the END)
clear; clc;
Tx_gr  = fzero(@(T) dG_decomp(T, 'graphite'), 800);
Tx_cnt = fzero(@(T) dG_decomp(T, 'CNT'), 800);
fprintf('dG = 0 at %.1f K (graphite) and %.1f K (CNT)\n', Tx_gr, Tx_cnt)
assert(abs(Tx_gr  - 819) < 2)      % Gozzi 2007, Fig. 8
assert(abs(Tx_cnt - 809) < 2)
for TC = [700 800 900]
    T = TC + 273.15;
    fprintf('%d C: graphite %.1f %%, CNT %.1f %%\n', TC, ...
        100*ch4_conversion(T,'graphite'), 100*ch4_conversion(T,'CNT'))
end
disp('Tests passed')

function d = dmu_CNT(T, delta)
if nargin < 2
    delta = 0;
end
d = 8250 - 11.72 .* T + delta;     % J/mol, Gozzi 2007 via Jaworski 2018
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

function dG = dG_decomp(T, form, delta)
if nargin < 3
    delta = 0;
end
dG = -dfG_CH4(T);
if strcmp(form, 'CNT')
    dG = dG + dmu_CNT(T, delta);
end
end

function a = ch4_conversion(T, form, P_bar)
if nargin < 3
    P_bar = 1;
end
R  = 8.314;
K  = exp(-dG_decomp(T, form) ./ (R .* T));
Kp = K ./ P_bar;
a  = sqrt(Kp ./ (4 + Kp));
end