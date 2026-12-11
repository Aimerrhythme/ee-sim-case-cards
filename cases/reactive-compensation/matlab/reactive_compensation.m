% reactive_compensation.m  并联电容无功补偿：cosφ 提升与过补偿（教学演示）
%
% 三相 380 V / 50 Hz 电源经线路阻抗 Rs + jXs 给星形 RL 负载供电，负载母线上并联星形电容组。
% 三相对称，用 αβ 分量计算。状态：
%   未投电容:  is = il,  (Ls + kL) dis/dt = e - (Rs + kR) is
%   投入电容:  Ls dis/dt = e - Rs is - v;  kL dil/dt = v - kR il;  C dv/dt = is - il
%   k 是负载阻抗倍数：k = 1 满载，k = 2 半载（功率因数不变）。
% 投入瞬间假定电容电压等于当时的母线电压；电容电压为 0 的投入另算，只用来说明合闸冲击。
% 时域用定步长 RK4（每周期 400 步）。稳态量同时用相量法直接算，两者互相对照。
% 符号约定：电流滞后电压（感性）时 φ > 0、Q > 0；超前（容性）时 φ < 0、Q < 0。
%
% 时间线：0-60 ms 满载、未补偿；60 ms 投入 450 μF；260 ms 负载减为半载，电容不切；440 ms 结束。
%
% 只用基础函数，不需要工具箱。文件末尾的局部函数从 R2016b 起属于基础语言。
%
% 运行:
%   run('cases/reactive-compensation/matlab/reactive_compensation.m')

clear; clc;
if exist('OCTAVE_VERSION', 'builtin')
    set(0, 'DefaultFigureVisible', 'off');
    try
        graphics_toolkit('gnuplot');
    catch
    end
end

P.UN = 380; P.f = 50; P.w = 2 * pi * P.f; P.E = P.UN / sqrt(3);
P.Rs = 0.02; P.Xs = 0.08; P.Ls = P.Xs / P.w;
P.R0 = 2.4; P.L0 = 7.6e-3; P.C = 450e-6;
P.tSw = 0.06; P.tLoad = 0.26; P.tEnd = 0.44; P.kLight = 2;
P.dt = 1 / (P.f * 400);

fprintf('Shunt capacitor reactive power compensation (MATLAB)\n');
fprintf('[parameters]\n');
Zl = complex(P.R0, P.w * P.L0);
pl('load_pf_R_over_Z', P.R0 / abs(Zl));
pl('Ls_mH', P.Ls * 1e3);
pl('Xl_ohm', P.w * P.L0);
pl('f_res_Ls_C_Hz', 1 / (2 * pi * sqrt(P.Ls * P.C)));

base = phasor(P, 0, 1);
comp = phasor(P, P.C, 1);
fprintf('[phasor steady state, full load]\n');
tags = {'nocomp', 'C450'}; ds = {base, comp};
keys = {'I', 'VLL', 'P', 'Q', 'pf', 'ang', 'Il', 'Ic', 'Ploss', 'S', 'QL', 'QC'};
for t = 1:2
    for k = 1:numel(keys)
        pl([tags{t} '_' keys{k}], ds{t}.(keys{k}));
    end
end
pl('Qc_450uF_at_380V_var', P.w * P.C * P.UN ^ 2);
pl('source_current_drop_pct', (1 - comp.I / base.I) * 100);
pl('line_loss_drop_pct', (1 - comp.Ploss / base.Ploss) * 100);

fprintf('[textbook sizing Qc = P (tan phi1 - tan phi2), from pre-compensation P and bus voltage]\n');
for tgt = [0.90 0.95 1.00]
    Qc = base.P * (tan(acos(base.pf)) - tan(acos(tgt)));
    Cy = Qc / (P.w * base.VLL ^ 2);
    d = phasor(P, Cy, 1);
    tg = sprintf('%.2f', tgt);
    pl(['target_' tg '_Qc_var'], Qc);
    pl(['target_' tg '_Cstar_uF'], Cy * 1e6);
    pl(['target_' tg '_Cdelta_uF'], Cy * 1e6 / 3);
    pl(['target_' tg '_pf_check'], d.pf);
    pl(['target_' tg '_ang_check'], d.ang);
end

fprintf('[C sweep, full load, phasor]\n');
cus = 0:50:1300;
sw = zeros(numel(cus), 6);
for j = 1:numel(cus)
    d = phasor(P, cus(j) * 1e-6, 1);
    sw(j, :) = [d.I, d.VLL, d.P, d.Q, d.pf, d.ang];
    fprintf('  C=%5d uF  I=%.3f A  V=%.3f V  P=%.1f W  Q=%.1f var  pf=%.4f  phi=%.3f deg  Ploss=%.1f W\n', ...
        cus(j), d.I, d.VLL, d.P, d.Q, d.pf, d.ang, d.Ploss);
end
cs = linspace(0, 1200e-6, 12001);
ii = zeros(size(cs));
for j = 1:numel(cs)
    d = phasor(P, cs(j), 1); ii(j) = d.I;
end
[~, j] = min(ii);
dm = phasor(P, cs(j), 1);
pl('C_at_min_source_current_uF', cs(j) * 1e6);
pl('min_source_current_A', dm.I);
pl('pf_at_min_source_current', dm.pf);
pl('phi_at_min_source_current_deg', dm.ang);

fprintf('[load level, same pf, C = 450 uF kept in, phasor]\n');
ks = [1 1.5 2 3 4];
Ia = zeros(size(ks)); Ib = zeros(size(ks)); angb = zeros(size(ks));
for j = 1:numel(ks)
    a = phasor(P, 0, ks(j)); b = phasor(P, P.C, ks(j));
    Ia(j) = a.I; Ib(j) = b.I; angb(j) = b.ang;
    fprintf(['  k=%.1f  noC: I=%.3f A V=%.3f V P=%.1f W | C450: I=%.3f A V=%.3f V P=%.1f W ' ...
        'Q=%.1f var pf=%.4f phi=%.3f deg Il=%.3f A Ic=%.3f A\n'], ...
        ks(j), a.I, a.VLL, a.P, b.I, b.VLL, b.P, b.Q, b.pf, b.ang, b.Il, b.Ic);
end

fprintf('[time domain RK4]\n');
r = simulate(P, P.C, true, true, 0);
names = {'before_0.02_0.06', 'comp_full_0.20_0.26', 'comp_half_0.38_0.44'};
wins = [0.02 0.06; 0.20 0.26; 0.38 0.44];
td = cell(1, 3);
wk = {'I', 'VLL', 'P', 'Q', 'pf', 'ang', 'Il', 'Ic'};
for j = 1:3
    td{j} = window(P, r, wins(j, 1), wins(j, 2));
    for k = 1:numel(wk)
        pl(['td_' names{j} '_' wk{k}], td{j}.(wk{k}));
    end
end
[pk, tpk] = peak_mag(r, P.tSw, P.tSw + 0.04, P.tSw, 'isa', 'isb');
pl('td_switch_peak_source_current_mag_A', pk); pl('td_switch_peak_time_after_ms', tpk);
[pk, tpk] = peak_mag(r, P.tSw, P.tSw + 0.04, P.tSw, 'ica', 'icb');
pl('td_switch_peak_cap_current_mag_A', pk); pl('td_switch_peak_cap_time_after_ms', tpk);
m = r.t >= P.tSw & r.t < P.tSw + 0.04;
pl('td_switch_peak_phase_voltage_V', max(sqrt(r.va(m) .^ 2 + r.vb(m) .^ 2)));
pl('steady_phase_voltage_peak_comp_V', comp.VLL * sqrt(2) / sqrt(3));

r2 = simulate(P, P.C, true, false, 0.40);
m = r2.t >= P.tSw;
tt = r2.t(m);
mag = sqrt(r2.isa(m) .^ 2 + r2.isb(m) .^ 2);
st = sqrt(2) * comp.I;
idx = find(abs(mag - st) > 0.01 * st);
pl('td_switch_settle_1pct_ms', (tt(idx(end)) - P.tSw) * 1e3);

r3 = simulate(P, P.C, false, false, 0.16);
[pk, tpk] = peak_mag(r3, P.tSw, P.tSw + 0.02, P.tSw, 'isa', 'isb');
pl('td_discharged_switch_peak_source_current_mag_A', pk);
pl('td_discharged_switch_peak_time_after_ms', tpk);
m = r3.t >= P.tSw & r3.t < P.tSw + 0.02;
pl('td_discharged_switch_peak_phase_voltage_V', max(abs(r3.va(m))));

fprintf('[check: time domain vs phasor, relative difference]\n');
refs = {base, comp, phasor(P, P.C, P.kLight)};
for j = 1:3
    for k = {'I', 'VLL', 'P'}
        kk = k{1};
        pl(['rel_' names{j} '_' kk], abs(td{j}.(kk) - refs{j}.(kk)) / abs(refs{j}.(kk)));
    end
    pl(['abs_' names{j} '_ang_deg'], abs(td{j}.ang - refs{j}.ang));
end

try
    fig = figure('Position', [50 50 1500 820]);
    tms = r.t * 1e3;
    segs = [0 60; 200 260; 380 440];
    titles = {'满载、未补偿', '满载、投入 450 \muF 后', '半载、450 \muF 未切（过补偿）'};
    for j = 1:3
        subplot(2, 3, j);
        m = tms >= segs(j, 1) & tms <= segs(j, 2);
        plot(tms(m), r.va(m), 'b'); hold on;
        plot(tms(m), r.isa(m), 'r'); plot(tms(m), r.ila(m), 'g--'); plot(tms(m), r.ica(m), 'm:');
        grid on; xlabel('t (ms)'); title(titles{j});
        legend('va (V)', 'isa (A)', 'ila (A)', 'ica (A)', 'Location', 'northoutside', 'Orientation', 'horizontal');
    end
    subplot(2, 3, 4);
    m = tms >= 30;
    plot(tms(m), sqrt(r.isa(m) .^ 2 + r.isb(m) .^ 2) / sqrt(2), 'r'); grid on;
    xlabel('t (ms)'); ylabel('A'); title('电源电流 |i\alpha\beta|/\surd2');
    subplot(2, 3, 5);
    plot(cus, sw(:, 1), 'ro-'); hold on; plot(cus, sw(:, 6), 'g^-'); grid on;
    xlabel('C (\muF)'); legend('I (A)', '\phi (°)', 'Location', 'northwest'); title('满载电容扫描');
    subplot(2, 3, 6);
    bar([Ia(:), Ib(:)]); grid on; set(gca, 'XTickLabel', {'1', '1.5', '2', '3', '4'});
    xlabel('k'); ylabel('A'); legend('未补偿', '450 \muF'); title('负载变轻、电容不切');
    here = fileparts(mfilename('fullpath'));
    out = fullfile(here, '..', 'img', 'reactive_compensation_curves_matlab.png');
    print(fig, out, '-dpng', '-r120');
    fprintf('saved %s\n', out);
catch err
    fprintf('plot skipped: %s\n', err.message);
end

function pl(key, value)
    fprintf('  %-40s = %.6f\n', key, value);
end

function d = phasor(P, C, k)
    Zs = complex(P.Rs, P.Xs);
    Zl = k * complex(P.R0, P.w * P.L0);
    if C == 0
        Zp = Zl;
    else
        Zp = 1 / (1 / Zl + 1j * P.w * C);
    end
    I = P.E / (Zs + Zp);
    V = I * Zp;
    S = 3 * V * conj(I);
    Il = V / Zl;
    if C == 0
        Ic = 0;
    else
        Ic = V * 1j * P.w * C;
    end
    d.I = abs(I); d.VLL = abs(V) * sqrt(3); d.P = real(S); d.Q = imag(S);
    d.S = abs(S); d.pf = real(S) / abs(S); d.ang = angle(V / I) * 180 / pi;
    d.Il = abs(Il); d.Ic = abs(Ic); d.Ploss = 3 * abs(I) ^ 2 * P.Rs;
    d.QL = 3 * abs(Il) ^ 2 * imag(Zl); d.QC = 3 * abs(Ic) ^ 2 / (P.w * max(C, eps)) * (C > 0);
end

function [ts, xs] = rk4(P, f, t0, t1, x0)
    n = round((t1 - t0) / P.dt);
    ts = t0 + P.dt * (0:n)';
    xs = zeros(n + 1, numel(x0));
    x = x0(:)';
    xs(1, :) = x;
    for i = 1:n
        t = ts(i);
        k1 = f(t, x);
        k2 = f(t + P.dt / 2, x + P.dt / 2 * k1);
        k3 = f(t + P.dt / 2, x + P.dt / 2 * k2);
        k4 = f(t + P.dt, x + P.dt * k3);
        x = x + P.dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        xs(i + 1, :) = x;
    end
end

function e = src(P, t)
    e = [sqrt(2) * P.E * cos(P.w * t), sqrt(2) * P.E * sin(P.w * t)];
end

function dx = f_no(P, t, x)
    e = src(P, t);
    Lt = P.Ls + P.L0; Rt = P.Rs + P.R0;
    dx = [(e(1) - Rt * x(1)) / Lt, (e(2) - Rt * x(2)) / Lt];
end

function dx = f_cap(P, t, x, C, k)
    e = src(P, t);
    dx = [(e(1) - P.Rs * x(1) - x(5)) / P.Ls, (e(2) - P.Rs * x(2) - x(6)) / P.Ls, ...
          (x(5) - k * P.R0 * x(3)) / (k * P.L0), (x(6) - k * P.R0 * x(4)) / (k * P.L0), ...
          (x(1) - x(3)) / C, (x(2) - x(4)) / C];
end

function r = simulate(P, C, precharge, withLoad, tEnd)
    if tEnd == 0
        tEnd = P.tEnd;
    end
    Zs = complex(P.Rs, P.Xs); Zl = complex(P.R0, P.w * P.L0);
    I0 = P.E / (Zs + Zl);
    x0 = [sqrt(2) * real(I0), sqrt(2) * imag(I0)];
    [t1, x1] = rk4(P, @(t, x) f_no(P, t, x), 0, P.tSw, x0);
    e1 = [sqrt(2) * P.E * cos(P.w * t1), sqrt(2) * P.E * sin(P.w * t1)];
    dia = (e1(:, 1) - (P.Rs + P.R0) * x1(:, 1)) / (P.Ls + P.L0);
    dib = (e1(:, 2) - (P.Rs + P.R0) * x1(:, 2)) / (P.Ls + P.L0);
    va = e1(:, 1) - P.Rs * x1(:, 1) - P.Ls * dia;
    vb = e1(:, 2) - P.Rs * x1(:, 2) - P.Ls * dib;
    z = zeros(size(t1));
    parts = {[t1, x1(:, 1), x1(:, 2), x1(:, 1), x1(:, 2), va, vb, z, z]};
    if precharge
        vc = [va(end), vb(end)];
    else
        vc = [0, 0];
    end
    x = [x1(end, 1), x1(end, 2), x1(end, 1), x1(end, 2), vc];
    if withLoad
        segs = [P.tSw, P.tLoad, 1; P.tLoad, tEnd, P.kLight];
    else
        segs = [P.tSw, tEnd, 1];
    end
    for s = 1:size(segs, 1)
        a = segs(s, 1); b = segs(s, 2); k = segs(s, 3);
        [ts, xs] = rk4(P, @(t, x) f_cap(P, t, x, C, k), a, b, x);
        x = xs(end, :);
        ts = ts(2:end); xs = xs(2:end, :);
        parts{end + 1} = [ts, xs, xs(:, 1) - xs(:, 3), xs(:, 2) - xs(:, 4)]; %#ok<AGROW>
    end
    A = vertcat(parts{:});
    r.t = A(:, 1); r.isa = A(:, 2); r.isb = A(:, 3); r.ila = A(:, 4); r.ilb = A(:, 5);
    r.va = A(:, 6); r.vb = A(:, 7); r.ica = A(:, 8); r.icb = A(:, 9);
end

function d = window(P, r, t1, t2)
    m = r.t >= t1 - 1e-12 & r.t < t2 - 1e-12;
    t = r.t(m); n = sum(m);
    V = sum((r.va(m) + 1j * r.vb(m)) .* exp(-1j * P.w * t)) / n / sqrt(2);
    I = sum((r.isa(m) + 1j * r.isb(m)) .* exp(-1j * P.w * t)) / n / sqrt(2);
    S = 3 * V * conj(I);
    d.VLL = sqrt(mean(r.va(m) .^ 2 + r.vb(m) .^ 2) / 2) * sqrt(3);
    d.I = sqrt(mean(r.isa(m) .^ 2 + r.isb(m) .^ 2) / 2);
    d.P = mean(1.5 * (r.va(m) .* r.isa(m) + r.vb(m) .* r.isb(m)));
    d.Q = imag(S);
    d.pf = d.P / (sqrt(3) * d.VLL * d.I);
    d.ang = angle(V / I) * 180 / pi;
    d.Il = sqrt(mean(r.ila(m) .^ 2 + r.ilb(m) .^ 2) / 2);
    d.Ic = sqrt(mean(r.ica(m) .^ 2 + r.icb(m) .^ 2) / 2);
end

function [pk, tpk] = peak_mag(r, a, b, t0, ka, kb)
    m = r.t >= a - 1e-12 & r.t < b - 1e-12;
    mag = sqrt(r.(ka)(m) .^ 2 + r.(kb)(m) .^ 2);
    [pk, j] = max(mag);
    tt = r.t(m);
    tpk = (tt(j) - t0) * 1e3;
end
