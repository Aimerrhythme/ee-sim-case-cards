% buck_voltage_loop.m  Buck 变换器电压闭环 PI，负载阶跃（教学演示）
%
% 功率电路接续 buck-pwm：Vin = 12 V，fs = 10 kHz，L = 1 mH，给定 6 V，R = 6 Ω。
% 两处改动：C = 100 μF（buck-pwm 是 25 μF），电感串 rL = 0.1 Ω（铜阻 + 导通电阻合计）。
%
% 开关模型（sw）：按占空比通断，定步长 RK4，开通段、关断段各自约 d*200、(1-d)*200 步，
% 开关沿落在步长边界；关断时 iL 降到 0 则二极管截止（断续）。
% 平均模型（avg）：开关换成 d*Vin 的受控源，同样步长。
% 数字 PI：每个开关周期开头采样 vo，e = Vref - vo，u = Kp*e + z，d = sat(u, 0, Dmax)，
% z += Ki*Ts*e；钳位抗饱和在 (u > Dmax 且 e > 0) 或 (u < 0 且 e < 0) 时停止积分。
% 可选输入前馈：d = sat(u*Vin_nom/Vin, 0, Dmax)。
%
% S1：0 ms 给定 6 V；10 ms 负载 6 → 3 Ω；20 ms 恢复 6 Ω；30 ms 结束。
% S2：R = 6 Ω；10–20 ms 输入 12 V → 6 V。
% 指标用每个开关周期的平均电压：跌落 = Vref - 最低值；恢复时间 = 进入并保持在 Vref ± 1% 的时刻。
%
% 只用基础函数，不需要工具箱（频域裕度只在 Python 里算）。文件末尾的局部函数从 R2016b 起属于基础语言。
%
% 运行:
%   run('cases/buck-voltage-loop/matlab/buck_voltage_loop.m')

clear; clc;
if exist('OCTAVE_VERSION', 'builtin')
    set(0, 'DefaultFigureVisible', 'off');
    try
        graphics_toolkit('gnuplot');
    catch
        % 没有 gnuplot 时保持默认工具包；无显示环境下画图可能失败，计算部分不受影响
    end
end

P.Vin = 12; P.fs = 1e4; P.Ts = 1 / P.fs; P.L = 1e-3; P.C = 100e-6; P.rL = 0.1;
P.Vref = 6; P.Rlight = 6; P.Rheavy = 3; P.Dmax = 0.9; P.Dopen = 0.5;
P.Nper = 200; P.tOn = 10e-3; P.tOff = 20e-3; P.tEnd = 30e-3; P.band = 0.01 * P.Vref;
P.VinSag = 6;

names = {'PI-A', 'PI-B', 'PI-C', 'PI-D'};
gains = [0.02 60; 0.02 150; 0.02 20; 0.10 60];

fprintf('Buck voltage-mode PI loop, load step (MATLAB)\n');
f0 = 1 / (2 * pi * sqrt(P.L * P.C));
pl('f0_Hz', f0); pl('Z0_ohm', sqrt(P.L / P.C));
for R = [P.Rlight P.Rheavy]
    a2 = P.L * P.C * R; a1 = P.L + P.rL * R * P.C; a0 = R + P.rL;
    tag = sprintf('R%g', R);
    pl(['zeta_' tag], a1 / (2 * sqrt(a2 * a0)));
    pl(['Vo_open_D0.5_' tag '_V'], P.Dopen * P.Vin * R / (R + P.rL));
    pl(['D_needed_' tag], P.Vref * (R + P.rL) / (R * P.Vin));
end

openC = struct('kind', 'open', 'D', P.Dopen, 'Kp', 0, 'Ki', 0, 'aw', true, 'ff', false);
fprintf('[S1: startup 0-10 ms | load step 10-20 ms | release 20-30 ms]\n');
runs = struct();
models = {'sw', 'avg'};
for im = 1:2
    mdl = models{im};
    for k = 0:numel(names)
        if k == 0
            ctrl = openC; nm = 'open';
        else
            ctrl = openC; ctrl.kind = 'pi'; ctrl.Kp = gains(k, 1); ctrl.Ki = gains(k, 2); nm = names{k};
        end
        r = simBuck(P, mdl, ctrl, 'S1', P.C, [0 0]);
        st = winMetrics(P, r, 0, P.tOn);
        ld = winMetrics(P, r, P.tOn, P.tOff);
        rl = winMetrics(P, r, P.tOff, P.tEnd);
        p = ['S1_' mdl '_' nm];
        pl([p '_start_vmax_V'], st.vmax);
        pl([p '_start_trec_ms'], st.trec);
        pl([p '_Vend_6ohm_V'], st.vend);
        pl([p '_step_dip_V'], P.Vref - ld.vmin);
        pl([p '_step_trec_ms'], ld.trec);
        pl([p '_Vend_3ohm_V'], ld.vend);
        pl([p '_release_rise_V'], rl.vmax - P.Vref);
        pl([p '_release_trec_ms'], rl.trec);
        runs.([mdl '_' strrep(nm, '-', '')]) = r;
    end
end

fprintf('[C sweep, open loop, switched model, from open-loop steady state]\n');
voSS = P.Dopen * P.Vin * P.Rlight / (P.Rlight + P.rL);
Cs = [25e-6 100e-6 220e-6 470e-6];
csw = cell(1, numel(Cs));
for i = 1:numel(Cs)
    r = simBuck(P, 'sw', openC, 'S1', Cs(i), [voSS / P.Rlight, voSS]);
    pre = winMetrics(P, r, 0, P.tOn);
    lo = winMetrics(P, r, P.tOn, P.tOff);
    tag = sprintf('C%guF', Cs(i) * 1e6);
    pl(['open_' tag '_step_dip_from_pre_V'], pre.vend - lo.vmin);
    csw{i} = r;
end

fprintf('[S2: Vin 12 -> 6 V at 10 ms, back at 20 ms, R = 6 ohm]\n');
pia = openC; pia.kind = 'pi'; pia.Kp = gains(1, 1); pia.Ki = gains(1, 2);
s2 = {'open', openC; 'PI-A-noaw', setfield(pia, 'aw', false); 'PI-A', pia; 'PI-A-ff', setfield(pia, 'ff', true)};
s2r = cell(1, 4);
for i = 1:4
    r = simBuck(P, 'sw', s2{i, 2}, 'S2', P.C, [0 0]);
    sg = winMetrics(P, r, P.tOn, P.tOff);
    rc = winMetrics(P, r, P.tOff, P.tEnd);
    key = ['S2_sw_' s2{i, 1}];
    m = (r.tk >= P.tOn - 1e-12) & (r.tk < P.tOff - 1e-12);
    pl([key '_sag_Vend_V'], sg.vend);
    pl([key '_sag_saturated_ms'], sum(r.sat(m)) * P.Ts * 1e3);
    dd = r.duty(r.tk >= P.tOff - 1e-12);
    nh = find(dd < P.Dmax - 1e-12, 1) - 1;
    pl([key '_after20ms_d_at_Dmax_ms'], nh * P.Ts * 1e3);
    pl([key '_recover_overshoot_V'], rc.vmax - P.Vref);
    pl([key '_recover_trec_ms'], rc.trec);
    s2r{i} = r;
end

dif = abs(runs.sw_PIA.vavg - runs.avg_PIA.vavg);
pl('max_abs_vavg_diff_after_2ms_V', max(dif(runs.sw_PIA.tk >= 2e-3)));

% ---------------- 画图
half = 0.5 * P.Ts * 1e3;
fig = figure('Position', [50 50 1200 900]);
subplot(2, 2, 1); hold on;
r = runs.sw_PIA; ro = runs.sw_open;
plot(r.t * 1e3, r.vo, 'Color', [0.7 0.7 0.7]);
plot(r.tk * 1e3 + half, r.vavg, 'b', 'LineWidth', 1.4);
plot(runs.avg_PIA.tk * 1e3 + half, runs.avg_PIA.vavg, 'r--');
plot(ro.tk * 1e3 + half, ro.vavg, 'g');
ylim([0 9]); xlabel('t / ms'); ylabel('vo / V'); grid on;
legend('vo switched (PI-A)', 'cycle mean (PI-A)', 'averaged model', 'open loop D=0.5', 'Location', 'southeast');
title('S1: Vref 6 V, 10 ms R 6->3 ohm, 20 ms back to 6 ohm');
subplot(2, 2, 2); hold on;
cols = {'b', 'r', 'g', 'm'};
for k = 1:4
    rr = runs.(['sw_' strrep(names{k}, '-', '')]);
    plot(rr.tk * 1e3 + half, rr.vavg, cols{k});
end
ylim([3.5 9]); xlabel('t / ms'); ylabel('cycle-mean vo / V'); grid on;
legend(names, 'Location', 'northwest'); title('Kp / Ki comparison');
subplot(2, 2, 3); hold on;
for i = 1:numel(Cs)
    plot(csw{i}.tk * 1e3 + half, csw{i}.vavg, cols{i});
end
xlim([8 30]); ylim([3.5 8.5]); xlabel('t / ms'); ylabel('cycle-mean vo / V'); grid on;
legend('25 uF', '100 uF', '220 uF', '470 uF', 'Location', 'northwest'); title('open loop: first dip vs C');
subplot(2, 2, 4); hold on;
for i = 1:4
    plot(s2r{i}.tk * 1e3 + half, s2r{i}.vavg, cols{i});
end
xlim([5 30]); xlabel('t / ms'); ylabel('cycle-mean vo / V'); grid on;
legend(s2(:, 1), 'Location', 'northwest'); title('S2: Vin 12 -> 6 V for 10 ms');
here = fileparts(mfilename('fullpath'));
if isempty(here)
    here = pwd;
end
out = fullfile(here, '..', 'img', 'buck_voltage_loop_curves_matlab.png');
try
    print(fig, out, '-dpng', '-r120');
    fprintf('figure: %s\n', out);
catch err
    fprintf('figure not saved: %s\n', err.message);
end

% ---------------- 局部函数

function pl(key, val)
    fprintf('  %-40s = %.6f\n', key, val);
end

function r = simBuck(P, mdl, ctrl, scen, C, x0)
    nCyc = round(P.tEnd / P.Ts);
    nMax = nCyc * (P.Nper + 2);
    t = zeros(1, nMax); ilv = t; vov = t;
    tk = (0:nCyc - 1) * P.Ts;
    vavg = zeros(1, nCyc); duty = vavg; sat = false(1, nCyc);
    il = x0(1); vo = x0(2); z = 0; p = 0;
    for k = 1:nCyc
        t0 = (k - 1) * P.Ts;
        R = P.Rlight; vin = P.Vin;
        if strcmp(scen, 'S1') && t0 >= P.tOn - 1e-12 && t0 < P.tOff - 1e-12
            R = P.Rheavy;
        end
        if strcmp(scen, 'S2') && t0 >= P.tOn - 1e-12 && t0 < P.tOff - 1e-12
            vin = P.VinSag;
        end
        if strcmp(ctrl.kind, 'open')
            d = ctrl.D;
        else
            e = P.Vref - vo;
            u = ctrl.Kp * e + z;
            g = 1;
            if ctrl.ff
                g = P.Vin / vin;
            end
            dr = u * g;
            d = min(max(dr, 0), P.Dmax);
            holdI = (dr > P.Dmax && e > 0) || (dr < 0 && e < 0);
            sat(k) = dr > P.Dmax || dr < 0;
            if ~ctrl.aw || ~holdI
                z = z + ctrl.Ki * P.Ts * e;
            end
        end
        duty(k) = d;
        if strcmp(mdl, 'sw')
            nOn = ceil(d * P.Nper - 1e-9); nOff = ceil((1 - d) * P.Nper - 1e-9);
            segs = zeros(0, 3);
            if nOn > 0
                segs(end + 1, :) = [1, d * P.Ts / nOn, nOn];
            end
            if nOff > 0
                segs(end + 1, :) = [0, (1 - d) * P.Ts / nOff, nOff];
            end
        else
            segs = [d, P.Ts / P.Nper, P.Nper];
        end
        area = 0; tt = t0;
        for s = 1:size(segs, 1)
            q = segs(s, 1); h = segs(s, 2); n = segs(s, 3);
            for j = 1:n
                idle = strcmp(mdl, 'sw') && q == 0 && il <= 0;
                if idle
                    a1 = 0; b1 = -vo / (R * C);
                    v2 = vo + 0.5 * h * b1; a2 = 0; b2 = -v2 / (R * C);
                    v3 = vo + 0.5 * h * b2; a3 = 0; b3 = -v3 / (R * C);
                    v4 = vo + h * b3; a4 = 0; b4 = -v4 / (R * C);
                else
                    a1 = (q * vin - vo - P.rL * il) / P.L; b1 = (il - vo / R) / C;
                    i2 = il + 0.5 * h * a1; v2 = vo + 0.5 * h * b1;
                    a2 = (q * vin - v2 - P.rL * i2) / P.L; b2 = (i2 - v2 / R) / C;
                    i3 = il + 0.5 * h * a2; v3 = vo + 0.5 * h * b2;
                    a3 = (q * vin - v3 - P.rL * i3) / P.L; b3 = (i3 - v3 / R) / C;
                    i4 = il + h * a3; v4 = vo + h * b3;
                    a4 = (q * vin - v4 - P.rL * i4) / P.L; b4 = (i4 - v4 / R) / C;
                end
                vp = vo;
                il = il + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4);
                vo = vo + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4);
                if strcmp(mdl, 'sw') && q == 0 && il < 0
                    il = 0;
                end
                area = area + 0.5 * (vp + vo) * h;
                tt = tt + h; p = p + 1;
                t(p) = tt; ilv(p) = il; vov(p) = vo;
            end
        end
        vavg(k) = area / P.Ts;
    end
    r.t = t(1:p); r.il = ilv(1:p); r.vo = vov(1:p);
    r.tk = tk; r.vavg = vavg; r.duty = duty; r.sat = sat;
end

function m = winMetrics(P, r, ta, tb)
    sel = (r.tk >= ta - 1e-12) & (r.tk < tb - 1e-12);
    va = r.vavg(sel);
    bad = find(abs(va - P.Vref) > P.band);
    if isempty(bad)
        m.trec = 0;
    elseif bad(end) == numel(va)
        m.trec = NaN;
    else
        m.trec = bad(end) * P.Ts * 1e3;
    end
    m.vmin = min(va); m.vmax = max(va);
    m.vend = mean(va(end - 9:end));
end
