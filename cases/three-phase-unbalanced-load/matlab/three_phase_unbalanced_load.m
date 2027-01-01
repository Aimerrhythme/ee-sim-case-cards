% 三相不对称负载的星形连接：中性线通断与中性点偏移（three-phase-unbalanced-load）
% 对称电源 380 V / 50 Hz。A 相 22 Ω，B 相 44 Ω，C 相 22 Ω + j22 Ω。
% 节点电压法与定步长 RK4 互相对照。只用基础函数，不需要工具箱。
% 文件末尾的局部函数从 R2016b 起属于基础语言。
%
% 运行:
%   run('cases/three-phase-unbalanced-load/matlab/three_phase_unbalanced_load.m')
clear; clc;
if exist('OCTAVE_VERSION', 'builtin')
    set(0, 'DefaultFigureVisible', 'off');
    try
        graphics_toolkit('gnuplot');
    catch
    end
end

P.UN = 380; P.f = 50; P.w = 2*pi*P.f; P.E = P.UN/sqrt(3);
P.RA = 22; P.RB = 44; P.RC = 22; P.XC = 22; P.LC = P.XC/P.w;
P.RN = 5; P.NPER = 1000; P.dt = 1/(P.f*P.NPER); P.Tend = 0.12;
P.EA = P.E; P.EB = P.E*exp(-1j*2*pi/3); P.EC = P.E*exp(1j*2*pi/3);
P.ZA = P.RA; P.ZB = P.RB; P.ZC = P.RC + 1j*P.XC;

fprintf('Three-phase unbalanced star load, neutral shift (MATLAB)\n[parameters]\n');
kv('E_phase_V', P.E); kv('Lc_mH', P.LC*1e3); kv('Xc_ohm', P.XC);
kv('Zc_mag_ohm', abs(P.ZC)); kv('Zc_ang_deg', angle(P.ZC)*180/pi);
kv('IA_balanced_A', P.E/P.RA);

cases.solid = solve_phasor(P, 0, false, false, false, P.ZA, P.ZB, P.ZC);
cases.rn5 = solve_phasor(P, 5, false, false, false, P.ZA, P.ZB, P.ZC);
cases.open = solve_phasor(P, 0, true, false, false, P.ZA, P.ZB, P.ZC);
cases.aopen_open = solve_phasor(P, 0, true, true, false, P.ZA, P.ZB, P.ZC);
cases.short_open = solve_phasor(P, 0, true, false, true, P.ZA, P.ZB, P.ZC);
cases.balanced_open = solve_phasor(P, 0, true, false, false, 22, 22, 22);

print_case('phasor, solid neutral RN = 0', cases.solid);
print_case('phasor, RN = 5 ohm', cases.rn5);
print_case('phasor, neutral open', cases.open);
print_case('phasor, neutral open and A open', cases.aopen_open);
print_case('phasor, neutral open and A short', cases.short_open);
print_case('phasor, balanced 22 ohm, neutral open', cases.balanced_open);

fprintf('[RN sweep, main unbalanced load, phasor]\n');
fprintf('    RN_ohm    UNN_V    UNN_deg     Vmax_V      IN_A\n');
rn_list = [0 0.5 1 2 5 10 20 50 100];
rn_sweep = zeros(numel(rn_list), 4);
for k = 1:numel(rn_list)
    d = solve_phasor(P, rn_list(k), false, false, false, P.ZA, P.ZB, P.ZC);
    rn_sweep(k,:) = [rn_list(k), d.UNN_mag, d.Vmax, d.IN_mag];
    fprintf('  %8.1f  %8.3f  %8.3f  %8.3f  %8.3f\n', rn_list(k), d.UNN_mag, d.UNN_ang, d.Vmax, d.IN_mag);
end
d = cases.open;
fprintf('  %8s  %8.3f  %8.3f  %8.3f  %8.3f\n', 'open', d.UNN_mag, d.UNN_ang, d.Vmax, d.IN_mag);

fprintf('[unbalance sweep, RA = RB = 22 ohm, RC = 22/alpha]\n');
fprintf('   alpha    RC_ohm   UNN_open   Vmax_open   UNN_RN5   Vmax_RN5    IN_solid\n');
alphas = [1 1.25 1.5 2 3 4];
unb = zeros(numel(alphas), 4);
for k = 1:numel(alphas)
    rc = 22/alphas(k);
    d0 = solve_phasor(P, 0, true, false, false, 22, 22, rc);
    d5 = solve_phasor(P, 5, false, false, false, 22, 22, rc);
    ds = solve_phasor(P, 0, false, false, false, 22, 22, rc);
    unb(k,:) = [alphas(k), d0.UNN_mag, d5.UNN_mag, d0.Vmax];
    fprintf('  %6.2f  %8.4f  %9.3f  %10.3f  %8.3f  %9.3f  %10.3f\n', ...
        alphas(k), rc, d0.UNN_mag, d0.Vmax, d5.UNN_mag, d5.Vmax, ds.IN_mag);
end

fprintf('[time domain RK4, dt = 20 us, last cycle vs phasor]\n');
waves.solid = simulate_case(P, 0, false, false, false, P.RA, P.RB, false);
waves.rn5 = simulate_case(P, 5, false, false, false, P.RA, P.RB, false);
waves.open = simulate_case(P, 0, true, false, false, P.RA, P.RB, false);
waves.aopen_open = simulate_case(P, 0, true, true, false, P.RA, P.RB, false);
waves.short_open = simulate_case(P, 0, true, false, true, P.RA, P.RB, false);
waves.balanced_open = simulate_case(P, 0, true, false, false, 22, 22, true);

names = {'solid','rn5','open','aopen_open','short_open','balanced_open'};
fail = {};
for k = 1:numel(names)
    nm = names{k};
    td = last_cycle_metrics(waves.(nm), P);
    ph = cases.(nm);
    [mag_err, ang_err] = compare_td(td, ph);
    kv(['td_' nm '_UNN_mag'], td.UNN_mag);
    kv(['td_' nm '_IN_mag'], td.IN_mag);
    kv(['td_' nm '_Vmax'], td.Vmax);
    kv(['td_' nm '_mag_rel_err'], mag_err);
    kv(['td_' nm '_ang_err_deg'], ang_err);
    if mag_err > 2e-4, fail{end+1} = [nm ' mag']; end %#ok<AGROW>
    if ang_err > 0.05, fail{end+1} = [nm ' ang']; end %#ok<AGROW>
    if abs(ph.kcl) > 1e-9, fail{end+1} = [nm ' kcl']; end %#ok<AGROW>
end
if cases.solid.UNN_mag > 1e-9, fail{end+1} = 'solid UNN'; end
if cases.open.IN_mag > 1e-9, fail{end+1} = 'open IN'; end
if abs(cases.short_open.UB_mag - P.UN) > 1e-6, fail{end+1} = 'short UB'; end
if isempty(fail)
    fprintf('[checks] all passed\n');
else
    fprintf('[checks] FAIL\n');
    for k = 1:numel(fail), fprintf('  %s\n', fail{k}); end
end

plot_case(P, cases, waves, rn_sweep, unb);
if ~isempty(fail)
    error('checks failed');
end

function kv(key, val)
    fprintf('  %-44s = %.6f\n', key, val);
end

function print_case(tag, d)
    fprintf('[%s]\n', tag);
    keys = {'UNN','UA','UB','UC','IA','IB','IC','IN'};
    for i = 1:numel(keys)
        kv([keys{i} '_mag'], d.([keys{i} '_mag']));
        kv([keys{i} '_ang'], d.([keys{i} '_ang']));
    end
    kv('Vmax', d.Vmax);
    kv('kcl_ residual_A', abs(d.kcl));
end

function d = pack(unn, ua, ub, uc, ia, ib, ic, inn)
    d.UNN = unn; d.UA = ua; d.UB = ub; d.UC = uc;
    d.IA = ia; d.IB = ib; d.IC = ic; d.IN = inn;
    keys = {'UNN','UA','UB','UC','IA','IB','IC','IN'};
    vals = {unn, ua, ub, uc, ia, ib, ic, inn};
    for i = 1:numel(keys)
        z = vals{i};
        d.([keys{i} '_mag']) = abs(z);
        if abs(z) < 1e-14
            d.([keys{i} '_ang']) = 0;
        else
            d.([keys{i} '_ang']) = angle(z)*180/pi;
        end
    end
    d.Vmax = max([d.UA_mag, d.UB_mag, d.UC_mag]);
    d.kcl = ia + ib + ic - inn;
end

function d = solve_phasor(P, zn, n_open, a_open, a_short, za, zb, zc)
    ea = P.EA; eb = P.EB; ec = P.EC;
    if a_short
        unn = ea; ua = 0; ub = eb - unn; uc = ec - unn;
        ib = ub/zb; ic = uc/zc;
        if n_open
            inn = 0; ia = -(ib + ic);
        else
            inn = unn/zn; ia = inn - ib - ic;
        end
        d = pack(unn, ua, ub, uc, ia, ib, ic, inn);
        return
    end
    if a_open, ya = 0; else, ya = 1/za; end
    yb = 1/zb; yc = 1/zc;
    if n_open
        yn = 0;
    elseif zn == 0
        unn = 0; ua = ea; ub = eb; uc = ec;
        if a_open, ia = 0; else, ia = ua/za; end
        ib = ub/zb; ic = uc/zc; inn = ia + ib + ic;
        d = pack(unn, ua, ub, uc, ia, ib, ic, inn);
        return
    else
        yn = 1/zn;
    end
    unn = (ea*ya + eb*yb + ec*yc)/(ya + yb + yc + yn);
    ua = ea - unn; ub = eb - unn; uc = ec - unn;
    if a_open, ia = 0; else, ia = ua/za; end
    ib = ub/zb; ic = uc/zc;
    if n_open, inn = 0; else, inn = unn/zn; end
    d = pack(unn, ua, ub, uc, ia, ib, ic, inn);
end

function [ua, ub, uc] = source_abc(t, P)
    ua = sqrt(2)*P.E*cos(P.w*t);
    ub = sqrt(2)*P.E*cos(P.w*t - 2*pi/3);
    uc = sqrt(2)*P.E*cos(P.w*t + 2*pi/3);
end

function un = neutral_instant(ua, ub, ic, ra, rb, rn, n_open, a_open, a_short)
    if a_short
        un = ua; return
    end
    if a_open, ga = 0; else, ga = 1/ra; end
    gb = 1/rb;
    if n_open
        gn = 0;
    elseif rn == 0
        un = 0; return
    else
        gn = 1/rn;
    end
    un = (ua*ga + ub*gb + ic)/(ga + gb + gn);
end

function dic = deriv_ic(t, ic, P, rn, n_open, a_open, a_short, ra, rb)
    [ua, ub, uc] = source_abc(t, P);
    un = neutral_instant(ua, ub, ic, ra, rb, rn, n_open, a_open, a_short);
    dic = ((uc - un) - P.RC*ic)/P.LC;
end

function R = simulate_case(P, rn, n_open, a_open, a_short, ra, rb, resistive_c)
    n = round(P.Tend/P.dt); t = (0:n)*P.dt;
    ic = zeros(1, n+1); un = ic; ia = ic; ib = ic; inn = ic;
    ua_l = ic; ub_l = ic; uc_l = ic;
    for k = 1:n+1
        [ua, ub, uc] = source_abc(t(k), P);
        if resistive_c
            % 对称纯电阻：中性线断开时 u_N'N = 0
            un(k) = 0;
            ua_l(k) = ua; ub_l(k) = ub; uc_l(k) = uc;
            ia(k) = ua/ra; ib(k) = ub/rb; ic(k) = uc/rb;
            inn(k) = 0;
            continue
        end
        un(k) = neutral_instant(ua, ub, ic(k), ra, rb, rn, n_open, a_open, a_short);
        ua_l(k) = ua - un(k); ub_l(k) = ub - un(k); uc_l(k) = uc - un(k);
        ib(k) = ub_l(k)/rb;
        if a_open
            ia(k) = 0;
        elseif a_short
            if n_open
                ia(k) = -(ib(k) + ic(k));
            else
                ia(k) = un(k)/rn - ib(k) - ic(k);
            end
        else
            ia(k) = ua_l(k)/ra;
        end
        if n_open
            inn(k) = 0;
        elseif rn == 0
            inn(k) = ia(k) + ib(k) + ic(k);
        else
            inn(k) = un(k)/rn;
        end
        if k <= n
            h = P.dt; tk = t(k); x = ic(k);
            k1 = deriv_ic(tk, x, P, rn, n_open, a_open, a_short, ra, rb);
            k2 = deriv_ic(tk + h/2, x + h/2*k1, P, rn, n_open, a_open, a_short, ra, rb);
            k3 = deriv_ic(tk + h/2, x + h/2*k2, P, rn, n_open, a_open, a_short, ra, rb);
            k4 = deriv_ic(tk + h, x + h*k3, P, rn, n_open, a_open, a_short, ra, rb);
            ic(k+1) = x + h/6*(k1 + 2*k2 + 2*k3 + k4);
        end
    end
    R.t = t; R.ua = ua_l; R.ub = ub_l; R.uc = uc_l; R.unn = un;
    R.ia = ia; R.ib = ib; R.ic = ic; R.in = inn;
end

function z = phasor_wave(t, x, t0, t1)
    m = (t >= t0 - 1e-15) & (t < t1 - 1e-15);
    z = sqrt(2) * sum(x(m) .* exp(-1j*2*pi*50*t(m))) / sum(m);
end

function td = last_cycle_metrics(sim, P)
    t0 = P.Tend - 1/P.f; t1 = P.Tend;
    names = {'UA','UB','UC','UNN','IA','IB','IC','IN'};
    fields = {'ua','ub','uc','unn','ia','ib','ic','in'};
    for i = 1:numel(names)
        z = phasor_wave(sim.t, sim.(fields{i}), t0, t1);
        td.(names{i}) = z;
        td.([names{i} '_mag']) = abs(z);
        if abs(z) < 1e-10
            td.([names{i} '_ang']) = 0;
        else
            td.([names{i} '_ang']) = angle(z)*180/pi;
        end
    end
    td.Vmax = max([td.UA_mag, td.UB_mag, td.UC_mag]);
end

function [mag_err, ang_err] = compare_td(td, ph)
    keys = {'UA','UB','UC','UNN','IA','IB','IC','IN'};
    mag_err = 0; ang_err = 0;
    for i = 1:numel(keys)
        k = keys{i};
        if abs(ph.(k)) < 1e-9
            mag_err = max(mag_err, abs(td.(k)));
        else
            mag_err = max(mag_err, abs(td.(k) - ph.(k))/abs(ph.(k)));
            dang = abs(mod(td.([k '_ang']) - ph.([k '_ang']) + 180, 360) - 180);
            ang_err = max(ang_err, dang);
        end
    end
end

function plot_case(P, cases, waves, rn_sweep, unb)
    fig = figure('Position', [40 40 1400 780]);
    t_ms = waves.open.t*1e3;
    m = (t_ms >= 80) & (t_ms <= 120);

    subplot(2,3,1);
    plot(t_ms(m), waves.solid.ua(m), t_ms(m), waves.open.ua(m), ...
         t_ms(m), waves.open.ub(m), t_ms(m), waves.open.uc(m));
    grid on; xlabel('t (ms)'); ylabel('V');
    title('phase voltage, solid vs open neutral');
    legend('solid UA','open UA','open UB','open UC');

    subplot(2,3,2);
    plot(t_ms(m), waves.solid.ia(m), t_ms(m), waves.solid.ib(m), ...
         t_ms(m), waves.solid.ic(m), t_ms(m), waves.solid.in(m), 'k--');
    grid on; xlabel('t (ms)'); ylabel('A');
    title('currents with solid neutral');
    legend('IA','IB','IC','IN');

    subplot(2,3,3);
    plot(t_ms(m), waves.open.ia(m), t_ms(m), waves.open.ib(m), ...
         t_ms(m), waves.open.ic(m), t_ms(m), waves.open.unn(m), 'k--');
    grid on; xlabel('t (ms)'); ylabel('A or V');
    title('open neutral: IN = 0, neutral shift');
    legend('IA','IB','IC','u_{N''N}');

    subplot(2,3,4);
    hold on; axis equal; grid on;
    quiver(0,0, real(P.EA), imag(P.EA), 0, 'Color', [0.4 0.4 0.4]);
    quiver(0,0, real(P.EB), imag(P.EB), 0, 'Color', [0.4 0.4 0.4]);
    quiver(0,0, real(P.EC), imag(P.EC), 0, 'Color', [0.4 0.4 0.4]);
    quiver(0,0, real(cases.open.UNN), imag(cases.open.UNN), 0, 'r', 'LineWidth', 1.5);
    quiver(real(cases.open.UNN), imag(cases.open.UNN), real(P.EA-cases.open.UNN), imag(P.EA-cases.open.UNN), 0);
    quiver(real(cases.open.UNN), imag(cases.open.UNN), real(P.EB-cases.open.UNN), imag(P.EB-cases.open.UNN), 0);
    quiver(real(cases.open.UNN), imag(cases.open.UNN), real(P.EC-cases.open.UNN), imag(P.EC-cases.open.UNN), 0);
    xlim([-420 420]); ylim([-420 420]);
    xlabel('Re (V)'); ylabel('Im (V)'); title('phasor, open neutral');

    subplot(2,3,5);
    plot(rn_sweep(:,1), rn_sweep(:,2), 'o-', rn_sweep(:,1), rn_sweep(:,3), 's-');
    hold on;
    plot([0 100], [cases.open.UNN_mag cases.open.UNN_mag], ':');
    plot([0 100], [cases.open.Vmax cases.open.Vmax], ':');
    grid on; xlabel('R_N (ohm)'); ylabel('V');
    title('|U_{N''N}| and max phase voltage vs R_N');
    legend('|U|','Vmax','open |U|','open Vmax');

    subplot(2,3,6);
    plot(unb(:,1), unb(:,2), 'o-', unb(:,1), unb(:,3), 's-', unb(:,1), unb(:,4), '^-');
    grid on; xlabel('alpha'); ylabel('V');
    title('unbalance sweep');
    legend('open |U|','RN=5 |U|','open Vmax');

    here = fileparts(mfilename('fullpath'));
    out = fullfile(here, '..', 'img', 'three_phase_unbalanced_load_curves_matlab.png');
    saveas(fig, out);
    fprintf('saved %s\n', out);
end
