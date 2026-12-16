% 单调谐 LC 滤波器抑制 5 次谐波（lc-harmonic-filter）· MATLAB 脚本
% 三相 380 V / 50 Hz，按一相（星形等效）计算。负载 = 理想六脉波电流谱 I_h = I1/h 的谐波电流源，
% PCC 上并联单调谐 R-L-C 滤波器。相量法（逐次谐波叠加）+ 时域定步长 RK4 互相对照。
% 只用基础函数，不需要工具箱。文件末尾的局部函数从 R2016b 起属于基础语言。
% 打印内容与 python/lc_harmonic_filter.py 对应。
%
% 运行:
%   run('cases/lc-harmonic-filter/matlab/lc_harmonic_filter.m')
clear; clc;
if exist('OCTAVE_VERSION', 'builtin')
    set(0, 'DefaultFigureVisible', 'off');
end

P.UN = 380; P.f = 50; P.w = 2*pi*P.f; P.E = P.UN/sqrt(3);
P.Rs = 0.01; P.Xs = 0.10; P.Ls = P.Xs/P.w;
P.I1 = 100; P.phi1 = 30*pi/180;
P.H = [1 5 7 11 13]; P.S = [1 -1 1 -1 1];
P.C = 400e-6; HN = 4.8; QF = 30;
P.Tsw = 0.2; P.Tend = 0.8; P.N = 1000; P.dt = 1/(P.f*P.N);

[lf, rf] = filtlr(HN, QF, P.C, P);
xl1 = P.w*lf; xc1 = 1/(P.w*P.C); hp = 1/(P.w*sqrt((P.Ls+lf)*P.C));
fprintf('Single-tuned LC harmonic filter (MATLAB)\n[parameters]\n');
kv('E_phase_V', P.E); kv('Ls_mH', P.Ls*1e3);
kv('Ssc_MVA', P.UN^2/hypot(P.Rs, P.Xs)/1e6); kv('Isc_over_IL', P.E/hypot(P.Rs, P.Xs)/P.I1);
kv('Lf_mH', lf*1e3); kv('Rf_ohm', rf); kv('XL1_ohm', xl1); kv('XC1_ohm', xc1);
kv('Xn_sqrt_L_over_C_ohm', sqrt(lf/P.C)); kv('f_tuned_Hz', HN*P.f);
kv('h_parallel_res', hp); kv('f_parallel_res_Hz', hp*P.f);
kv('Qf1_at_380V_var', 3*P.E^2/(xc1-xl1)); kv('cap_fund_voltage_gain_h2_over_h2m1', HN^2/(HN^2-1));

d0 = phasorcalc([], [], P.C, 0, P);
d1 = phasorcalc(lf, rf, P.C, 0, P);
fprintf('[phasor, per harmonic: rms A / V]\n');
fprintf('   h     IL      Is_nofilt  Is_filt    If_filt    V_nofilt   V_filt   Is_filt/IL\n');
for k = 1:numel(P.H)
    fprintf('  %2d  %8.3f  %9.3f  %9.3f  %9.3f  %9.3f  %8.3f  %8.4f\n', P.H(k), abs(d0.IL(k)), ...
        abs(d0.Is(k)), abs(d1.Is(k)), abs(d1.If(k)), abs(d0.V(k)), abs(d1.V(k)), abs(d1.Is(k))/abs(d1.IL(k)));
end
fprintf('[phasor summary]\n');
kv('THDi_source_nofilt_pct', thdv(d0.Is)); kv('THDi_source_filt_pct', thdv(d1.Is));
kv('THDv_pcc_nofilt_pct', thdv(d0.V)); kv('THDv_pcc_filt_pct', thdv(d1.V));
kv('Is1_nofilt_A', abs(d0.Is(1))); kv('Is1_filt_A', abs(d1.Is(1)));
kv('Is_rms_nofilt_A', norm(d0.Is)); kv('Is_rms_filt_A', norm(d1.Is));
kv('V1_pcc_LL_nofilt_V', abs(d0.V(1))*sqrt(3)); kv('V1_pcc_LL_filt_V', abs(d1.V(1))*sqrt(3));
kv('disp_pf_at_pcc_nofilt', cos(angle(d0.V(1)) - angle(d0.Is(1))));
kv('disp_pf_at_pcc_filt', cos(angle(d1.V(1)) - angle(d1.Is(1))));
kv('filter_Q1_var', 3*imag(d1.V(1)*conj(d1.If(1))));
kv('If_rms_A', norm(d1.If)); kv('If1_A', abs(d1.If(1))); kv('If5_A', abs(d1.If(2)));
vch = d1.If ./ (1i*P.H*P.w*P.C);
kv('Vc_rms_V', norm(vch)); kv('Vc1_V', abs(vch(1)));
kv('filter_loss_W', 3*rf*norm(d1.If)^2);

hh = linspace(1, 15, 14001); zsh = P.Rs + 1i*hh*P.Xs;
fprintf('[impedance seen from PCC, |Zs || Zf| peak between h = 2 and 6 (parallel resonance)]\n');
Qs = [10 30 100]; ZF = zeros(3, numel(hh)); ZP = ZF;
for q = 1:3
    [l_, r_] = filtlr(HN, Qs(q), P.C, P);
    zfh = r_ + 1i*(hh*P.w*l_ - 1./(hh*P.w*P.C));
    zp = zsh.*zfh./(zsh + zfh); ZF(q,:) = abs(zfh); ZP(q,:) = abs(zp);
    idx = find(hh >= 2 & hh <= 6); [~, j] = max(abs(zp(idx))); k = idx(j);
    tag = sprintf('Q%d_', Qs(q));
    kv([tag 'h_peak'], hh(k)); kv([tag 'Zpcc_peak_ohm'], abs(zp(k)));
    kv([tag 'peak_over_Zs'], abs(zp(k))/abs(zsh(k)));
    kv([tag 'Zf_at_h5_ohm'], abs(r_ + 1i*(5*P.w*l_ - 1/(5*P.w*P.C))));
end

fprintf('[tuning sweep, C = 400 uF fixed, L changed; Is5 = 5th source current]\n');
fprintf('   hn     h_par   Is5(Q10)  Is5(Q30)  Is5(Q100)  THDi(Q30)%%\n');
for hn = [4.5 4.7 4.8 4.9 5.0 5.1 5.2 5.5]
    [l_, ~] = filtlr(hn, 30, P.C, P); row = [hn, 1/(P.w*sqrt((P.Ls+l_)*P.C))];
    for q = [10 30 100]
        [l_, r_] = filtlr(hn, q, P.C, P); d = phasorcalc(l_, r_, P.C, 0, P); row(end+1) = abs(d.Is(2));
    end
    [l_, r_] = filtlr(hn, 30, P.C, P); d = phasorcalc(l_, r_, P.C, 0, P); row(end+1) = thdv(d.Is);
    fprintf('  %4.2f  %7.4f  %8.3f  %8.3f  %8.3f  %9.3f\n', row);
end
hns = linspace(4.3, 5.7, 1401); TC = zeros(3, numel(hns));
for q = 1:3
    for k = 1:numel(hns)
        [l_, r_] = filtlr(hns(k), Qs(q), P.C, P); d = phasorcalc(l_, r_, P.C, 0, P); TC(q,k) = abs(d.Is(2));
    end
    [m, k] = min(TC(q,:));
    kv(sprintf('Q%d_best_hn', Qs(q)), hns(k)); kv(sprintf('Q%d_best_Is5_A', Qs(q)), m);
end

fprintf('[Q sweep at hn = 4.8 and 5.0]\n');
fprintf('   Q    Is5@4.8   THDi@4.8%%  loss@4.8W   Is5@5.0   THDi@5.0%%  loss@5.0W\n');
for q = [10 20 30 50 100]
    row = q;
    for hn = [4.8 5.0]
        [l_, r_] = filtlr(hn, q, P.C, P); d = phasorcalc(l_, r_, P.C, 0, P);
        row = [row, abs(d.Is(2)), thdv(d.Is), 3*r_*norm(d.If)^2];
    end
    fprintf('  %3d  %8.3f  %9.3f  %9.2f  %8.3f  %9.3f  %9.2f\n', row);
end

fprintf('[capacitance drift, L and R fixed at design value (Q = 30): design hn = 4.8 | design hn = 5.0]\n');
fprintf('   dC%%    hn_actual  Is5      THDi%%   |  hn_actual  Is5      THDi%%\n');
[l50, r50] = filtlr(5.0, QF, P.C, P);
for dc = [-10 -5 0 5 10]
    c = P.C*(1 + dc/100); d = phasorcalc(lf, rf, c, 0, P); d50 = phasorcalc(l50, r50, c, 0, P);
    fprintf('  %+4d  %9.4f  %7.3f  %7.3f   |  %9.4f  %7.3f  %7.3f\n', dc, 1/(P.w*sqrt(lf*c)), abs(d.Is(2)), thdv(d.Is), ...
        1/(P.w*sqrt(l50*c)), abs(d50.Is(2)), thdv(d50.Is));
end

fprintf('[background 5th harmonic in source voltage (in phase with E), filter hn = 4.8, Q = 30]\n');
fprintf('   E5%%    If5      If_rms   Vc_rms   Is5\n');
for e5 = [0 0.01 0.02 0.03]
    d = phasorcalc(lf, rf, P.C, e5, P);
    fprintf('  %4.1f  %7.3f  %8.3f  %7.3f  %7.3f\n', e5*100, abs(d.If(2)), norm(d.If), ...
        norm(d.If ./ (1i*P.H*P.w*P.C)), abs(d.Is(2)));
end

% ---------- 时域 RK4 ----------
R = simlc(lf, rf, P);
s0 = cycspec(R.is, P.Tsw - 1/P.f, P); s1 = cycspec(R.is, P.Tend - 1/P.f, P);
v0 = cycspec(R.v, P.Tsw - 1/P.f, P);  v1 = cycspec(R.v, P.Tend - 1/P.f, P);
hi = P.H + 1;
err = [abs(s0(hi) - abs(d0.Is))./abs(d0.Is), abs(s1(hi) - abs(d1.Is))./abs(d1.Is), ...
       abs(v0(hi) - abs(d0.V))./abs(d0.V), abs(v1(hi) - abs(d1.V))./abs(d1.V)];
thds = @(sp) sqrt(sum(sp(3:40).^2))/sp(2)*100;
ma = R.t >= P.Tsw; ml = R.t >= P.Tend - 1/P.f - 1e-12; mb = R.t < P.Tsw;
fprintf('[time domain RK4, dt = 20 us, filter switched in at 0.2 s with zero initial state]\n');
kv('td_THDi_nofilt_pct', thds(s0)); kv('td_THDi_filt_pct', thds(s1));
kv('td_THDv_nofilt_pct', thds(v0)); kv('td_THDv_filt_pct', thds(v1));
kv('td_Is5_filt_A', s1(6)); kv('td_vs_phasor_max_rel_err', max(err));
kv('td_peak_is_nofilt_A', max(abs(R.is(mb)))); kv('td_peak_is_filt_steady_A', max(abs(R.is(ml))));
kv('td_switch_peak_if_A', max(abs(R.if_(ma)))); kv('td_switch_peak_vc_V', max(abs(R.vc(ma))));
kv('td_steady_peak_vc_V', max(abs(R.vc(ml)))); kv('td_switch_peak_is_A', max(abs(R.is(ma))));
kv('td_peak_v_nofilt_V', max(abs(R.v(mb))));

% ---------- 绘图 ----------
figure('Position', [50 50 1300 700]);
k0 = round((P.Tsw - 1/P.f)/P.dt) + 1; k1 = round((P.Tend - 1/P.f)/P.dt) + 1;
tc = (0:P.N-1)*P.dt*1e3; i0 = k0:k0+P.N-1; i1 = k1:k1+P.N-1;
subplot(2,3,1); plot(tc, R.is(i0), 'r', tc, R.is(i1), 'b', tc, R.if_(i1), 'g--');
legend('i_s no filter','i_s with filter','i_f'); title('source current, one cycle'); xlabel('ms'); ylabel('A'); grid on;
subplot(2,3,2); plot(tc, R.v(i0), 'r', tc, R.v(i1), 'b'); legend('no filter','with filter');
title('PCC phase voltage'); xlabel('ms'); ylabel('V'); grid on;
subplot(2,3,3); bar(P.H(2:end), [s0(hi(2:end)); s1(hi(2:end))]'); legend('no filter','hn 4.8, Q 30');
title('source current harmonics'); xlabel('h'); ylabel('A rms'); grid on;
subplot(2,3,4); semilogy(hh, ZF, hh, ZP, '--', hh, abs(zsh), 'k:'); title('|Z_f|, |Z_s||Z_f|');
xlabel('h'); ylabel('\Omega'); grid on;
subplot(2,3,5); plot(hns, TC); ylim([0 30]); legend('Q 10','Q 30','Q 100');
title('I_{s5} vs tuning order'); xlabel('h_n'); ylabel('A rms'); grid on;
subplot(2,3,6); m = R.t >= 0.15 & R.t <= 0.40; plot(R.t(m), R.is(m), R.t(m), R.if_(m));
legend('i_s','i_f'); title('switch-in at 0.2 s'); xlabel('t / s'); ylabel('A'); grid on;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
try
    saveas(gcf, fullfile(here, '..', 'img', 'lc_harmonic_filter_curves_matlab.png'));
catch e
    fprintf('figure not saved: %s\n', e.message);
end

% ================= 局部函数 =================
function kv(k, v)
    fprintf('  %-44s = %.6f\n', k, v);
end

function [lf, rf] = filtlr(hn, q, c, P)
    lf = 1/((hn*P.w)^2*c);
    rf = hn*P.w*lf/q;
end

function d = phasorcalc(lf, rf, c, e5, P)
    % 各次谐波相量（相值有效值）。lf 为空表示不接滤波器；e5 为电源背景 5 次谐波（占 E 的比例）
    H = P.H;
    d.IL = P.S.*P.I1./H.*exp(-1i*H*P.phi1);
    eh = zeros(size(H)); eh(1) = P.E; eh(H == 5) = e5*P.E;
    zs = P.Rs + 1i*H*P.Xs;
    if isempty(lf)
        d.V = eh - zs.*d.IL; d.If = zeros(size(H)); d.Is = d.IL;
    else
        zf = rf + 1i*(H*P.w*lf - 1./(H*P.w*c));
        d.V = (eh - zs.*d.IL).*zf./(zf + zs); d.If = d.V./zf; d.Is = d.IL + d.If;
    end
end

function v = thdv(x)
    v = sqrt(sum(abs(x(2:end)).^2))/abs(x(1))*100;
end

function [il, dil] = iload(t, P)
    a = sqrt(2)*P.S.*P.I1./P.H; ph = P.H*(P.w*t - P.phi1);
    il = sum(a.*cos(ph)); dil = -sum(a.*P.H*P.w.*sin(ph));
end

function dx = flc(t, x, lf, rf, P)
    [il, dil] = iload(t, P);
    e = sqrt(2)*P.E*cos(P.w*t);
    dx = [(e - P.Rs*(il + x(1)) - P.Ls*dil - rf*x(1) - x(2))/(P.Ls + lf); x(1)/P.C];
end

function R = simlc(lf, rf, P)
    n = round(P.Tend/P.dt); t = (0:n)*P.dt; nsw = round(P.Tsw/P.dt);
    i_f = zeros(1, n+1); vc = zeros(1, n+1); x = [0; 0]; h = P.dt;
    for k = nsw+1:n
        tk = t(k);
        k1 = flc(tk, x, lf, rf, P); k2 = flc(tk + h/2, x + h/2*k1, lf, rf, P);
        k3 = flc(tk + h/2, x + h/2*k2, lf, rf, P); k4 = flc(tk + h, x + h*k3, lf, rf, P);
        x = x + h/6*(k1 + 2*k2 + 2*k3 + k4);
        i_f(k+1) = x(1); vc(k+1) = x(2);
    end
    il = zeros(1, n+1); dil = il; dif = il;
    for k = 1:n+1
        [il(k), dil(k)] = iload(t(k), P);
        if k > nsw
            dx = flc(t(k), [i_f(k); vc(k)], lf, rf, P); dif(k) = dx(1);
        end
    end
    R.t = t; R.if_ = i_f; R.vc = vc; R.is = il + i_f;
    R.v = sqrt(2)*P.E*cos(P.w*t) - P.Rs*R.is - P.Ls*(dil + dif);
end

function a = cycspec(sig, t0, P)
    k0 = round(t0/P.dt) + 1; seg = sig(k0:k0+P.N-1);
    X = fft(seg)/P.N*2/sqrt(2); a = abs(X(1:P.N/2+1));
end
