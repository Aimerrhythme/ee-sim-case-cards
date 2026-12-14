% 异步电机直接启动（induction-motor-dol-start）· MATLAB 脚本
% 参数与 motor-vf 相同：4 极 Y 接 380 V / 50 Hz 笼型示例电机（课堂圆整参数）。
% 静止 αβ 五阶模型 + 定步长 RK4，只用基础函数，不需要工具箱。
% 打印内容与 python/induction_motor_dol_start.py 对应。
clear; clc;

P.np = 2; P.f = 50; P.w = 2*pi*P.f; P.Vph = 380/sqrt(3);
P.Rs = 2.2; P.Rr = 1.8; P.Lls = 0.012; P.Llr = 0.012; P.Lm = 0.24;
P.Ls = P.Lls + P.Lm; P.Lr = P.Llr + P.Lm;
P.sigma = 1 - P.Lm^2/(P.Ls*P.Lr); P.taur = P.Lr/P.Rr;
P.J = 0.04; P.h = 5e-5;
TLN = 15; kred = 1/sqrt(3);
nsync = 60*P.f/P.np; wsm = P.w/P.np;

fprintf('Induction motor direct-on-line start (MATLAB)\n[parameters]\n');
kv('V_phase_rms', P.Vph); kv('sigma', P.sigma); kv('tau_r_s', P.taur); kv('n_sync_rpm', nsync);

% ---------- 稳态 T 型等效电路 ----------
a = 1e-5; b = 0.2;
for it = 1:200
    mid = (a+b)/2;
    if (tcirc(a,1,P) - TLN > 0) == (tcirc(mid,1,P) - TLN > 0), a = mid; else, b = mid; end
end
sN = (a+b)/2; [TeN, IsN] = tcirc(sN,1,P); IN = abs(IsN);
nN = nsync*(1-sN); wN = wsm*(1-sN);
[Tst, Ist] = tcirc(1,1,P); [~, I0] = tcirc(1e-9,1,P);
sg = linspace(1e-4,1,20000); Tg = zeros(size(sg));
for k = 1:numel(sg), Tg(k) = tcirc(sg(k),1,P); end
[Tmax, im] = max(Tg); sm = sg(im);
[TstR, IstR] = tcirc(1,kred,P);
fprintf('[steady state, T-equivalent circuit]\n');
kv('rated_slip_at_15Nm', sN); kv('rated_speed_rpm', nN); kv('rated_current_A', IN);
kv('rated_pf', cos(angle(IsN))); kv('rated_shaft_power_W', TLN*wN);
kv('no_load_current_A', abs(I0)); kv('locked_rotor_current_A', abs(Ist));
kv('locked_rotor_pf', cos(angle(Ist))); kv('Ist_over_IN', abs(Ist)/IN);
kv('locked_rotor_torque_Nm', Tst); kv('Tst_over_TN', Tst/TLN);
kv('breakdown_torque_Nm', Tmax); kv('breakdown_slip', sm);
kv('breakdown_speed_rpm', nsync*(1-sm)); kv('Tmax_over_TN', Tmax/TLN);
kv('reduced_V_locked_current_A', abs(IstR)); kv('reduced_V_locked_torque_Nm', TstR);
kv('reduced_V_breakdown_torque_Nm', Tmax*kred^2);

% ---------- 时域 ----------
fprintf('[time domain RK4, h = 50 us, closing angle theta0 = 0 (a-phase voltage at positive peak)]\n');
constL = @(tl0) @(wm) tl0 + 0*wm;
fanL = @(wm) TLN*(wm/wN).^2;
one = @(t) 1;
Tsw = 1.2;
R1 = simdol(0.8, constL(0), one, 0, P);
R2 = simdol(1.0, constL(TLN), one, 0, P);
R3 = simdol(1.0, fanL, one, 0, P);
R4 = simdol(1.0, constL(TLN), @(t) kred, 0, P);
R5 = simdol(1.6, fanL, @(t) kred*(t < Tsw) + (t >= Tsw), 0, P);
RR = {R1, R2, R3}; fin = [nsync, nN, nN]; ifin = [abs(I0), IN, IN];
for q = 1:3
    r = RR{q}; key = sprintf('S%d', q);
    pk = max(max(abs([r.ia; r.ib; r.ic])));
    kv([key '_peak_phase_current_A'], pk);
    kv([key '_peak_over_sqrt2_Ist'], pk/(sqrt(2)*abs(Ist)));
    kv([key '_peak_over_sqrt2_IN'], pk/(sqrt(2)*IN));
    kv([key '_ia_rms_cycle_60_80ms'], cycrms(r.ia, r.t, 0.06, P.f));
    kv([key '_Te_max_Nm'], max(r.te)); kv([key '_Te_min_Nm'], min(r.te));
    kv([key '_t_to_95pct_final_speed_ms'], treach(r, 0.95, fin(q)));
    kv([key '_t_current_within_5pct_ms'], tsettle(r, ifin(q)));
    kv([key '_final_speed_rpm'], r.n(end));
    kv([key '_final_ia_rms_A'], cycrms(r.ia, r.t, r.t(end) - 1/P.f, P.f));
end
kv('S4_peak_phase_current_A', max(max(abs([R4.ia; R4.ib; R4.ic]))));
kv('S4_max_speed_rpm', max(R4.n));
i4 = cycrms(R4.ia, R4.t, R4.t(end) - 1/P.f, P.f);
kv('S4_final_ia_rms_A', i4); kv('S4_ia_rms_over_IN', i4/IN);
pre = R5.t < Tsw - P.h/2; post = R5.t >= Tsw;
kv('S5_peak_phase_current_before_switch_A', max(max(abs([R5.ia(pre); R5.ib(pre); R5.ic(pre)]))));
kv('S5_ia_rms_cycle_60_80ms', cycrms(R5.ia, R5.t, 0.06, P.f));
npre = R5.n(R5.t < Tsw); kv('S5_speed_at_switch_rpm', npre(end));
kv('S5_ia_rms_before_switch_A', cycrms(R5.ia, R5.t, Tsw - 1/P.f, P.f));
pkpost = max(max(abs([R5.ia(post); R5.ib(post); R5.ic(post)])));
kv('S5_peak_phase_current_after_switch_A', pkpost);
kv('S5_peak_after_over_S3_peak', pkpost/max(max(abs([R3.ia; R3.ib; R3.ic]))));
kv('S5_Te_max_after_switch_Nm', max(R5.te(post)));
kv('S5_final_speed_rpm', R5.n(end));
kv('S5_final_ia_rms_A', cycrms(R5.ia, R5.t, R5.t(end) - 1/P.f, P.f));

fprintf('[closing-angle sweep, S1 no load, first 60 ms]\n');
for deg = 0:10:60
    r = simdol(0.06, constL(0), one, deg*pi/180, P);
    fprintf('  theta0 = %3d deg   max |i| any phase = %.3f A   max |ia| = %.3f A\n', deg, ...
        max(max(abs([r.ia; r.ib; r.ic]))), max(abs(r.ia)));
end
fprintf('[inertia sweep, S2 constant 15 Nm, full voltage]\n');
for J = [0.02 0.04 0.08 0.16]
    PJ = P; PJ.J = J;
    r = simdol(2.5, constL(TLN), one, 0, PJ);
    fprintf('  J = %.2f kg m2   t(95%% n_N) = %8.2f ms   t(|is| within 5%%) = %8.2f ms\n', J, treach(r, 0.95, nN), tsettle(r, IN));
end
ws = linspace(0, 0.95*wN, 4000); acc = zeros(size(ws));
for k = 1:numel(ws), acc(k) = tcirc(max(1 - ws(k)/wsm, 1e-6), 1, P) - TLN; end
fprintf('[quasi-static estimate t = J * integral dw / (Te_static - TL), J = 0.04]\n');
kv('quasi_static_t95_ms', P.J*trapz(ws, 1./acc)*1000);

% ---------- 绘图 ----------
figure('Position', [50 50 1300 700]);
subplot(2,3,1); m = R2.t <= 0.3;
plot(R2.t(m)*1e3, [R2.ia(m); R2.ib(m); R2.ic(m)]); hold on;
yline(sqrt(2)*abs(Ist), 'k--'); yline(-sqrt(2)*abs(Ist), 'k--');
title('S2 phase currents'); xlabel('t / ms'); ylabel('A'); grid on;
subplot(2,3,2);
plot(R1.t, R1.n, R2.t, R2.n, R3.t, R3.n, R4.t, R4.n, R5.t, R5.n);
legend('S1','S2','S3','S4','S5','Location','southeast'); title('speed'); xlabel('t / s'); ylabel('r/min'); grid on;
subplot(2,3,3); plot(R2.t, R2.te); yline(TLN, 'r--'); title('S2 T_e'); xlabel('t / s'); ylabel('N·m'); grid on;
subplot(2,3,4); plot(R2.n, R2.te, nsync*(1-sg), Tg, 'k', 'LineWidth', 1.5); yline(TLN, 'r--');
title('dynamic vs static'); xlabel('r/min'); ylabel('N·m'); grid on;
subplot(2,3,5); nn = nsync*(1-sg);
plot(nn, Tg, 'k', nn, Tg*kred^2, nn, TLN*ones(size(nn)), 'r--', nn, TLN*(nn/nN).^2, 'g--');
ylim([0 50]); legend('1.0 pu','1/\surd3 pu','const 15','fan'); xlabel('r/min'); ylabel('N·m'); grid on;
subplot(2,3,6);
plot(R3.t, hypot(R3.ialpha, R3.ibeta)/sqrt(2), R5.t, hypot(R5.ialpha, R5.ibeta)/sqrt(2));
xline(Tsw, 'k:'); legend('S3 DOL','S5 reduced→full'); title('|i_s|/\surd2'); xlabel('t / s'); ylabel('A'); grid on;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
saveas(gcf, fullfile(here, '..', 'img', 'induction_motor_dol_start_curves_matlab.png'));

% ================= 局部函数 =================
function kv(k, v)
    fprintf('  %-44s = %.6f\n', k, v);
end

function [Te, Is] = tcirc(s, k, P)
    zs = P.Rs + 1j*P.w*P.Lls; zm = 1j*P.w*P.Lm; zr = P.Rr/s + 1j*P.w*P.Llr;
    Is = k*P.Vph/(zs + zm*zr/(zm + zr));
    Ir = Is*zm/(zm + zr);
    Te = 3*abs(Ir)^2*P.Rr/s/(P.w/P.np);
end

function [dx, te] = fdol(t, x, load, kfun, th0, P)
    k = kfun(t);
    va = k*sqrt(2)*P.Vph*cos(P.w*t + th0); vb = k*sqrt(2)*P.Vph*sin(P.w*t + th0);
    wr = P.np*x(5);
    dpa = -x(3)/P.taur - wr*x(4) + P.Lm/P.taur*x(1);
    dpb = -x(4)/P.taur + wr*x(3) + P.Lm/P.taur*x(2);
    dia = (va - P.Rs*x(1) - P.Lm/P.Lr*dpa)/(P.sigma*P.Ls);
    dib = (vb - P.Rs*x(2) - P.Lm/P.Lr*dpb)/(P.sigma*P.Ls);
    te = 1.5*P.np*P.Lm/P.Lr*(x(3)*x(2) - x(4)*x(1));
    tl = load(x(5));
    if x(5) <= 0 && te <= tl, dw = 0; else, dw = (te - tl)/P.J; end
    dx = [dia; dib; dpa; dpb; dw];
end

function R = simdol(tend, load, kfun, th0, P)
    n = round(tend/P.h); h = P.h;
    x = zeros(5,1); T = zeros(1,n+1); X = zeros(5,n+1); TE = zeros(1,n+1); t = 0;
    for i = 1:n+1
        [d1, te] = fdol(t, x, load, kfun, th0, P);
        T(i) = t; X(:,i) = x; TE(i) = te;
        if i == n+1, break; end
        d2 = fdol(t + h/2, x + h/2*d1, load, kfun, th0, P);
        d3 = fdol(t + h/2, x + h/2*d2, load, kfun, th0, P);
        d4 = fdol(t + h, x + h*d3, load, kfun, th0, P);
        x = x + h/6*(d1 + 2*d2 + 2*d3 + d4);
        if x(5) < 0, x(5) = 0; end
        t = t + h;
    end
    R.t = T; R.ialpha = X(1,:); R.ibeta = X(2,:);
    R.ia = X(1,:); R.ib = -0.5*X(1,:) + sqrt(3)/2*X(2,:); R.ic = -0.5*X(1,:) - sqrt(3)/2*X(2,:);
    R.te = TE; R.n = X(5,:)*60/(2*pi);
end

function v = cycrms(sig, t, t0, f)
    m = (t >= t0) & (t < t0 + 1/f - 1e-12);
    v = sqrt(mean(sig(m).^2));
end

function v = treach(R, frac, nfin)
    idx = find(R.n >= frac*nfin, 1);
    if isempty(idx), v = NaN; else, v = R.t(idx)*1000; end
end

function v = tsettle(R, ifin)
    mag = hypot(R.ialpha, R.ibeta); ref = sqrt(2)*ifin;
    idx = find(abs(mag - ref) > 0.05*ref, 1, 'last');
    if isempty(idx), v = 0; else, v = R.t(idx)*1000; end
end
