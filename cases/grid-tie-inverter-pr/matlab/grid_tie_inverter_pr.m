% 单相并网逆变器准 PR 电流环（grid-tie-inverter-pr）· MATLAB 脚本
% 与 python/grid_tie_inverter_pr.py 同一组方程、同一套 RK4 / 载波边沿分段。
% 只用基础函数，不需要工具箱。文件末尾的局部函数从 R2016b 起属于基础语言。
%
% 运行:
%   run('cases/grid-tie-inverter-pr/matlab/grid_tie_inverter_pr.m')
clear; clc;
if exist('OCTAVE_VERSION', 'builtin')
    set(0, 'DefaultFigureVisible', 'off');
end

P.VRMS = 220; P.F0 = 50; P.W0 = 2*pi*P.F0; P.VM = P.VRMS*sqrt(2);
P.VDC = 400; P.L = 4e-3; P.RL = 0.2;
P.IREF = 10; P.IM = P.IREF*sqrt(2); P.FSW = 10e3;
P.KP = 4; P.KR = 200; P.WC = 10; P.KI = P.KP*P.RL/P.L; P.KRH = 200;
P.HS = [3 5 7]; P.FRAC = [0.03 0.02 0.015];
P.TSTEP = 0.6; P.TEND = 1.2; P.NPER = 1000; P.DT = 1/(P.F0*P.NPER); P.TD = 1/P.FSW;
P.WCLIST = [0 1 2 5 10 30 100];

global fails
fails = {};
z50 = P.RL + 1i*P.W0*P.L;
vinv_pf = abs((P.VM + P.RL*P.IM) + 1i*(P.W0*P.L*P.IM));
fprintf('Single-phase grid-tie inverter QPR current loop (MATLAB)\n[parameters]\n');
kv('Vm_V', P.VM); kv('Im_A', P.IM); kv('Z50_mag_ohm', abs(z50));
kv('Z50_angle_deg', atan2(imag(z50), real(z50))*180/pi);
kv('Vinv_peak_perfect_V', vinv_pf); kv('m_peak_perfect', vinv_pf/P.VDC);
kv('Ki_V_per_As', P.KI); kv('fc_Kp_only_Hz', (P.KP/P.L)/(2*pi));
kv('P_ref_W', P.VRMS*P.IREF); kv('P_cu_rated_W', P.IREF^2*P.RL);
kv('Pdc_rated_W', P.VRMS*P.IREF + P.IREF^2*P.RL);
kv('Idc_avg_rated_A', (P.VRMS*P.IREF + P.IREF^2*P.RL)/P.VDC);
kv('ripple_pp_max_formula_A', P.VDC/(8*P.FSW*P.L)); kv('Td_us', P.TD*1e6);

[ipi, ~, ~] = piset(P.F0, P.IREF, 'full', P);
[iq, ~, ~] = qprset(P.F0, P.IREF, 'full', P.WC, P.KR, [], 0, false, false, P);
[pi_ratio, pi_phase] = ampphase(ipi(1), P.IM);
[qpr_ratio, qpr_phase] = ampphase(iq(1), P.IM);
gcl = 1/(1 + 1i*P.W0*P.L/P.KP);
gr50 = resgain(P.W0, P.KR, P.WC, P.W0, false);
fprintf('[PI vs QPR, full feedforward, phasor, Iref = 10 A]\n');
kv('PI_ratio', pi_ratio); kv('PI_phase_deg', pi_phase);
kv('PI_Ipeak_A', abs(ipi(1))); kv('PI_err_peak_A', abs(P.IM - ipi(1)));
kv('PI_closed_form_ratio', abs(gcl));
kv('PI_closed_form_phase_deg', atan2(imag(gcl), real(gcl))*180/pi);
kv('QPR_Gr_at_w0', real(gr50)); kv('QPR_ratio', qpr_ratio); kv('QPR_phase_deg', qpr_phase);
kv('QPR_Ipeak_A', abs(iq(1))); kv('QPR_Irms_A', abs(iq(1))/sqrt(2));
kv('QPR_err_peak_A', abs(P.IM - iq(1)));
p_grid = 0.5*P.VM*abs(iq(1))*cos(qpr_phase*pi/180);
p_cu = (abs(iq(1))/sqrt(2))^2*P.RL;
kv('QPR_Pgrid_W', p_grid); kv('QPR_Pcu_W', p_cu);
vinv = iq(1)*z50 + P.VM;
kv('QPR_Vinv_peak_V', abs(vinv)); kv('QPR_m_peak', abs(vinv)/P.VDC);
p_inv = 0.5*real(vinv*conj(iq(1)));
kv('QPR_Pinv_W', p_inv);
Ar = [0 1; -P.W0^2, -2*P.WC]; Br = [0; 1]; Cr = [0, 2*P.KR*P.WC];
Hr = Cr * ((1i*P.W0*eye(2) - Ar) \ Br);
kv('ss_Gr_at_w0', real(Hr));
expect(abs(pi_ratio - abs(gcl)) < 1e-12, 'PI ratio != pole-cancel closed form');
expect(abs(gr50 - P.KR) < 1e-9, 'quasi-PR gain at w0 is not Kr');
expect(pi_ratio < 0.97 && abs(pi_phase) > 15, 'PI tracking error is not obvious');
expect(abs(qpr_ratio - 1) < 0.002 && abs(qpr_phase) < 1, 'QPR is not near-perfect at 50 Hz');
expect(abs(p_inv - (p_grid + p_cu))/p_inv < 1e-9, 'power balance');
expect(abs(Hr - P.KR) < 1e-8, 'state-space gain at w0');

fprintf('[time domain, RK4 dt = 20 us, Iref 5 A then 10 A at 0.6 s]\n');
[t_pi, i_pi_t, ~, sat_pi] = rk4(P.F0, 'step', 'full', false, 'pi', P.WC, P.KR, [], P.KRH, false, P.TEND, P.DT, [], P);
[t_ff, i_ff, ~, sat_ff] = rk4(P.F0, 'step', 'full', false, 'qpr', P.WC, P.KR, [], P.KRH, false, P.TEND, P.DT, [], P);
[~, i_no, ~, sat_no] = rk4(P.F0, 'step', 'none', false, 'qpr', P.WC, P.KR, [], P.KRH, false, P.TEND, P.DT, [], P);
[pi_pk, pi_ph] = lastfit(t_pi, i_pi_t, P.F0, P.TEND - 1/P.F0);
[q_pk, q_ph] = lastfit(t_ff, i_ff, P.F0, P.TEND - 1/P.F0);
[n_pk, n_ph] = lastfit(t_ff, i_no, P.F0, P.TEND - 1/P.F0);
[q5_pk, ~] = lastfit(t_ff, i_ff, P.F0, P.TSTEP - 1/P.F0);
[n5_pk, ~] = lastfit(t_ff, i_no, P.F0, P.TSTEP - 1/P.F0);
[ipi5, ~, ~] = piset(P.F0, 5, 'full', P);
[iq5, ~, ~] = qprset(P.F0, 5, 'full', P.WC, P.KR, [], 0, false, false, P);
[in10, ~, ~] = qprset(P.F0, P.IREF, 'none', P.WC, P.KR, [], 0, false, false, P);
[in5, ~, ~] = qprset(P.F0, 5, 'none', P.WC, P.KR, [], 0, false, false, P);
kv('td_PI_Ipeak_A', pi_pk); kv('td_PI_phase_deg', pi_ph);
kv('td_PI_vs_phasor_rel', abs(pi_pk - abs(ipi(1)))/abs(ipi(1)), 'e');
kv('td_PI_phase_err_deg', pi_ph - pi_phase);
kv('td_QPR_FF_Ipeak_A', q_pk); kv('td_QPR_FF_phase_deg', q_ph);
kv('td_QPR_FF_vs_phasor_rel', abs(q_pk - abs(iq(1)))/abs(iq(1)), 'e');
kv('td_QPR_FF_phase_err_deg', q_ph - qpr_phase);
kv('td_QPR_noFF_Ipeak_A', n_pk); kv('td_QPR_noFF_phase_deg', n_ph);
kv('td_QPR_noFF_ratio', n_pk/P.IM);
kv('phasor_noFF_Ipeak_A', abs(in10(1))); kv('phasor_noFF_ratio', abs(in10(1))/P.IM);
[n_ratio, n_ph_ss] = ampphase(in10(1), P.IM);
kv('phasor_noFF_phase_deg', n_ph_ss);
kv('td_QPR_noFF_vs_phasor_rel', abs(n_pk - abs(in10(1)))/abs(in10(1)), 'e');
kv('td_QPR_FF_5A_Ipeak_A', q5_pk); kv('td_QPR_noFF_5A_Ipeak_A', n5_pk);
kv('phasor_FF_5A_Ipeak_A', abs(iq5(1))); kv('phasor_noFF_5A_Ipeak_A', abs(in5(1)));
[ff_min, ff_max0, ~] = wmm(t_ff, i_ff, 0, P.TSTEP);
[no_min, no_max0, t_nomin] = wmm(t_ff, i_no, 0, P.TSTEP);
[ff_min1, ff_max1, ~] = wmm(t_ff, i_ff, P.TSTEP, P.TSTEP + 0.04);
[no_min1, no_max1, ~] = wmm(t_ff, i_no, P.TSTEP, P.TSTEP + 0.04);
kv('FF_startup_imin_A', ff_min); kv('FF_startup_imax_A', ff_max0);
kv('noFF_startup_imin_A', no_min); kv('noFF_startup_imax_A', no_max0);
kv('noFF_startup_tmin_s', t_nomin);
kv('FF_step40ms_imin_A', ff_min1); kv('FF_step40ms_imax_A', ff_max1);
kv('noFF_step40ms_imin_A', no_min1); kv('noFF_step40ms_imax_A', no_max1);
kv('sat_steps_PI', sat_pi, 'd'); kv('sat_steps_FF', sat_ff, 'd'); kv('sat_steps_noFF', sat_no, 'd');
i_ponly = track(P.KP, P.W0, P.IM, P.VM, 0, P);
kv('Ponly_noFF_Ipeak_A', abs(i_ponly));
[~, ponly_ph] = ampphase(i_ponly, P.IM); kv('Ponly_noFF_phase_deg', ponly_ph);
expect(abs(pi_pk - abs(ipi(1)))/abs(ipi(1)) < 5e-4, 'PI RK4');
expect(abs(q_pk - abs(iq(1)))/abs(iq(1)) < 5e-4, 'QPR-FF RK4');
expect(abs(n_pk - abs(in10(1)))/abs(in10(1)) < 5e-4, 'QPR-noFF RK4');
expect(abs(pi_ph - pi_phase) < 0.05, 'PI phase RK4');
expect(abs(q_ph - qpr_phase) < 0.05, 'QPR phase RK4');
expect(no_min < -2.5*ff_max0, 'feedforward does not cut the startup peak');
expect(sat_ff == 0 && sat_pi == 0, 'unexpected saturation with feedforward');

fprintf('[distorted grid, fundamental-only feedforward, Iref = 10 A]\n');
[ih0, ~, ~] = qprset(P.F0, P.IREF, 'fund', P.WC, P.KR, [], 0, false, true, P);
[ihc, ~, ~] = qprset(P.F0, P.IREF, 'fund', P.WC, P.KR, P.HS, P.KRH, false, true, P);
thd0 = thdph(ih0, P.HS); thdc = thdph(ihc, P.HS);
kv('THD_QPR_pct', thd0); kv('THD_HC_pct', thdc);
kv('I1_QPR_rms_A', abs(ih0(1))/sqrt(2)); kv('I1_HC_rms_A', abs(ihc(1))/sqrt(2));
fprintf('   h    Vh_pct   I_QPR_Arms   I_QPR_pct   I_HC_Arms   I_HC_pct\n');
for n = 1:numel(P.HS)
    h = P.HS(n);
    a0 = abs(ih0(h))/sqrt(2); ac = abs(ihc(h))/sqrt(2);
    p0 = abs(ih0(h))/abs(ih0(1))*100; pc = abs(ihc(h))/abs(ihc(1))*100;
    fprintf('  %3d  %8.2f  %11.6f  %10.4f  %10.6f  %9.4f\n', h, P.FRAC(n)*100, a0, p0, ac, pc);
    kv(sprintf('I%d_QPR_Arms', h), a0); kv(sprintf('I%d_HC_Arms', h), ac);
    kv(sprintf('I%d_QPR_pct', h), p0); kv(sprintf('I%d_HC_pct', h), pc);
end
for n = 1:numel(P.HS)
    h = P.HS(n); w = h*P.W0;
    kv(sprintf('Gc_mag_h%d_QPR', h), abs(gcqpr(w, P.WC, P.KR, [], 0, false, P)));
    kv(sprintf('Gc_mag_h%d_HC', h), abs(gcqpr(w, P.WC, P.KR, P.HS, P.KRH, false, P)));
end
[t_h, i_h0_t, v_h0, sat_h0] = rk4(P.F0, P.IREF, 'fund', true, 'qpr', P.WC, P.KR, [], P.KRH, false, 1.0, P.DT, [], P);
[t_c, i_hc_t, v_hc, sat_hc] = rk4(P.F0, P.IREF, 'fund', true, 'qpr', P.WC, P.KR, P.HS, P.KRH, false, 1.0, P.DT, [], P);
rms0 = fftrms(i_h0_t(end-P.NPER+1:end));
rmsc = fftrms(i_hc_t(end-P.NPER+1:end));
kv('td_THD40_QPR_pct', thd_of(rms0, 40)); kv('td_THD40_HC_pct', thd_of(rmsc, 40));
for h = [1 P.HS]
    rel0 = abs(rms0(h+1) - abs(ih0(h))/sqrt(2)) / (abs(ih0(h))/sqrt(2));
    den = max(abs(ihc(h))/sqrt(2), 1e-6);
    relc = abs(rmsc(h+1) - abs(ihc(h))/sqrt(2)) / den;
    kv(sprintf('td_I%d_QPR_rel', h), rel0, 'e'); kv(sprintf('td_I%d_HC_rel', h), relc, 'e');
    expect(rel0 < 5e-4 || (h > 1 && abs(ih0(h)) <= 0.05*P.IM && rel0 < 2e-3), sprintf('harmonic QPR h=%d', h));
end
kv('sat_steps_QPR_harm', sat_h0, 'd'); kv('sat_steps_HC', sat_hc, 'd');
kv('HC_vcmd_peak_V', max(abs(v_hc))); kv('QPR_harm_vcmd_peak_V', max(abs(v_h0)));
kv('HC_vcmd_peak_after_0.2s_V', max(abs(v_hc(t_c >= 0.2))));
expect(thd0 > 5 && thdc < 5 && thdc < thd0/10, 'THD comparison');
expect(sat_h0 == 0, 'fundamental QPR saturated on the distorted grid');
expect(max(abs(v_hc(t_c >= 0.2))) < P.VDC - 1, 'HC still saturated after 0.2 s');

fprintf('[wc sweep, full feedforward, phasor; wc = 0 is ideal PR]\n');
fprintf('   wc    |Gc|50     e50%%      ph50    |Gc|49.5   e49.5%%    ph49.5   |Gc|50.5   e50.5%%    ph50.5    PM_deg\n');
rows = zeros(numel(P.WCLIST), 12);
for r = 1:numel(P.WCLIST)
    wc = P.WCLIST(r); ideal = wc == 0;
    cells = wc; freqs = [50 49.5 50.5];
    for m = 1:3
        f = freqs(m);
        gc = gcqpr(2*pi*f, wc, P.KR, [], 0, ideal, P);
        ih = qprset(f, P.IREF, 'full', wc, P.KR, [], 0, ideal, false, P);
        [ratio, phase] = ampphase(ih(1), P.IM);
        gmag = abs(gc); if ~isfinite(gc), gmag = Inf; end
        cells = [cells, gmag, (ratio - 1)*100, phase]; %#ok<AGROW>
    end
    [fc, pm] = margins(wc, [], 0, ideal, P);
    pm_min = min(pm); fc1 = fc(1);
    cells = [cells, fc1, pm_min]; %#ok<AGROW>
    rows(r, :) = cells;
    if isinf(cells(2))
        fprintf('  %5.1f        Inf  %+8.4f  %+8.4f  %9.3f  %+8.4f  %+8.4f  %9.3f  %+8.4f  %+8.4f  %7.3f\n', ...
            wc, cells(3), cells(4), cells(5), cells(6), cells(7), cells(8), cells(9), cells(10), pm_min);
    else
        fprintf('  %5.1f  %9.3f  %+8.4f  %+8.4f  %9.3f  %+8.4f  %+8.4f  %9.3f  %+8.4f  %+8.4f  %7.3f\n', ...
            wc, cells(2), cells(3), cells(4), cells(5), cells(6), cells(7), cells(8), cells(9), cells(10), pm_min);
    end
    kv(sprintf('wc%g_e50_pct', wc), cells(3));
    kv(sprintf('wc%g_e495_pct', wc), cells(6));
    kv(sprintf('wc%g_e505_pct', wc), cells(9));
    kv(sprintf('wc%g_PM_deg', wc), pm_min);
    kv(sprintf('wc%g_fc_Hz', wc), fc1);
end
e50s = rows(rows(:, 1) > 0, 3);
expect(max(e50s) - min(e50s) < 1e-9, '50 Hz error depends on wc');
e495 = @(wc) rows(rows(:, 1) == wc, 6);
expect(abs(e495(1)) > abs(e495(10)) > abs(e495(100)), 'wc tradeoff at 49.5 Hz');
expect(abs(e495(0)) > abs(e495(10)), 'ideal PR worse than wc=10 at 49.5 Hz');
expect(abs(rows(rows(:, 1) == 0, 3)) < 1e-9, 'ideal PR not perfect at 50 Hz');
pm_nom = rows(rows(:, 1) == P.WC, 12);
expect(pm_nom > 45 && pm_nom < 70, 'nominal PM');
expect(rows(rows(:, 1) == 100, 12) < 30, 'large wc should cost phase margin');

fprintf('[phase margin with HC 3/5/7, downward gain crossings]\n');
[fc_hc, pm_hc] = margins(P.WC, P.HS, P.KRH, false, P);
for n = 1:numel(fc_hc)
    fprintf('  fc_Hz = %9.3f    PM_deg = %8.3f\n', fc_hc(n), pm_hc(n));
end
kv('PM_HC_min_deg', min(pm_hc));
poles = clpoles(P.WC, [], 0, false, P);
poles_hc = clpoles(P.WC, P.HS, P.KRH, false, P);
poles_id = clpoles(0, [], 0, true, P);
kv('pole_QPR_slowest_real', max(real(poles)));
kv('pole_HC_slowest_real', max(real(poles_hc)));
kv('pole_ideal_slowest_real', max(real(poles_id)));
expect(max(real(poles)) < -1, 'QPR unstable');
expect(max(real(poles_hc)) < -1, 'QPR+HC unstable');
expect(min(pm_hc) > 15, 'HC phase margin too small');

fprintf('[frequency offset time domain]\n');
jobs = [10 0 1.2; 1 0 -1; 0 1 1.2];
for r = 1:size(jobs, 1)
    wc = jobs(r, 1); ideal = jobs(r, 2) == 1; dur = jobs(r, 3);
    f = 49.5;
    if dur < 0
        p = clpoles(wc, [], 0, false, P);
        sigma = max(1, -max(real(p)));
        dur = min(12, max(2, 8/sigma));
    end
    nper = 1000; dt = 1/(f*nper);
    [x0, iphref, ~] = steadyic(f, P.IREF, 'full', wc, P.KR, [], 0, ideal, false, P);
    [t_hold, i_hold] = rk4(f, P.IREF, 'full', false, 'qpr', wc, P.KR, [], 0, ideal, 2/f, dt, x0, P);
    hold_err = max(abs(i_hold - expwave(t_hold, iphref, f, 1)));
    [t_tr, i_tr] = rk4(f, P.IREF, 'full', false, 'qpr', wc, P.KR, [], 0, ideal, dur, dt, [], P);
    [pk, ph] = lastfit(t_tr, i_tr, f, dur - 1/f);
    ratio_ss = abs(iphref(1))/P.IM;
    [~, phase_ss] = ampphase(iphref(1), P.IM);
    t_set = settle(t_tr, i_tr, f, ratio_ss, P.IM, 5e-4);
    if ideal, tag = 'ideal'; else, tag = sprintf('wc%g', wc); end
    kv(sprintf('%s_49.5_hold_max_err_A', tag), hold_err, 'e');
    kv(sprintf('%s_49.5_td_ratio', tag), pk/P.IM);
    kv(sprintf('%s_49.5_td_phase_deg', tag), ph);
    kv(sprintf('%s_49.5_phasor_ratio', tag), ratio_ss);
    kv(sprintf('%s_49.5_settle_s', tag), t_set);
    expect(hold_err < 1e-3, [tag ' steady IC']);
    expect(abs(pk/P.IM - ratio_ss) < 5e-4, [tag ' transient']);
    expect(abs(ph - phase_ss) < 0.05, [tag ' phase']);
    expect(~isnan(t_set) && t_set < dur, [tag ' did not settle']);
end
for wc = [2 5 30 100]
    f = 49.5; dt = 1/(f*1000);
    [x0, iphref, ~] = steadyic(f, P.IREF, 'full', wc, P.KR, [], 0, false, false, P);
    [t_hold, i_hold] = rk4(f, P.IREF, 'full', false, 'qpr', wc, P.KR, [], 0, false, 2/f, dt, x0, P);
    hold_err = max(abs(i_hold - expwave(t_hold, iphref, f, 1)));
    kv(sprintf('wc%g_49.5_hold_max_err_A', wc), hold_err, 'e');
    expect(hold_err < 1e-3, sprintf('wc=%g IC equilibrium', wc));
end
[x0, iphref, ~] = steadyic(P.F0, P.IREF, 'full', 0, P.KR, [], 0, true, false, P);
[t_hold, i_hold] = rk4(P.F0, P.IREF, 'full', false, 'qpr', 0, P.KR, [], 0, true, 2/P.F0, P.DT, x0, P);
hold_err = max(abs(i_hold - expwave(t_hold, iphref, P.F0, 1)));
kv('ideal_50_hold_max_err_A', hold_err, 'e');
expect(hold_err < 1e-3, 'ideal PR at 50 Hz IC');
expect(abs(abs(iphref(1)) - P.IM)/P.IM < 1e-9, 'ideal 50 Hz current');

fprintf('[feedforward delayed by 1/fsw, phasor + RK4]\n');
idly = qprset(P.F0, P.IREF, 'delay', P.WC, P.KR, [], 0, false, false, P);
[d_ratio, d_phase] = ampphase(idly(1), P.IM);
kv('delayFF_ratio', d_ratio); kv('delayFF_phase_deg', d_phase);
kv('delayFF_Ipeak_A', abs(idly(1))); kv('delayFF_err_peak_A', abs(P.IM - idly(1)));
[t_d, i_d_t] = rk4(P.F0, P.IREF, 'delay', false, 'qpr', P.WC, P.KR, [], 0, false, 1.0, P.DT, [], P);
[d_pk, d_ph] = lastfit(t_d, i_d_t, P.F0, 1 - 1/P.F0);
kv('td_delayFF_Ipeak_A', d_pk); kv('td_delayFF_phase_deg', d_ph);
kv('td_delayFF_vs_phasor_rel', abs(d_pk - abs(idly(1)))/abs(idly(1)), 'e');
expect(abs(d_pk - abs(idly(1)))/abs(idly(1)) < 5e-4, 'delayed FF RK4');
expect(abs(d_ph - d_phase) < 0.05, 'delayed FF phase');

fprintf('[unipolar double-frequency SPWM vs average model, steady QPR + full FF]\n');
[x0, ~, ~] = steadyic(P.F0, P.IREF, 'full', P.WC, P.KR, [], 0, false, false, P);
dt_sw = 1e-6; t_sw_end = 4/P.F0;
[t_sw, i_sw, v_sw, sat_sw] = rk4pwm(P.F0, P.IREF, 'full', t_sw_end, dt_sw, x0, P);
[t_av, i_av, ~, sat_av] = rk4(P.F0, P.IREF, 'full', false, 'qpr', P.WC, P.KR, [], 0, false, t_sw_end, dt_sw, x0, P);
n2 = round(2/(P.F0*dt_sw));
[sw_pk, sw_ph] = fitcos(t_sw(end-n2+1:end), i_sw(end-n2+1:end), P.F0);
[av_pk, av_ph] = fitcos(t_av(end-n2+1:end), i_av(end-n2+1:end), P.F0);
seg_t = t_sw(end-n2+1:end); seg_i = i_sw(end-n2+1:end); seg_v = v_sw(end-n2+1:end);
i_fund = sw_pk*cos(P.W0*seg_t + sw_ph*pi/180);
rip = seg_i - i_fund;
rip_pp = max(rip) - min(rip);
ns = round(1/(P.FSW*dt_sw));
pps = []; hats = [];
for k = 1:ns:(n2 - ns)
    raw = seg_i(k:k+ns-1);
    coef = polyfit(0:ns-1, raw, 1);
    detr = raw - polyval(coef, 0:ns-1);
    m = seg_v(k + floor(ns/2)) / P.VDC;
    hat = ripple_formula(m, P);
    if hat > 0.4
        pps(end+1) = max(detr) - min(detr); %#ok<AGROW>
        hats(end+1) = hat; %#ok<AGROW>
    end
end
rel = abs(pps - hats) ./ hats;
kv('sw_Ipeak_A', sw_pk); kv('av_Ipeak_A', av_pk);
kv('sw_phase_deg', sw_ph); kv('av_phase_deg', av_ph);
kv('sw_vs_av_Ipeak_rel', abs(sw_pk - av_pk)/av_pk, 'e');
kv('sw_vs_phasor_rel', abs(sw_pk - abs(iq(1)))/abs(iq(1)), 'e');
kv('ripple_pp_global_A', rip_pp);
kv('ripple_pp_local_max_A', max(pps));
kv('ripple_pp_formula_at_samples_max_A', max(hats));
kv('ripple_local_vs_formula_med_rel', median(rel), 'e');
kv('ripple_local_vs_formula_max_rel', max(rel), 'e');
[thd40_sw, ~, spec_sw, df_sw] = thd2cyc(i_sw(end-n2+1:end), 40, dt_sw, P.F0);
[thd50_sw, ~, ~, ~] = thd2cyc(i_sw(end-n2+1:end), 50, dt_sw, P.F0);
[thd400_sw, ~, ~, ~] = thd2cyc(i_sw(end-n2+1:end), 450, dt_sw, P.F0);
[thd40_av, ~, ~, ~] = thd2cyc(i_av(end-n2+1:end), 40, dt_sw, P.F0);
[thd50_av, ~, ~, ~] = thd2cyc(i_av(end-n2+1:end), 50, dt_sw, P.F0);
nh = floor(n2/2); magp = abs(spec_sw(1:nh+1))*2/sqrt(2); magp(1) = abs(spec_sw(1));
kmin = round(1000/df_sw);
[hf_amp, ix] = max(magp(kmin+1:end));
kmax = kmin + ix - 1;
kv('THD40_sw_pct', thd40_sw); kv('THD50_sw_pct', thd50_sw);
kv('THD40_av_pct', thd40_av); kv('THD50_av_pct', thd50_av);
kv('THD_to_450_sw_pct', thd400_sw);
kv('sw_largest_hf_Hz', kmax*df_sw); kv('sw_largest_hf_Arms', hf_amp);
kv('sat_steps_sw', sat_sw, 'd'); kv('sat_steps_av_fast', sat_av, 'd');
expect(abs(sw_pk - av_pk)/av_pk < 2e-3, 'switching fundamental vs average');
expect(abs(sw_ph - av_ph) < 0.2, 'switching phase vs average');
expect(thd40_av < 0.02 && thd40_sw < 0.15, 'low-order THD not small');
expect(abs(thd40_sw - thd40_av) < 0.15, 'low-order THD average vs switching');
expect(thd400_sw > 1, 'switching THD should include the 20 kHz group');
expect(abs(kmax*df_sw - 2*P.FSW) < 150, 'ripple spectrum not at 2*fsw');
expect(median(rel) < 0.10, 'local ripple vs formula');
expect(abs(rip_pp - P.VDC/(8*P.FSW*P.L))/(P.VDC/(8*P.FSW*P.L)) < 0.05, 'global ripple pp');
expect(sat_sw == 0, 'switching run saturated');

if isempty(fails)
    fprintf('[checks] all passed\n');
else
    fprintf('[checks] FAIL\n');
    for n = 1:numel(fails), fprintf('  %s\n', fails{n}); end
end

try
    figure('Position', [40 40 1200 700]);
    k0 = round((P.TEND - 1/P.F0)/P.DT) + 1;
    tc = (0:P.NPER-1)*P.DT*1e3;
    subplot(2, 3, 1);
    plot(tc, P.IM*cos(P.W0*t_ff(k0:k0+P.NPER-1)), '--', tc, i_pi_t(k0:k0+P.NPER-1), tc, i_ff(k0:k0+P.NPER-1));
    legend('i*', 'PI', 'QPR'); title('tracking, one cycle'); xlabel('ms'); ylabel('A'); grid on;
    subplot(2, 3, 2);
    m = t_ff <= 1; plot(t_ff(m), i_ff(m), t_ff(m), i_no(m));
    legend('with FF', 'no FF'); title('startup and step'); xlabel('t / s'); ylabel('A'); grid on;
    subplot(2, 3, 3);
    kh = numel(t_h) - P.NPER;
    tch = (0:P.NPER-1)*P.DT*1e3;
    plot(tch, i_h0_t(kh:kh+P.NPER-1), tch, i_hc_t(kh:kh+P.NPER-1));
    legend('QPR', 'QPR+HC'); title(sprintf('THD %.2f%% -> %.2f%%', thd0, thdc)); xlabel('ms'); ylabel('A'); grid on;
    subplot(2, 3, 4);
    bar(P.HS, [abs(ih0(P.HS)); abs(ihc(P.HS))]'/sqrt(2));
    legend('QPR', 'HC'); title('harmonic current'); xlabel('h'); ylabel('A rms'); grid on;
    subplot(2, 3, 5);
    mpos = rows(:, 1) > 0;
    plot(rows(mpos, 1), rows(mpos, 3), 'o-', rows(mpos, 1), rows(mpos, 6), 'o-', rows(mpos, 1), rows(mpos, 9), 'o-');
    set(gca, 'XScale', 'log'); legend('50 Hz', '49.5 Hz', '50.5 Hz');
    title('amplitude error vs wc'); xlabel('wc'); ylabel('%'); grid on;
    subplot(2, 3, 6);
    sl = numel(t_sw) - round(1.5e-3/dt_sw);
    plot((t_sw(sl:end) - t_sw(sl))*1e6, i_av(sl:end), (t_sw(sl:end) - t_sw(sl))*1e6, i_sw(sl:end));
    legend('average', 'SPWM'); title(sprintf('ripple pp %.3f A', rip_pp)); xlabel('us'); ylabel('A'); grid on;
    here = fileparts(mfilename('fullpath'));
    if isempty(here), here = pwd; end
    saveas(gcf, fullfile(here, '..', 'img', 'grid_tie_inverter_pr_curves_matlab.png'));
catch e
    fprintf('figure not saved: %s\n', e.message);
end

% ================= 局部函数 =================
function kv(key, val, kind)
    if nargin < 3, kind = 'f'; end
    if kind == 'e'
        fprintf('  %-42s = %.3e\n', key, val);
    elseif kind == 'd'
        fprintf('  %-42s = %.0f\n', key, val);
    else
        fprintf('  %-42s = %.6f\n', key, val);
    end
end

function expect(cond, msg)
    if ~cond
        global fails
        if ischar(msg), fails{end+1} = msg; else, fails{end+1} = char(msg); end %#ok<AGROW>
    end
end

function g = resgain(w, kr, wc, wh, ideal)
    s = 1i*w;
    if ideal
        den = s*s + wh*wh;
        if abs(den) < 1e-6, g = Inf; else, g = 2*kr*s/den; end
    else
        g = 2*kr*wc*s/(s*s + 2*wc*s + wh*wh);
    end
end

function g = gcqpr(w, wc, kr, hs, krh, ideal, P)
    if ideal
        g = P.KP + resgain(w, kr, 0, P.W0, true);
        return
    end
    g = P.KP + resgain(w, kr, wc, P.W0, false);
    for n = 1:numel(hs)
        g = g + resgain(w, krh, wc, hs(n)*P.W0, false);
    end
end

function g = gcpi(w, P)
    g = P.KP + P.KI/(1i*w);
end

function ih = track(gc, w, im, vg, vff, P)
    if ~isfinite(gc), ih = im; return; end
    ih = (gc*im + (vff - vg)) / (P.RL + 1i*w*P.L + gc);
end

function v = vffph(h, f, mode, vg, P)
    if h ~= 1
        if strcmp(mode, 'full'), v = vg; else, v = 0; end
        return
    end
    if strcmp(mode, 'full') || strcmp(mode, 'fund')
        v = vg;
    elseif strcmp(mode, 'delay')
        v = P.VM*exp(-1i*(2*pi*f)*P.TD);
    else
        v = 0;
    end
end

function [iph, eph, vph] = qprset(f, iref, mode, wc, kr, hs, krh, ideal, distort, P)
    iph = 0i*zeros(1, 7); eph = iph; vph = iph;
    tones = 1;
    if distort, tones = [1 P.HS]; end
    for h = tones
        w = 2*pi*f*h;
        if h == 1
            im = sqrt(2)*iref; vg = P.VM;
        else
            im = 0; vg = P.FRAC(P.HS == h)*P.VM;
        end
        if ideal
            gc = gcqpr(w, wc, kr, [], 0, true, P);
        else
            gc = gcqpr(w, wc, kr, hs, krh, false, P);
        end
        vff = vffph(h, f, mode, vg, P);
        ih = track(gc, w, im, vg, vff, P);
        iph(h) = ih; eph(h) = im - ih; vph(h) = vg;
    end
end

function [iph, eph, vph] = piset(f, iref, mode, P)
    iph = 0i*zeros(1, 7); eph = iph; vph = iph;
    im = sqrt(2)*iref; vg = P.VM; w = 2*pi*f;
    gc = gcpi(w, P); vff = vffph(1, f, mode, vg, P);
    ih = track(gc, w, im, vg, vff, P);
    iph(1) = ih; eph(1) = im - ih; vph(1) = vg;
end

function [ratio, phase] = ampphase(ih, im)
    ratio = abs(ih)/abs(im);
    phase = (atan2(imag(ih), real(ih)) - atan2(imag(im), real(im)))*180/pi;
end

function [istar, vg, vff] = signals(t, f, iref_mode, ff_mode, distort, P)
    w = 2*pi*f; th = w*t;
    vg = P.VM*cos(th);
    if distort
        for n = 1:numel(P.HS)
            vg = vg + P.FRAC(n)*P.VM*cos(P.HS(n)*th);
        end
    end
    if ischar(iref_mode)
        if t < P.TSTEP, iref = 5; else, iref = P.IREF; end
    else
        iref = iref_mode;
    end
    istar = sqrt(2)*iref*cos(th);
    if strcmp(ff_mode, 'full')
        vff = vg;
    elseif strcmp(ff_mode, 'fund')
        vff = P.VM*cos(th);
    elseif strcmp(ff_mode, 'delay')
        vff = P.VM*cos(w*(t - P.TD));
    else
        vff = 0;
    end
end

function [dx, vcmd, vap] = deriv(tt, xx, f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, vap_force, P)
    [istar, vg, vff] = signals(tt, f, iref_mode, ff_mode, distort, P);
    cur = xx(1); e = istar - cur; u = P.KP*e;
    if strcmp(kind, 'pi')
        u = u + P.KI*xx(2); vcmd = u + vff;
        if ~isempty(vap_force)
            vap = vap_force;
        else
            vap = min(max(vcmd, -P.VDC), P.VDC);
        end
        dx = [(vap - P.RL*cur - vg)/P.L; 0];
        if abs(vcmd) <= P.VDC + 1e-9, dx(2) = e; end
        return
    end
    whs = [P.W0, hs*P.W0]; krs = [kr, krh*ones(1, numel(hs))]; ids = [ideal, false(1, numel(hs))];
    dx = zeros(size(xx));
    for j = 1:numel(whs)
        x1 = xx(2*j); x2 = xx(2*j+1);
        if ids(j)
            u = u + 2*krs(j)*x2;
            dx(2*j) = x2; dx(2*j+1) = -whs(j)^2*x1 + e;
        else
            u = u + 2*krs(j)*wc*x2;
            dx(2*j) = x2; dx(2*j+1) = -whs(j)^2*x1 - 2*wc*x2 + e;
        end
    end
    vcmd = u + vff;
    if ~isempty(vap_force)
        vap = vap_force;
    else
        vap = min(max(vcmd, -P.VDC), P.VDC);
    end
    dx(1) = (vap - P.RL*cur - vg)/P.L;
end

function [t, i_out, v_out, sat] = rk4(f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, t_end, dt, x0, P)
    n = round(t_end/dt);
    if strcmp(kind, 'pi'), nx = 2; else, nx = 1 + 2*(1 + numel(hs)); end
    if isempty(x0), x = zeros(nx, 1); else, x = x0(:); end
    i_out = zeros(1, n+1); v_out = zeros(1, n+1);
    i_out(1) = x(1); sat = 0;
    [~, v_out(1), ~] = deriv(0, x, f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, [], P);
    for k = 0:n-1
        tk = k*dt;
        [k1, vc, ~] = deriv(tk, x, f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, [], P);
        k2 = deriv(tk + 0.5*dt, x + 0.5*dt*k1, f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, [], P);
        k3 = deriv(tk + 0.5*dt, x + 0.5*dt*k2, f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, [], P);
        k4 = deriv(tk + dt, x + dt*k3, f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, [], P);
        x = x + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
        i_out(k+2) = x(1); v_out(k+2) = vc;
        if abs(vc) > P.VDC + 1e-9, sat = sat + 1; end
    end
    t = (0:n)*dt;
end

function [ca, slope] = carrier(t, P)
    tau = mod(t*P.FSW, 1);
    if tau < 0, tau = tau + 1; end
    if tau < 0.5
        ca = -1 + 4*tau; slope = 4*P.FSW;
    else
        ca = 3 - 4*tau; slope = -4*P.FSW;
    end
end

function vap = pwmlevel(m, carr, P)
    if m >= carr, sa = 1; else, sa = 0; end
    if -m >= carr, sb = 1; else, sb = 0; end
    vap = (sa - sb)*P.VDC;
end

function times = pwmedges(t0, t1, m, P)
    times = [t0, t1];
    inv = 2*P.FSW;
    n = floor(t0*inv) + 1;
    while n < t1*inv - 1e-12
        times(end+1) = n/inv; %#ok<AGROW>
        n = n + 1;
    end
    base = sort(times);
    extra = [];
    for n = 1:numel(base)-1
        a = base(n); b = base(n+1);
        if b <= a, continue; end
        mid = 0.5*(a + b);
        [ca, slope] = carrier(mid, P);
        if slope == 0, continue; end
        for level = [m, -m]
            tc = mid + (level - ca)/slope;
            if a + 1e-15 < tc && tc < b - 1e-15
                extra(end+1) = tc; %#ok<AGROW>
            end
        end
    end
    allv = sort([base, extra]);
    times = allv(1);
    for n = 2:numel(allv)
        if allv(n) - times(end) > 1e-14
            times(end+1) = allv(n); %#ok<AGROW>
        end
    end
end

function [t, i_out, v_out, sat] = rk4pwm(f, iref_mode, ff_mode, t_end, dt, x0, P)
    n = round(t_end/dt);
    x = x0(:);
    i_out = zeros(1, n+1); v_out = i_out;
    i_out(1) = x(1); sat = 0;
    hs = []; krh = 0;
    for k = 0:n-1
        tk = k*dt;
        [~, vc, ~] = deriv(tk, x, f, iref_mode, ff_mode, false, 'qpr', P.WC, P.KR, hs, krh, false, [], P);
        v_out(k+1) = vc;
        if abs(vc) > P.VDC + 1e-9, sat = sat + 1; end
        m = vc/P.VDC;
        edges = pwmedges(tk, tk + dt, m, P);
        for ei = 1:numel(edges)-1
            ta = edges(ei); tb = edges(ei+1); h = tb - ta;
            if h <= 0, continue; end
            [cm, ~] = carrier(0.5*(ta + tb), P);
            vap = pwmlevel(m, cm, P);
            k1 = deriv(ta, x, f, iref_mode, ff_mode, false, 'qpr', P.WC, P.KR, hs, krh, false, vap, P);
            k2 = deriv(ta + 0.5*h, x + 0.5*h*k1, f, iref_mode, ff_mode, false, 'qpr', P.WC, P.KR, hs, krh, false, vap, P);
            k3 = deriv(ta + 0.5*h, x + 0.5*h*k2, f, iref_mode, ff_mode, false, 'qpr', P.WC, P.KR, hs, krh, false, vap, P);
            k4 = deriv(ta + h, x + h*k3, f, iref_mode, ff_mode, false, 'qpr', P.WC, P.KR, hs, krh, false, vap, P);
            x = x + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
        end
        i_out(k+2) = x(1);
    end
    [~, v_out(n+1), ~] = deriv(t_end, x, f, iref_mode, ff_mode, false, 'qpr', P.WC, P.KR, hs, krh, false, [], P);
    t = (0:n)*dt;
end

function hat = ripple_formula(m, P)
    m = min(abs(m), 1);
    hat = m*(1 - m)*P.VDC/(2*P.FSW*P.L);
end

function [peak, phase] = fitcos(t, y, f)
    w = 2*pi*f;
    A = [cos(w*t(:)), sin(w*t(:))];
    ab = A \ y(:);
    peak = hypot(ab(1), ab(2));
    phase = atan2(-ab(2), ab(1))*180/pi;
end

function y = expwave(t, iph, f, tones)
    y = zeros(size(t));
    for h = tones
        w = 2*pi*f*h;
        y = y + real(iph(h))*cos(w*t) - imag(iph(h))*sin(w*t);
    end
end

function [x, iph, eph] = steadyic(f, iref, mode, wc, kr, hs, krh, ideal, distort, P)
    [iph, eph, vph] = qprset(f, iref, mode, wc, kr, hs, krh, ideal, distort, P);
    tones = 1; if distort, tones = [1 P.HS]; end
    i0 = 0;
    for h = tones, i0 = i0 + real(iph(h)); end
    whs = [P.W0, hs*P.W0]; krs = [kr, krh*ones(1, numel(hs))]; ids = [ideal, false(1, numel(hs))];
    x = i0;
    for j = 1:numel(whs)
        X1 = 0; X2 = 0;
        for h = tones
            eh = eph(h); s = 1i*h*2*pi*f;
            if ids(j)
                den = s*s + whs(j)^2;
                if abs(den) < 1e-6
                    u = iph(h)*(P.RL + s*P.L) + vph(h) - vffph(h, f, mode, vph(h), P) - P.KP*eh;
                    x2h = u/(2*krs(j)); x1h = x2h/s;
                else
                    x1h = eh/den; x2h = s*x1h;
                end
            else
                den = s*s + 2*wc*s + whs(j)^2;
                x1h = eh/den; x2h = s*x1h;
            end
            X1 = X1 + x1h; X2 = X2 + x2h;
        end
        x = [x; real(X1); real(X2)]; %#ok<AGROW>
    end
end

function v = thdph(iph, hs)
    acc = 0;
    for h = hs, acc = acc + abs(iph(h))^2; end
    v = sqrt(acc)/abs(iph(1))*100;
end

function rms = fftrms(y)
    y = y(:); N = numel(y); spec = fft(y)/N;
    nh = floor(N/2);
    peak = zeros(nh+1, 1); peak(1) = abs(spec(1));
    for k = 1:nh, peak(k+1) = 2*abs(spec(k+1)); end
    rms = peak/sqrt(2); rms(1) = peak(1);
end

function v = thd_of(rms, hmax)
    v = sqrt(sum(rms(3:hmax+1).^2))/rms(2)*100;
end

function [imin, imax, tmin] = wmm(t, cur, t0, t1)
    m = t >= t0 & t < t1;
    seg = cur(m); ts = t(m);
    [imin, k] = min(seg); imax = max(seg); tmin = ts(k);
end

function [fc, pm] = margins(wc, hs, krh, ideal, P)
    ws = logspace(1, 4.5, 20001);
    mag = zeros(size(ws)); ang = mag;
    for n = 1:numel(ws)
        w = ws(n);
        gc = gcqpr(w, wc, P.KR, hs, krh, ideal, P);
        tg = gc / (P.RL + 1i*w*P.L);
        mag(n) = abs(tg); ang(n) = atan2(imag(tg), real(tg))*180/pi;
    end
    idx = find(mag(1:end-1) >= 1 & mag(2:end) < 1);
    fc = zeros(1, numel(idx)); pm = fc;
    for n = 1:numel(idx)
        k = idx(n);
        a = log(mag(k)); b = log(mag(k+1));
        if b == a, frac = 0; else, frac = (0 - a)/(b - a); end
        w = exp(log(ws(k))*(1 - frac) + log(ws(k+1))*frac);
        ph = ang(k)*(1 - frac) + ang(k+1)*frac;
        fc(n) = w/(2*pi); pm(n) = 180 + ph;
    end
end

function p = clpoles(wc, hs, krh, ideal, P)
    whs = [P.W0, hs*P.W0];
    krs = [P.KR, krh*ones(1, numel(hs))];
    ids = [ideal, false(1, numel(hs))];
    n = 1 + 2*numel(whs);
    A = zeros(n);
    A(1, 1) = -(P.RL + P.KP)/P.L;
    for j = 1:numel(whs)
        i1 = 2 + 2*(j - 1); i2 = i1 + 1;
        if ids(j)
            A(1, i2) = 2*krs(j)/P.L;
        else
            A(1, i2) = 2*krs(j)*wc/P.L;
            A(i2, i2) = -2*wc;
        end
        A(i1, i2) = 1; A(i2, 1) = -1; A(i2, i1) = -whs(j)^2;
    end
    p = eig(A);
end

function ts = settle(t, cur, f, ratio_ss, im, tol)
    dt = t(2) - t(1);
    nper = round(1/(f*dt));
    nc = floor(numel(t)/nper);
    ratios = zeros(1, nc);
    for c = 1:nc
        sl = (c-1)*nper + (1:nper);
        [pk, ~] = fitcos(t(sl), cur(sl), f);
        ratios(c) = pk/im;
    end
    ts = NaN;
    for c = 1:nc
        if all(abs(ratios(c:end) - ratio_ss) < tol)
            ts = c/f;
            return
        end
    end
end

function [pk, ph] = lastfit(t, cur, f, t0)
    dt = t(2) - t(1);
    k0 = round(t0/dt) + 1;
    nper = round(1/(f*dt));
    [pk, ph] = fitcos(t(k0:k0+nper-1), cur(k0:k0+nper-1), f);
end

function [thd, i1, spec, df] = thd2cyc(y, hmax, dt, f0)
    y = y(:); N = numel(y); spec = fft(y)/N; df = 1/(N*dt);
    acc = 0; i1 = 0;
    for h = 1:hmax
        k = round(h*f0/df);
        r = abs(spec(k+1))*2/sqrt(2);
        if h == 1, i1 = r; else, acc = acc + r^2; end
    end
    thd = sqrt(acc)/i1*100;
end
