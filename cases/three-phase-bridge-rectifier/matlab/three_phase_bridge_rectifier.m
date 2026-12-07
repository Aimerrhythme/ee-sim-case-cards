% three_phase_bridge_rectifier.m  三相桥式全控整流（教学演示）
%
% 六只理想晶闸管，相电压有效值 U2，直流侧串联 R、L 和反电势 E
% （电动机惯例：E > 0 与整流电流相反）。电源电感为 0。
% 电流连续时 Ud = (3*sqrt(6)/pi)*U2*cos(alpha)，教材写成 2.34*U2*cos(alpha)。
% 纯电阻且 alpha > 60 度时改用 Ud = (3*sqrt(6)/pi)*U2*(1+cos(60+alpha))。
% 宽脉冲或双脉冲才能从零电流启动。积分器按段用 RL 的精确解，公式只作对照。
%
% 只用基础函数，不需要工具箱。文件末尾的局部函数从 R2016b 起属于基础语言。
%
% 运行:
%   run('cases/three-phase-bridge-rectifier/matlab/three_phase_bridge_rectifier.m')

clear; clc;
if exist('OCTAVE_VERSION', 'builtin')
    graphics_toolkit('gnuplot');
    set(0, 'DefaultFigureVisible', 'off');
end

P.U2 = 220;
P.f = 50;
P.R = 10;
P.L = 0.1;
P.Lsmall = 0.005;
P.Emotor = 400;
P.Ehold = -50;
P.Einv = -300;
P.omega = 2 * pi * P.f;
P.period = 1 / P.f;
P.seg = pi / 3;
P.segDt = P.seg / P.omega;
P.sqrt2 = sqrt(2);
P.sqrt3 = sqrt(3);
P.sqrt6 = sqrt(6);
P.K = 3 * P.sqrt6 / pi;
P.Kclass = 2.34;
P.Um = P.sqrt6 * P.U2;
P.iEps = 1e-9;
P.nTrap = 720;
P.pairs = [1 2; 1 3; 2 3; 2 1; 3 1; 3 2];
P.ph = [0, -2 * pi / 3, 2 * pi / 3];
P.dtStart = 1e-5;
P.tStart = 0.4;
P.pulseNarrow = 10;

rl0 = runBridge(P, 0, P.L, 0);
rl30 = runBridge(P, 30, P.L, 0);
rl60 = runBridge(P, 60, P.L, 0);
rl90 = runBridge(P, 90, P.L, 0);
r0 = runBridge(P, 0, 0, 0);
r30 = runBridge(P, 30, 0, 0);
r60 = runBridge(P, 60, 0, 0);
r90 = runBridge(P, 90, 0, 0);
r120 = runBridge(P, 120, 0, 0);
hold90 = runBridge(P, 90, P.L, P.Ehold);
inv120 = runBridge(P, 120, P.L, P.Einv);
inv0 = runBridge(P, 120, P.L, 0);
motor = runBridge(P, 30, P.L, P.Emotor);
motorSmall = runBridge(P, 30, P.Lsmall, P.Emotor);
light90 = runBridge(P, 90, P.Lsmall, 0);
delay100 = runBridge(P, 60 + 1.8, P.L, 0);
delay10 = runBridge(P, 60 + 0.18, P.L, 0);
narrowMax = startupPeak(P, 30, P.pulseNarrow, false);
doubleMean = startupMean(P, 30, P.pulseNarrow, true);
wideMean = startupMean(P, 30, 120, false);

rows = {
    'U2_V', P.U2; 'f_Hz', P.f; 'R_ohm', P.R; 'L_H', P.L; 'omega', P.omega;
    'Up_peak_V', P.sqrt2 * P.U2; 'Ull_rms_V', P.sqrt3 * P.U2; 'Ull_peak_V', P.Um;
    'K_exact', P.K; 'K_class_2p34', P.Kclass;
    'Ud0_exact_V', udTheory(P, 0, false); 'Ud0_2p34_V', udClass(P, 0, false);
    'ripple_Hz', 6 * P.f; 'pulse_gap_ms', P.period / 6 * 1e3
};
rows = addCase(P, rows, 'a0', rl0, udTheory(P, 0, false), udClass(P, 0, false));
rows = addCase(P, rows, 'a30', rl30, udTheory(P, 30, false), udClass(P, 30, false));
rows = addCase(P, rows, 'a60', rl60, udTheory(P, 60, false), udClass(P, 60, false));
rows = addCase(P, rows, 'a90', rl90, udTheory(P, 90, false), udClass(P, 90, false));
rows = addCase(P, rows, 'R0', r0, udTheory(P, 0, true), udClass(P, 0, true));
rows = addCase(P, rows, 'R30', r30, udTheory(P, 30, true), udClass(P, 30, true));
rows = addCase(P, rows, 'R60', r60, udTheory(P, 60, true), udClass(P, 60, true));
rows = addCase(P, rows, 'R90', r90, udTheory(P, 90, true), udClass(P, 90, true));
rows = addCase(P, rows, 'R120', r120, udTheory(P, 120, true), udClass(P, 120, true));
rows = addCase(P, rows, 'hold90', hold90, udTheory(P, 90, false), udClass(P, 90, false));
rows = addCase(P, rows, 'inv120', inv120, udTheory(P, 120, false), udClass(P, 120, false));
rows = addCase(P, rows, 'inv120_E0', inv0, udTheory(P, 120, false), udClass(P, 120, false));
rows = addCase(P, rows, 'motor', motor, udTheory(P, 30, false), udClass(P, 30, false));
rows = addCase(P, rows, 'motor_small', motorSmall, udTheory(P, 30, false), udClass(P, 30, false));
rows = addCase(P, rows, 'a90_Lsmall', light90, udTheory(P, 90, false), udClass(P, 90, false));
rows = addCase(P, rows, 'delay100us', delay100, udTheory(P, 60, false), udClass(P, 60, false));
rows = addCase(P, rows, 'delay10us', delay10, udTheory(P, 60, false), udClass(P, 60, false));
rows(end + 1, :) = {'narrow_Imax_A', narrowMax};
rows(end + 1, :) = {'double_Id_A', doubleMean};
rows(end + 1, :) = {'wide_Id_A', wideMean};
rows(end + 1, :) = {'Ron_0p1_drop_V', 2 * 0.1 * rl0.Id};
rows(end + 1, :) = {'Ls_1mH_drop_V', 6 * P.f * 1e-3 * rl0.Id};
rows(end + 1, :) = {'E_motor_V', P.Emotor};
rows(end + 1, :) = {'E_hold90_V', P.Ehold};
rows(end + 1, :) = {'E_inv_V', P.Einv};
rows(end + 1, :) = {'L_small_H', P.Lsmall};

fprintf('Three-phase fully-controlled bridge rectifier\n');
for k = 1:size(rows, 1)
    v = rows{k, 2};
    if abs(v) < 5e-7
        v = 0;
    end
    fprintf('  %-28s = %.6f\n', rows{k, 1}, v);
end

fig = figure('Name', 'three-phase-bridge-rectifier', 'Position', [80 40 960 940]);
plotCase(P, fig, rl0, rl30, rl60, rl90, inv120, motor, motorSmall);
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
imgDir = fullfile(here, '..', 'img');
if ~exist(imgDir, 'dir'), mkdir(imgDir); end
outPng = fullfile(imgDir, 'three_phase_bridge_rectifier_curves_matlab.png');
saveas(fig, outPng);
fprintf('  %-28s = %s\n', 'figure', outPng);

problems = {};
if abs(rl0.Ud - udTheory(P, 0, false)) > 1e-6 || ~rl0.continuous
    problems{end + 1} = 'alpha=0 偏离连续公式或电流不连续'; %#ok<AGROW>
end
if abs(rl30.Ud - udTheory(P, 30, false)) > 1e-6 || ~rl30.continuous
    problems{end + 1} = 'alpha=30 偏离连续公式或电流不连续';
end
if abs(rl60.Ud - udTheory(P, 60, false)) > 1e-6 || ~rl60.continuous
    problems{end + 1} = 'alpha=60 偏离连续公式或电流不连续';
end
if rl90.continuous || rl90.Ud < 1
    problems{end + 1} = 'alpha=90、E=0 应断续且平均电压明显高于 0';
end
if abs(r90.Ud - udTheory(P, 90, true)) > 1e-6
    problems{end + 1} = '电阻 alpha=90 偏离断续公式';
end
if abs(r120.Ud) > 1e-8
    problems{end + 1} = '电阻 alpha=120 平均电压应为 0';
end
if ~hold90.continuous || abs(hold90.Ud) > 1e-6 || abs(hold90.Id - 5) > 1e-5
    problems{end + 1} = 'alpha=90、E=-50 V 应连续且 Id=5 A';
end
if ~inv120.continuous || abs(inv120.Ud - udTheory(P, 120, false)) > 1e-6 || inv120.Id <= 0
    problems{end + 1} = '逆变没有得到负的 Ud 或电流不为正';
end
if abs(inv0.Ud) > 1e-8 || abs(inv0.Id) > 1e-8
    problems{end + 1} = 'alpha=120、E=0 应没有电压也没有电流';
end
if ~motor.continuous || abs(motor.Ud - udTheory(P, 30, false)) > 1e-6
    problems{end + 1} = '连续时反电势不应改变 Ud';
end
if motorSmall.continuous || motorSmall.Ud < motor.Ud + 5
    problems{end + 1} = 'L=5 mH 应断续且平均电压更高';
end
if delay100.Ud > rl60.Ud - 10
    problems{end + 1} = '晚 100 us 应把 Ud 拉低 10 V 以上';
end
if narrowMax > 1e-6
    problems{end + 1} = '10 度单脉冲应从零起不动';
end
if abs(doubleMean - rl30.Id) > 0.05 || abs(wideMean - rl30.Id) > 0.05
    problems{end + 1} = '双脉冲或宽脉冲没有拉到稳态电流';
end
if abs(rl0.vtDeg - 120) > 1e-6 || abs(rl0.pulses - 6) > 1e-9
    problems{end + 1} = 'alpha=0 不是 120 度、6 脉波';
end
if ~isempty(problems)
    error('校验未通过：%s', strjoin(problems, '；'));
end

% ======================= 局部函数 =======================
function u = udTheory(P, alphaDeg, resistive)
    a = alphaDeg * pi / 180;
    if resistive && a >= 2 * pi / 3 - 1e-15
        u = 0;
    elseif resistive && a > pi / 3 + 1e-15
        u = P.K * P.U2 * (1 + cos(pi / 3 + a));
    else
        u = P.K * P.U2 * cos(a);
    end
end

function u = udClass(P, alphaDeg, resistive)
    a = alphaDeg * pi / 180;
    if resistive && a >= 2 * pi / 3 - 1e-15
        u = 0;
    elseif resistive && a > pi / 3 + 1e-15
        u = P.Kclass * P.U2 * (1 + cos(pi / 3 + a));
    else
        u = P.Kclass * P.U2 * cos(a);
    end
end

function [s, c] = pairSc(P, up, lo)
    phu = P.ph(up);
    phl = P.ph(lo);
    s = P.sqrt2 * P.U2 * (cos(phu) - cos(phl));
    c = P.sqrt2 * P.U2 * (sin(phu) - sin(phl));
end

function u = udLine(s, c, omega, t)
    u = s * sin(omega * t) + c * cos(omega * t);
end

function [As, Ac, Ad] = particular(P, s, c, eBack, inductance)
    wL = P.omega * inductance;
    den = P.R * P.R + wL * wL;
    As = (P.R * s + wL * c) / den;
    Ac = (P.R * c - wL * s) / den;
    Ad = -eBack / P.R;
end

function cur = iOf(P, piece, t)
    if ~piece.on
        cur = 0;
        return
    end
    if piece.resistive
        cur = max(udLine(piece.S, piece.C, P.omega, t) - piece.uOff, 0) / P.R;
        return
    end
    decay = exp(-(t - piece.tref) / piece.tau);
    cur = piece.ih * decay + piece.As * sin(P.omega * t) + piece.Ac * cos(P.omega * t) + piece.Ad;
end

function [mx, mn] = sinExtent(P, t0, t1, s, c)
    amp = hypot(s, c);
    if amp < 1e-15 || t1 <= t0
        mx = 0;
        mn = 0;
        return
    end
    phi = atan2(c, s);
    a0 = P.omega * t0 + phi;
    a1 = P.omega * t1 + phi;
    mx = max(sin(a0), sin(a1));
    mn = min(sin(a0), sin(a1));
    twoPi = 2 * pi;
    bases = [0.5 * pi, 1.5 * pi];
    for b = 1:2
        base = bases(b);
        n = ceil((a0 - base) / twoPi - 1e-14);
        ang = base + twoPi * n;
        if ang <= a1 + 1e-12
            val = sin(ang);
            mx = max(mx, val);
            mn = min(mn, val);
        end
    end
    mx = amp * mx;
    mn = amp * mn;
end

function roots = upwardCrossings(P, t0, t1, s, c, level)
    roots = [];
    amp = hypot(s, c);
    if amp < 1e-15 || t1 <= t0 || level >= amp - 1e-12 || level <= -amp + 1e-12
        return
    end
    phi = atan2(c, s);
    delta = asin(level / amp);
    base = delta - phi;
    twoPi = 2 * pi;
    n = ceil((P.omega * t0 - base) / twoPi - 1e-14);
    for k = 1:4
        ang = base + twoPi * n;
        t = ang / P.omega;
        n = n + 1;
        if t <= t0 + 1e-14
            continue
        end
        if t > t1 + 1e-12
            break
        end
        if cos(P.omega * t + phi) > 0
            roots(end + 1) = min(t, t1); %#ok<AGROW>
        end
    end
end

function piece = makeOn(P, t0, t1, i0, up, lo, s, c, eBack, inductance)
    piece.t0 = t0;
    piece.t1 = t1;
    piece.on = true;
    piece.up = up;
    piece.lo = lo;
    piece.S = s;
    piece.C = c;
    piece.uOff = eBack;
    piece.L = inductance;
    if inductance <= 0
        piece.As = 0; piece.Ac = 0; piece.Ad = 0; piece.ih = 0;
        piece.tref = t0; piece.tau = 0; piece.resistive = true;
        return
    end
    [As, Ac, Ad] = particular(P, s, c, eBack, inductance);
    piece.As = As;
    piece.Ac = Ac;
    piece.Ad = Ad;
    piece.tau = inductance / P.R;
    piece.tref = t0;
    piece.ih = i0 - As * sin(P.omega * t0) - Ac * cos(P.omega * t0) - Ad;
    piece.resistive = false;
end

function piece = makeOff(t0, t1, up, lo, eBack, inductance)
    piece.t0 = t0;
    piece.t1 = t1;
    piece.on = false;
    piece.up = up;
    piece.lo = lo;
    piece.S = 0; piece.C = 0;
    piece.As = 0; piece.Ac = 0; piece.Ad = 0; piece.ih = 0;
    piece.tref = t0; piece.tau = 0;
    piece.uOff = eBack;
    piece.L = inductance;
    piece.resistive = inductance <= 0;
end

function tz = firstCurrentZero(P, piece, t1)
    tz = NaN;
    if t1 <= piece.t0 + 1e-15
        return
    end
    n = 80;
    step = (t1 - piece.t0) / n;
    prevT = piece.t0;
    if iOf(P, piece, piece.t0) < -P.iEps
        tz = piece.t0;
        return
    end
    hit = false;
    hi = t1;
    for j = 1:n
        t = piece.t0 + j * step;
        if iOf(P, piece, t) < -P.iEps
            hit = true;
            hi = t;
            break
        end
        prevT = t;
    end
    if ~hit
        return
    end
    lo = prevT;
    for iter = 1:60
        mid = 0.5 * (lo + hi);
        if iOf(P, piece, mid) > 0
            lo = mid;
        else
            hi = mid;
        end
    end
    tz = 0.5 * (lo + hi);
end

function [pieces, iOut] = evolveResistive(P, t0, t1, up, lo, eBack)
    [s, c] = pairSc(P, up, lo);
    amp = hypot(s, c);
    if amp > 0
        phi = atan2(c, s);
    else
        phi = 0;
    end
    marks = [t0, t1];
    if amp > 1e-12 && abs(eBack) < amp - 1e-12
        delta = asin(max(-1, min(1, eBack / amp)));
        twoPi = 2 * pi;
        bases = [delta - phi, pi - delta - phi];
        for b = 1:2
            base = bases(b);
            n0 = floor((P.omega * t0 - base) / twoPi) - 1;
            for n = n0:(n0 + 5)
                tt = (base + twoPi * n) / P.omega;
                if tt > t0 + 1e-12 && tt < t1 - 1e-12
                    marks(end + 1) = tt; %#ok<AGROW>
                end
            end
        end
    end
    marks = sort(marks);
    uniq = marks(1);
    for k = 2:numel(marks)
        if marks(k) - uniq(end) > 1e-12
            uniq(end + 1) = marks(k); %#ok<AGROW>
        end
    end
    pieces = {};
    for k = 1:(numel(uniq) - 1)
        a = uniq(k);
        b = uniq(k + 1);
        if udLine(s, c, P.omega, 0.5 * (a + b)) > eBack
            pieces{end + 1} = makeOn(P, a, b, 0, up, lo, s, c, eBack, 0); %#ok<AGROW>
        else
            pieces{end + 1} = makeOff(a, b, up, lo, eBack, 0); %#ok<AGROW>
        end
    end
    iOut = 0;
end

function [pieces, iOut] = evolveSegment(P, t0, t1, i0, up, lo, eBack, inductance)
    if inductance <= 0
        [pieces, iOut] = evolveResistive(P, t0, t1, up, lo, eBack);
        return
    end
    [s, c] = pairSc(P, up, lo);
    pieces = {};
    t = t0;
    if i0 > P.iEps
        cur = i0;
    else
        cur = 0;
    end
    guard = 0;
    iOut = cur;
    while t < t1 - 1e-12
        guard = guard + 1;
        if guard > 8
            error('一段 60 度里通断次数异常。');
        end
        uNow = udLine(s, c, P.omega, t);
        if cur > P.iEps || uNow > eBack + 1e-9
            probe = makeOn(P, t, t1, cur, up, lo, s, c, eBack, inductance);
            tz = firstCurrentZero(P, probe, t1);
            if isnan(tz) || tz >= t1 - 1e-12
                pieces{end + 1} = probe; %#ok<AGROW>
                iOut = max(iOf(P, probe, t1), 0);
                return
            end
            pieces{end + 1} = makeOn(P, t, tz, cur, up, lo, s, c, eBack, inductance); %#ok<AGROW>
            t = tz;
            cur = 0;
            continue
        end
        crosses = upwardCrossings(P, t, t1, s, c, eBack);
        if isempty(crosses)
            pieces{end + 1} = makeOff(t, t1, up, lo, eBack, inductance); %#ok<AGROW>
            iOut = 0;
            return
        end
        tOn = crosses(1);
        if tOn <= t + 1e-12
            cur = 0;
            t = t + 1e-12;
            continue
        end
        pieces{end + 1} = makeOff(t, tOn, up, lo, eBack, inductance); %#ok<AGROW>
        t = tOn;
        cur = 0;
    end
    iOut = cur;
end

function res = runBridge(P, alphaDeg, inductance, eBack)
    alpha = alphaDeg * pi / 180;
    if inductance > 0
        nPre = max(12, ceil(12 * (inductance / P.R) / P.period) + 2);
    else
        nPre = 2;
    end
    nRec = 2;
    iState = 0;
    recorded = {};
    for cycle = 0:(nPre + nRec - 1)
        for k = 0:5
            ang0 = pi / 6 + alpha + k * P.seg + 2 * pi * cycle;
            t0 = ang0 / P.omega;
            t1 = t0 + P.segDt;
            up = P.pairs(k + 1, 1);
            lo = P.pairs(k + 1, 2);
            [pieces, iState] = evolveSegment(P, t0, t1, iState, up, lo, eBack, inductance);
            if cycle >= nPre
                recorded = [recorded, pieces]; %#ok<AGROW>
            end
        end
    end
    span = recorded{end}.t1 - recorded{1}.t0;
    if abs(span - nRec * P.period) > 1e-9
        error('记录窗口不是整数个周期。');
    end
    intU = 0; intI = 0; intI2vt = 0; intI2a = 0;
    onVt = 0; onPos = 0; onNeg = 0; offTime = 0;
    iMin = 1e300; iMax = -1e300; uMin = 1e300; uMax = -1e300;
    nOn = 0;
    for n = 1:numel(recorded)
        piece = recorded{n};
        dur = piece.t1 - piece.t0;
        if ~piece.on
            intU = intU + piece.uOff * dur;
            offTime = offTime + dur;
            uMin = min(uMin, piece.uOff);
            uMax = max(uMax, piece.uOff);
            iMin = min(iMin, 0);
            iMax = max(iMax, 0);
            continue
        end
        nOn = nOn + 1;
        intU = intU + integUd(P, piece);
        intI = intI + integI(P, piece);
        [umx, umn] = sinExtent(P, piece.t0, piece.t1, piece.S, piece.C);
        uMin = min(uMin, umn);
        uMax = max(uMax, umx);
        [imn, imx] = currentExtent(P, piece);
        iMin = min(iMin, imn);
        iMax = max(iMax, imx);
        if piece.up == 1
            intI2vt = intI2vt + integI2(P, piece);
            onVt = onVt + dur;
            intI2a = intI2a + integI2(P, piece);
            onPos = onPos + dur;
        elseif piece.lo == 1
            intI2a = intI2a + integI2(P, piece);
            onNeg = onNeg + dur;
        end
    end
    res.pieces = recorded;
    res.Ud = intU / span;
    res.Id = intI / span;
    res.iMin = iMin;
    res.iMax = iMax;
    res.uMin = uMin;
    res.uMax = uMax;
    res.uPp = uMax - uMin;
    res.continuous = offTime <= 1e-9 * span && iMin > -1e-6;
    res.Ivt = sqrt(intI2vt / span);
    res.Ia = sqrt(intI2a / span);
    res.vtDeg = onVt / span * 360;
    res.aPos = onPos / span * 360;
    res.aNeg = onNeg / span * 360;
    res.pulses = nOn / nRec;
    res.balance = res.Ud - P.R * res.Id - eBack;
end

function q = integUd(P, piece)
    w = P.omega;
    q = piece.S * (-cos(w * piece.t1) + cos(w * piece.t0)) / w ...
        + piece.C * (sin(w * piece.t1) - sin(w * piece.t0)) / w;
end

function q = integI(P, piece)
    if piece.resistive
        q = (integUd(P, piece) - piece.uOff * (piece.t1 - piece.t0)) / P.R;
        return
    end
    w = P.omega;
    e0 = exp(-(piece.t0 - piece.tref) / piece.tau);
    e1 = exp(-(piece.t1 - piece.tref) / piece.tau);
    intExp = piece.ih * (-piece.tau) * (e1 - e0);
    intSin = piece.As * (-cos(w * piece.t1) + cos(w * piece.t0)) / w;
    intCos = piece.Ac * (sin(w * piece.t1) - sin(w * piece.t0)) / w;
    intDc = piece.Ad * (piece.t1 - piece.t0);
    q = intExp + intSin + intCos + intDc;
end

function q = integI2(P, piece)
    q = 0;
    if ~piece.on || piece.t1 <= piece.t0
        return
    end
    n = P.nTrap;
    h = (piece.t1 - piece.t0) / n;
    prev = iOf(P, piece, piece.t0);
    for j = 1:n
        cur = iOf(P, piece, piece.t0 + j * h);
        q = q + 0.5 * (prev * prev + cur * cur) * h;
        prev = cur;
    end
end

function [lo, hi] = currentExtent(P, piece)
    if ~piece.on
        lo = 0;
        hi = 0;
        return
    end
    lo = 1e300;
    hi = -1e300;
    n = 360;
    for j = 0:n
        cur = iOf(P, piece, piece.t0 + (piece.t1 - piece.t0) * j / n);
        lo = min(lo, cur);
        hi = max(hi, cur);
    end
end

function rows = addCase(P, rows, tag, res, theory, classU)
    flat = res.Id / P.sqrt3;
    iaFlat = res.Id * sqrt(2 / 3);
    cont = 0;
    if res.continuous
        cont = 1;
    end
    extra = {
        [tag '_Ud_sim_V'], res.Ud;
        [tag '_Ud_theory_V'], theory;
        [tag '_Ud_2p34_V'], classU;
        [tag '_Ud_err_V'], res.Ud - theory;
        [tag '_Id_A'], res.Id;
        [tag '_Imin_A'], res.iMin;
        [tag '_Imax_A'], res.iMax;
        [tag '_Ipp_A'], res.iMax - res.iMin;
        [tag '_Upp_V'], res.uPp;
        [tag '_Umax_V'], res.uMax;
        [tag '_Umin_V'], res.uMin;
        [tag '_Ivt_rms_A'], res.Ivt;
        [tag '_Ivt_flat_A'], flat;
        [tag '_Ia_rms_A'], res.Ia;
        [tag '_Ia_flat_A'], iaFlat;
        [tag '_vt_deg'], res.vtDeg;
        [tag '_a_pos_deg'], res.aPos;
        [tag '_a_neg_deg'], res.aNeg;
        [tag '_continuous'], cont;
        [tag '_pulses'], res.pulses
    };
    rows = [rows; extra]; %#ok<AGROW>
end

function iMax = startupPeak(P, alphaDeg, pulseDeg, doublePulse)
    alpha = alphaDeg * pi / 180;
    width = pulseDeg * pi / 180;
    n = round(P.tStart / P.dtStart);
    cur = 0;
    up = 0;
    lo = 0;
    iMax = 0;
    fires = pi / 6 + alpha + (0:5) * P.seg;
    for k = 1:n
        t = k * P.dtStart;
        theta = P.omega * t;
        v = P.sqrt2 * P.U2 * sin(theta - (0:2) * 2 * pi / 3);
        [gUp, gLo] = gates(P, fires, theta, width, doublePulse);
        if cur > P.iEps && up > 0 && lo > 0
            if ~isempty(gUp) && gUp(1) ~= up && v(gUp(1)) >= v(up) - 1e-8
                up = gUp(1);
            end
            if ~isempty(gLo) && gLo(1) ~= lo && v(gLo(1)) <= v(lo) + 1e-8
                lo = gLo(1);
            end
            u = v(up) - v(lo);
            cur = cur * exp(-P.dtStart * P.R / P.L) + (u / P.R) * (1 - exp(-P.dtStart * P.R / P.L));
            if cur < 0
                cur = 0;
                up = 0;
                lo = 0;
            end
        else
            cur = 0;
            up = 0;
            lo = 0;
            if ~isempty(gUp) && ~isempty(gLo) && v(gUp(1)) - v(gLo(1)) > 0
                up = gUp(1);
                lo = gLo(1);
                u = v(up) - v(lo);
                cur = (u / P.R) * (1 - exp(-P.dtStart * P.R / P.L));
            end
        end
        iMax = max(iMax, cur);
    end
end

function iMean = startupMean(P, alphaDeg, pulseDeg, doublePulse)
    alpha = alphaDeg * pi / 180;
    width = pulseDeg * pi / 180;
    n = round(P.tStart / P.dtStart);
    cur = 0;
    up = 0;
    lo = 0;
    fires = pi / 6 + alpha + (0:5) * P.seg;
    acc = 0;
    count = 0;
    tStat = P.tStart - 2 * P.period;
    for k = 1:n
        t = k * P.dtStart;
        theta = P.omega * t;
        v = P.sqrt2 * P.U2 * sin(theta - (0:2) * 2 * pi / 3);
        [gUp, gLo] = gates(P, fires, theta, width, doublePulse);
        if cur > P.iEps && up > 0 && lo > 0
            if ~isempty(gUp) && gUp(1) ~= up && v(gUp(1)) >= v(up) - 1e-8
                up = gUp(1);
            end
            if ~isempty(gLo) && gLo(1) ~= lo && v(gLo(1)) <= v(lo) + 1e-8
                lo = gLo(1);
            end
            u = v(up) - v(lo);
            cur = cur * exp(-P.dtStart / (P.L / P.R)) + (u / P.R) * (1 - exp(-P.dtStart / (P.L / P.R)));
            if cur < 0
                cur = 0;
                up = 0;
                lo = 0;
            end
        else
            cur = 0;
            up = 0;
            lo = 0;
            if ~isempty(gUp) && ~isempty(gLo) && v(gUp(1)) - v(gLo(1)) > 0
                up = gUp(1);
                lo = gLo(1);
                u = v(up) - v(lo);
                cur = (u / P.R) * (1 - exp(-P.dtStart / (P.L / P.R)));
            end
        end
        if t > tStat
            acc = acc + cur;
            count = count + 1;
        end
    end
    iMean = acc / count;
end

function [gUp, gLo] = gates(P, fires, theta, width, doublePulse)
    gUp = [];
    gLo = [];
    upDev = [1, 3, 5];
    loDev = [4, 6, 2];
    for i = 1:3
        if gated(fires, upDev(i), theta, width, doublePulse, P.seg)
            gUp(end + 1) = i; %#ok<AGROW>
        end
        if gated(fires, loDev(i), theta, width, doublePulse, P.seg)
            gLo(end + 1) = i; %#ok<AGROW>
        end
    end
end

function on = gated(fires, dev, theta, width, doublePulse, seg)
    lag = mod(theta - fires(dev), 2 * pi);
    on = lag < width;
    if ~on && doublePulse
        lag2 = mod(theta - fires(dev) - seg, 2 * pi);
        on = lag2 < width;
    end
end

function plotCase(P, fig, rl0, rl30, rl60, rl90, inv120, motor, motorSmall)
    figure(fig);
    cols = [0.12 0.31 0.47; 0.88 0.48 0.24; 0.36 0.54 0.45];
    alphas = [0, 30, 60];
    waves = {rl0, rl30, rl60};
    subplot(3, 2, 1);
    hold on;
    for k = 1:3
        [ts, ud] = sampleUd(P, waves{k}.pieces);
        plot((ts - ts(1)) * 1e3, ud, 'Color', cols(k, :), 'LineWidth', 1.1);
        plot([0 20], udTheory(P, alphas(k), false) * [1 1], '--', 'Color', cols(k, :));
    end
    xlim([0 20]); grid on;
    ylabel('ud / V'); title('阻感负载  ud 每周期 6 个波头');

    subplot(3, 2, 2);
    hold on;
    for k = 1:3
        [ts, ~, idc] = sampleUd(P, waves{k}.pieces);
        plot((ts - ts(1)) * 1e3, idc, 'Color', cols(k, :), 'LineWidth', 1.1);
    end
    xlim([0 20]); grid on;
    ylabel('id / A'); title('L = 100 mH  电流几乎是平的');

    subplot(3, 2, 3);
    gridA = linspace(0, 150, 301);
    udC = zeros(size(gridA));
    udR = zeros(size(gridA));
    for k = 1:numel(gridA)
        udC(k) = udTheory(P, gridA(k), false);
        udR(k) = udTheory(P, gridA(k), true);
    end
    plot(gridA, udC, 'Color', cols(1, :), 'LineWidth', 1.2); hold on;
    plot(gridA, udR, '--', 'Color', cols(2, :), 'LineWidth', 1.1);
    plot([0 30 60 90], [rl0.Ud rl30.Ud rl60.Ud rl90.Ud], 'o', 'Color', cols(1, :));
    plot(120, inv120.Ud, 's', 'Color', cols(1, :));
    xlim([0 150]); grid on;
    xlabel('alpha / deg'); ylabel('Ud / V'); title('平均电压');

    subplot(3, 2, 4);
    [ts, ~, ~, ia, ivt] = sampleUd(P, rl30.pieces);
    plot((ts - ts(1)) * 1e3, ia, 'Color', cols(1, :), 'LineWidth', 1.15); hold on;
    plot((ts - ts(1)) * 1e3, ivt, 'Color', cols(2, :), 'LineWidth', 1.05);
    xlim([0 40]); grid on;
    xlabel('t / ms'); ylabel('A'); title('alpha = 30  线电流与 VT1');

    subplot(3, 2, 5);
    [ts, ud, idc] = sampleUd(P, inv120.pieces);
    tx = (ts - ts(1)) * 1e3;
    plotyy(tx, ud, tx, idc);
    xlim([0 20]); grid on;
    xlabel('t / ms'); title('alpha = 120  E = -300 V  （左 ud，右 id）');

    subplot(3, 2, 6);
    [ts, ud] = sampleUd(P, motor.pieces);
    plot((ts - ts(1)) * 1e3, ud, 'Color', cols(1, :), 'LineWidth', 1.1); hold on;
    [ts2, ud2] = sampleUd(P, motorSmall.pieces);
    plot((ts2 - ts2(1)) * 1e3, ud2, 'Color', [0.75 0.22 0.17], 'LineWidth', 1.0);
    plot([0 20], [P.Emotor P.Emotor], ':', 'Color', cols(3, :));
    xlim([0 20]); grid on;
    xlabel('t / ms'); ylabel('ud / V'); title('alpha = 30  E = 400 V');
end

function [ts, ud, idc, ia, ivt] = sampleUd(P, pieces)
    t0 = pieces{1}.t0;
    t1 = pieces{end}.t1;
    n = round((t1 - t0) / P.period * 720);
    ts = t0 + ((1:n) - 0.5).' * (t1 - t0) / n;
    ud = zeros(n, 1);
    idc = zeros(n, 1);
    ia = zeros(n, 1);
    ivt = zeros(n, 1);
    p = 1;
    for j = 1:n
        while p + 1 <= numel(pieces) && pieces{p}.t1 < ts(j)
            p = p + 1;
        end
        piece = pieces{p};
        if piece.on
            ud(j) = udLine(piece.S, piece.C, P.omega, ts(j));
        else
            ud(j) = piece.uOff;
        end
        cur = iOf(P, piece, ts(j));
        idc(j) = cur;
        if piece.on && piece.up == 1
            ia(j) = cur;
            ivt(j) = cur;
        elseif piece.on && piece.lo == 1
            ia(j) = -cur;
        end
    end
end
