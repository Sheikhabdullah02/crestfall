%% ======================================================================
%  Crestfall: a rally car jumping a crest (half-car model, 4 degrees of freedom)
%  ----------------------------------------------------------------------
%  DOF vector   q = [ x ; theta ; zf ; zr ]
%     x     : chassis heave at the centre of gravity (CoG)   [m]  (+ up)
%     theta : chassis pitch about the CoG                    [rad](+ nose up)
%     zf    : front wheel vertical displacement              [m]  (+ up)
%     zr    : rear  wheel vertical displacement              [m]  (+ up)
%  All coordinates are measured from STATIC EQUILIBRIUM, so gravity cancels
%  with the static spring forces and only appears through the tyre-contact
%  condition (see rhs). Integrator: 2nd-order Runge-Kutta (Heun). SI units.
%  Written for MATLAB R2026b. Base MATLAB only (no toolboxes). Local functions
%  are placed at the end of the file (supported since R2016b, so also fine in R2026b).
%  Figures use distinct line styles and markers. They are SHOWN on screen in screenTheme
%  ('dark' = black background, default) and exported twice as PNG: ./figures (white, print-safe) and ./figures_dark (black). Run time: about 5 minutes (tuning grid).
%% ======================================================================
clear; close all; clc;
doPlots   = true;                % set false to run without figures
savePlots = true;                % export PNGs: ./figures (white) and ./figures_dark (black)
screenTheme = 'dark';            % theme of the figures shown on screen: 'dark' (black) or 'light' (white)
quick     = false;               % true = much smaller sweeps (quick check of the code only)

%% 1. PARAMETERS (all model inputs are defined here) ---------------------
p.Mf = 800;   p.Mr = 600;        % half-car mass over front / rear suspension [kg]
p.m  = 40;                       % mass of each wheel [kg]
p.J  = 400;                      % half-car pitch inertia about CoG [kg m^2]
p.K  = 20e3;  p.C  = 1.5e3;      % default suspension stiffness [N/m], damping [Ns/m]
p.Kt = 300e3;                    % tyre stiffness [N/m] (zero when contact lost)
p.L  = 2.6;   p.g  = 9.81;       % wheelbase [m], gravity [m/s^2]
p.H  = 1.2;   p.W  = 25;         % crest height [m], crest length [m]
p.D0 = 5;                        % crest start [m]  (assumed)
p.Kf = p.K; p.Kr = p.K;          % front / rear spring rates (equal by default)
p.Cf = p.C; p.Cr = p.C;          % front / rear damper rates (equal by default)
p.eps = 0;                       % contact smoothing length [m]; 0 = hard switch max(0,.)
p.geo = 0;                       % 0 = small-angle kinematics, 1 = sin/cos kinematics (check only)
vDefault = 50/3.6;               % default speed 50 km/h [m/s]
p.v  = vDefault;
settle  = 6;                     % free-decay time after the crest [s]
dtFinal = 0.00125;               % final time step (justified in section 5)
Fstat = [(p.Mf+p.m)*p.g, (p.Mr+p.m)*p.g];   % static tyre loads front / rear [N]

%% 2. GEOMETRY, MATRICES AND EIGEN-ANALYSIS -------------------------------
[M, Cm, Km, L1, L2] = buildMatrices(p, true);   % linear model, tyres in contact
fprintf('\n--- CoG: L1 (to front) = %.4f m, L2 (to rear) = %.4f m ---\n', L1, L2);
disp('M ='); disp(M); disp('C ='); disp(Cm); disp('K ='); disp(Km);
fprintf('Checks: |K-K''| = %.1e, |C-C''| = %.1e, min eig(K) = %.3e\n', ...
        norm(Km-Km'), norm(Cm-Cm'), min(eig(Km)));

[V, D] = eig(Km, M);                            % undamped generalised eigenproblem
[lam, ix] = sort(diag(D));  V = V(:, ix);
wn = sqrt(lam);  fn = wn/(2*pi);
for k = 1:4, [~, im] = max(abs(V(:,k))); V(:,k) = V(:,k)/V(im,k); end   % scale: largest element = +1
A = [zeros(4), eye(4); -M\Km, -M\Cm];           % damped state matrix
ev = eig(A);  ev = ev(imag(ev) > 0);  [~, ie] = sort(imag(ev));  ev = ev(ie);
wdn = abs(ev); zeta = -real(ev)./abs(ev); wd = imag(ev);
fprintf('\nMode | wn[rad/s] fn[Hz] | damped fd[Hz] zeta | shape [x theta zf zr]\n');
for k = 1:4
    fprintf('%4d | %8.3f %7.3f | %8.3f %6.3f | [%6.3f %6.3f %6.3f %6.3f]\n', ...
            k, wn(k), fn(k), wd(k)/(2*pi), zeta(k), V(:,k));
end
eigRes.wn = wn; eigRes.fn = fn; eigRes.V = V; eigRes.fd = wd/(2*pi); eigRes.zeta = zeta;

%% 3. ROAD INPUT (STEP functions) ----------------------------------------
dd = linspace(0, p.D0 + p.W + 10, 600);
Zd = arrayfun(@(d) roadZ(d, p), dd);
fprintf('\nCrest: H = %.2f m, W = %.1f m, D0 = %.1f m (assumed). Max slope = %.3f, max |Z''''| at 120 km/h = %.1f m/s^2\n', ...
        p.H, p.W, p.D0, 1.5*p.H/(p.W/2), 6*p.H/(p.W/2)^2*(120/3.6)^2);

%% 4. VERIFICATION OF THE INTEGRATOR AND MODEL (linear model) ------------
Tend = ceil(((p.D0 + p.W + p.L)/vDefault + settle)/0.01)*0.01;   % multiple of 0.01 s
% 4a. static equilibrium: derivatives must vanish at q = 0 (both models)
[~, a0l] = rhs(0, zeros(8,1), p, prep(p), false);
[~, a0n] = rhs(0, zeros(8,1), p, prep(p), true);
fprintf('\nStatic equilibrium check: max|qdd| linear = %.1e, non-linear = %.1e\n', ...
        max(abs(a0l)), max(abs(a0n)));
% 4b. independent reference with ode45 (tight tolerances)
S = prep(p);
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',1e-3);
[tr, yr45] = ode45(@(t,y) rhsODE(t,y,p,S,false), [0 Tend], zeros(8,1), opts);
outRK = simulate(p, dtFinal, Tend, false, 'rk2');
xr = interp1(tr, yr45(:,1), outRK.t(:));
fprintf('RK2 (dt=%.5f) vs ode45: max |x diff| = %.2e m (peak x = %.4f m)\n', ...
        dtFinal, max(abs(outRK.q(:,1)-xr)), max(outRK.q(:,1)));
outEU = simulate(p, dtFinal, Tend, false, 'euler');
fprintf('Euler (dt=%.5f) vs ode45: max |x diff| = %.2e m\n', dtFinal, max(abs(outEU.q(:,1)-xr)));

%% 5. CONVERGENCE STUDY - LINEAR MODEL, DEFAULT SPEED ---------------------
dts   = [0.01 0.005 0.0025 0.00125 0.000625];   % test steps
dtRef = 0.0003125;                              % finest step used for the reference
% reference value: Richardson extrapolation of the two finest RK2 runs (error ~ dt^2)
r1 = simulate(p, dtRef,   Tend, false, 'rk2');
r2 = simulate(p, 2*dtRef, Tend, false, 'rk2');
ref.X = (4*peakInterp(r1.t, r1.q(:,1))   - peakInterp(r2.t, r2.q(:,1)))/3;
ref.V = (4*peakInterp(r1.t, r1.qd(:,1))  - peakInterp(r2.t, r2.qd(:,1)))/3;
ref.T = (4*peakInterp(r1.t, abs(r1.q(:,2))) - peakInterp(r2.t, abs(r2.q(:,2))))/3;
conv.dt = dts; conv.pkX = zeros(size(dts)); conv.pkV = conv.pkX; conv.pkT = conv.pkX; conv.rms = conv.pkX;
conv.euX = nan(size(dts));
for i = 1:numel(dts)
    o = simulate(p, dts(i), Tend, false, 'rk2');
    conv.pkX(i) = peakInterp(o.t, o.q(:,1));          % peak chassis displacement
    conv.pkV(i) = peakInterp(o.t, o.qd(:,1));         % peak chassis velocity
    conv.pkT(i) = peakInterp(o.t, abs(o.q(:,2)));     % peak pitch angle
    r = round(dts(i)/dtRef);
    conv.rms(i) = sqrt(mean((o.q(:,1) - r1.q(1:r:end,1)).^2));   % RMS error of x(t)
    if i > 1                                          % explicit Euler is unstable at dt = 10 ms
        oe = simulate(p, dts(i), Tend, false, 'euler');
        conv.euX(i) = peakInterp(oe.t, oe.q(:,1));
    end
end
conv.relX = abs(conv.pkX/ref.X - 1);                  % relative error of the peak displacement
conv.relV = abs(conv.pkV/ref.V - 1);
conv.relT = abs(conv.pkT/ref.T - 1);
conv.relEu = abs(conv.euX/ref.X - 1);
cf = polyfit(log(dts), log(conv.relX), 1);   conv.order = cf(1);       % observed order (peak x)
cE = polyfit(log(dts(2:end)), log(conv.relEu(2:end)), 1);  conv.orderEu = cE(1);
cr_ = polyfit(log(dts(2:end)), log(conv.rms(2:end)), 1);   conv.orderRms = cr_(1);
fprintf('\nConvergence (RK2, linear): dt | peak x | peak xd | peak theta | rel.err x | rel.err xd | RMS err x | Euler rel.err x\n');
for i = 1:numel(dts)
    fprintf('%9.6f | %.5f | %.5f | %.6f | %.2e | %.2e | %.2e | %.2e\n', dts(i), conv.pkX(i), conv.pkV(i), ...
            conv.pkT(i), conv.relX(i), conv.relV(i), conv.rms(i), conv.relEu(i));
end
fprintf('Reference (Richardson, dt=%.7f and %.7f): peak x %.5f | xd %.5f | theta %.6f\n', dtRef, 2*dtRef, ref.X, ref.V, ref.T);
fprintf('Observed order of accuracy: RK2 peak x = %.2f, RK2 RMS = %.2f, Euler peak x = %.2f\n', conv.order, conv.orderRms, conv.orderEu);
% stability of Heun for this system: spectral radius of the one-step amplification matrix
dtS = 0.0005:0.0005:0.06;  rho = zeros(size(dtS));
for i = 1:numel(dtS), Az = dtS(i)*A; rho(i) = max(abs(eig(eye(8)+Az+Az*Az/2))); end
conv.dtCrit = dtS(find(rho >= 1, 1)); conv.rhoFinal = max(abs(eig(eye(8)+dtFinal*A+(dtFinal*A)^2/2)));
fprintf('Heun is stable for dt below about %.4f s; spectral radius at dtFinal = %.6f\n', conv.dtCrit, conv.rhoFinal);
% non-linear convergence (airtime and pitch) at the default speed
conv.nlAir = zeros(size(dts)); conv.nlTh = conv.nlAir;
for i = 1:numel(dts)
    o = simulate(p, dts(i), Tend, true, 'rk2'); mm = contactMetrics(o);
    conv.nlAir(i) = sum(mm.air); conv.nlTh(i) = mm.pkTh;
end
oN = simulate(p, dtRef, Tend, true, 'rk2'); mN = contactMetrics(oN);
fprintf('Non-linear check (default speed): total airtime %s s, peak theta %s rad (ref %.4f s, %.4f rad)\n', ...
        mat2str(conv.nlAir,4), mat2str(conv.nlTh,4), sum(mN.air), mN.pkTh);

%% 6. LINEAR MODEL AT DEFAULT SPEED: DAMPING FROM LOGARITHMIC DECREMENT --
lin50 = simulate(p, dtFinal, Tend, false, 'rk2');
tRoadEnd = (p.D0 + p.W + p.L)/vDefault;                 % rear wheel leaves the crest
ix = find(lin50.t > tRoadEnd);
pi_ = localMaxima(lin50.q(ix,1));
xp = zeros(numel(pi_),1); tp = xp;
for j = 1:numel(pi_)
    k = ix(1) - 1 + pi_(j);
    [xp(j), tp(j)] = peakInterp(lin50.t(k-1:k+1), lin50.q(k-1:k+1,1));
end
nCyc = 2;                                               % use peak 1 and peak 3
ld.delta = log(xp(1)/xp(1+nCyc))/nCyc;
ld.zeta  = ld.delta/sqrt(4*pi^2 + ld.delta^2);
ld.Td    = (tp(1+nCyc)-tp(1))/nCyc;  ld.xp = xp; ld.tp = tp;
fprintf('\nLog decrement: peaks %s m at t = %s s\n delta = %.4f, zeta = %.4f (eigen-analysis mode 1: %.4f), Td = %.3f s (fd = %.3f Hz)\n', ...
        mat2str(xp(1:3)',4), mat2str(tp(1:3)',4), ld.delta, ld.zeta, zeta(1), ld.Td, 1/ld.Td);

%% 7. NON-LINEAR TYRE CONTACT: LINEAR vs NON-LINEAR AT DEFAULT SPEED -------
nl50 = simulate(p, dtFinal, Tend, true, 'rk2');
m50l = contactMetrics(lin50); m50n = contactMetrics(nl50);
fprintf('\nDefault speed (%.0f km/h): linear / non-linear\n', 3.6*vDefault);
fprintf(' peak x      : %.3f / %.3f m\n peak |theta| : %.3f / %.3f rad\n', m50l.pkX, m50n.pkX, m50l.pkTh, m50n.pkTh);
fprintf(' airtime f/r : (tyre force < 0 in linear) %.3f %.3f / %.3f %.3f s\n', m50l.air, m50n.air);
fprintf(' episodes f/r: %d %d / %d %d ; lift-off t = %.3f %.3f s, touch-down t = %.3f %.3f s\n', ...
        m50l.nEp, m50n.nEp, m50n.tLift, m50n.tTouch);
% centre-of-mass check while both tyres are airborne: a_cm = -g
both = (nl50.gap(:,1) <= 0) & (nl50.gap(:,2) <= 0);
acm = (1400*nl50.qdd(:,1) + p.m*nl50.qdd(:,3) + p.m*nl50.qdd(:,4))/(1400+2*p.m);
fprintf('CoM check (both airborne, %d steps): max |a_cm + g| = %.2e m/s^2\n', sum(both), max(abs(acm(both)+p.g)));

%% 7b. SMOOTH CONTACT LAW vs HARD SWITCH: WHAT CAUSES THE TOUCH-DOWN OSCILLATION?
%  smooth law  Ft = Kt*(g + sqrt(g^2 + eps^2))/2,  g = tyre compression  (-> max(0,g) as eps -> 0)
dtFine = 0.0003125;
cases = {'hard, dt 1.25 ms', 0, dtFinal; 'hard, dt 0.3125 ms', 0, dtFine; ...
         'smooth 2 mm, dt 1.25 ms', 2e-3, dtFinal; 'smooth 5 mm, dt 1.25 ms', 5e-3, dtFinal};
sm = cell(1, size(cases,1));  smM = cell(1, size(cases,1));
for i = 1:size(cases,1)
    q = p; q.eps = cases{i,2};
    sm{i} = simulate(q, cases{i,3}, Tend, true, 'rk2');  smM{i} = contactMetrics(sm{i});
    fprintf('%-26s airtime f/r %.4f %.4f s | peak Ft f/r %.0f %.0f N | touch-down %.4f %.4f s\n', ...
            cases{i,1}, smM{i}.air, smM{i}.pkFt, smM{i}.tTouch);
end
ref1 = sm{1};  win = ref1.t > 1.7 & ref1.t < 2.6;
for i = 2:size(cases,1)
    rr = round(0.00125/sm{i}.dt);  Fi = sm{i}.Ft(1:rr:end,:);  Fi = Fi(1:numel(ref1.t),:);
    fprintf('  max |Ft - Ft(hard,1.25 ms)| in touch-down window: front %.0f N, rear %.0f N\n', ...
            max(abs(Fi(win,1)-ref1.Ft(win,1))), max(abs(Fi(win,2)-ref1.Ft(win,2))));
end
% touch-down oscillation = wheel hop: spacing of the first two force maxima vs wheel-hop theory
for w = 1:2
    k0 = find(ref1.t >= smM{1}.tTouch(w), 1);  Fw = ref1.Ft(k0:k0+200, w);
    pk = localMaxima(Fw);
    fprintf('  wheel %d: first two force maxima %.0f and %.0f N, %.1f ms apart; minimum between them %.0f N\n', ...
            w, Fw(pk(1)), Fw(pk(2)), (pk(2)-pk(1))*1000*dtFinal, min(Fw(pk(1):pk(2))));
end
whop.wn = sqrt((p.Kt + p.K)/p.m);  whop.zeta = p.C/(2*sqrt((p.Kt + p.K)*p.m));
fprintf('  wheel-hop theory: fn = %.2f Hz, zeta = %.3f, damped period = %.1f ms\n', ...
        whop.wn/(2*pi), whop.zeta, 1000*2*pi/(whop.wn*sqrt(1-whop.zeta^2)));

%% 8. SPEED STUDY WITH NON-LINEAR CONTACT: 50 (default), 100, 160 km/h ----
speeds = [50 100 160];  spd = cell(1,3); mspd = cell(1,3); spdLin = cell(1,3);
for i = 1:3
    q = p; q.v = speeds(i)/3.6;
    T = ceil(((q.D0 + q.W + q.L)/q.v + settle)/0.01)*0.01;
    spd{i} = simulate(q, dtFinal, T, true, 'rk2');     mspd{i} = contactMetrics(spd{i});
    spdLin{i} = simulate(q, dtFinal, T, false, 'rk2');
    m = mspd{i};  ml = contactMetrics(spdLin{i});
    fprintf('\n%3d km/h NL: peak x %.3f m | peak theta %.3f rad (%.1f deg) | airtime f/r %.3f %.3f s | episodes %d %d | peak |a_x| %.1f m/s^2\n', ...
            speeds(i), m.pkX, m.pkTh, m.pkTh*180/pi, m.air, m.nEp, m.pkAcc);
    fprintf('        peak tyre force f/r %.0f %.0f N = %.2f and %.2f x static load\n', m.pkFt, m.pkFt./Fstat);
    fprintf('        linear: peak x %.3f m | peak theta %.3f rad | min tyre force f/r %.0f %.0f N\n', ...
            ml.pkX, ml.pkTh, ml.minFt);
end

%% 9. TUNING AT 120 km/h WITH A TRAVEL (SAG) CONSTRAINT ---------------------
p120 = p; p120.v = 120/3.6;
T120 = ceil(((p120.D0 + p120.W + p120.L)/p120.v + 4)/0.01)*0.01;
dtSweep = 0.005;                                         % coarser step for the sweep
base  = simulate(p120, dtFinal, T120, true, 'rk2'); mb = contactMetrics(base);
baseS = contactMetrics(simulate(p120, dtSweep, T120, true, 'rk2'));
A0 = sum(baseS.air); T0 = baseS.pkTh; bump0 = baseS.bump;   % normalisation: default car, same step
costFun = @(m) sum(m.air)/A0 + m.pkTh/T0 + 0.25*sum(max(m.nEp-1,0));   % lower is better
Kg = [5 7.5 10 12.5 15 17.5 20 22.5 25 30 40]*1e3;       % spring-rate grid [N/m]
Cg = [0.5 1 2 3 5 8]*1e3;                                % damper grid [Ns/m]
if quick, Kg = [15 20 25]*1e3; Cg = [2 5]*1e3; end
nK = numel(Kg); nC = numel(Cg);
sw = zeros(nK*nK*nC*nC, 11);  row = 0;      % [Kf Kr Cf Cr cost airF airR pkTh nEpTot bumpF bumpR]
for a = 1:nK, for b = 1:nK, for c = 1:nC, for d = 1:nC
    q = p120; q.Kf = Kg(a); q.Kr = Kg(b); q.Cf = Cg(c); q.Cr = Cg(d);
    m = contactMetrics(simulate(q, dtSweep, T120, true, 'rk2'));
    row = row + 1;
    sw(row,:) = [Kg(a) Kg(b) Cg(c) Cg(d) costFun(m) m.air(1) m.air(2) m.pkTh sum(m.nEp) m.bump(1) m.bump(2)];
end, end, end, end
sagF = p.Mf*p.g./sw(:,1);  sagR = p.Mr*p.g./sw(:,2);     % static sag of each axle [m]
bumpOK = sw(:,10) <= bump0(1) + 1e-9 & sw(:,11) <= bump0(2) + 1e-9;   % bump travel no worse than default
[~, iu] = min(sw(:,5));
fprintf('\nUNCONSTRAINED grid optimum: Kf=%.1f Kr=%.1f kN/m, Cf=%.1f Cr=%.1f kNs/m, cost %.3f, airtime %.3f %.3f s, static sag %.2f %.2f m\n', ...
        sw(iu,1:4)/1e3, sw(iu,5), sw(iu,6:7), sagF(iu), sagR(iu));
allowDefault = p.Mf*p.g/p.K;                             % droop travel the default car already uses (front)
allow = [0.25 0.30 allowDefault 0.50 0.60 0.80 1.00 1.60];
fprintf('Sag allowance [m] | Kf Kr [kN/m] Cf Cr [kNs/m] | cost | airtime f/r [s] | peak pitch [rad]\n');
best = zeros(numel(allow), 11);
for k = 1:numel(allow)
    ok = sagF <= allow(k) + 1e-9 & sagR <= allow(k) + 1e-9 & bumpOK;
    cc = sw(:,5); cc(~ok) = inf;  [cmin, ib] = min(cc);  best(k,:) = sw(ib,:);
    if isinf(cmin), fprintf('  %.4f | no feasible design on this grid\n', allow(k)); continue; end
    fprintf('  %.4f | %5.1f %5.1f | %4.1f %4.1f | %.3f | %.3f %.3f | %.3f\n', allow(k), sw(ib,1:2)/1e3, sw(ib,3:4)/1e3, sw(ib,5), sw(ib,6:7), sw(ib,8));
end
tuned = p120; kk = find(abs(allow - allowDefault) < 1e-12);
tuned.Kf = best(kk,1); tuned.Kr = best(kk,2); tuned.Cf = best(kk,3); tuned.Cr = best(kk,4);
tun = simulate(tuned, dtFinal, T120, true, 'rk2'); mt = contactMetrics(tun);
fprintf('\nCHOSEN DESIGN (sag <= default car): Kf=%.0f Kr=%.0f N/m, Cf=%.0f Cr=%.0f Ns/m\n', tuned.Kf, tuned.Kr, tuned.Cf, tuned.Cr);
fprintf('120 km/h default : airtime f/r %.3f %.3f s | episodes %d %d | peak theta %.3f rad | peak x %.3f m | bump travel %.3f %.3f m | rear peak Ft %.2f x static\n', ...
        mb.air, mb.nEp, mb.pkTh, mb.pkX, mb.bump, mb.pkFt(2)/Fstat(2));
fprintf('120 km/h chosen  : airtime f/r %.3f %.3f s | episodes %d %d | peak theta %.3f rad | peak x %.3f m | bump travel %.3f %.3f m | rear peak Ft %.2f x static\n', ...
        mt.air, mt.nEp, mt.pkTh, mt.pkX, mt.bump, mt.pkFt(2)/Fstat(2));
% sensitivity of the cost to each parameter around the chosen design (one at a time, +/- one grid step)
fprintf('Cost around the chosen design (each row changes one parameter, cost at dt = %.3f s):\n', dtSweep);
pn = {'Cf','Cr','Kf','Kr'};  pv = {[1e3 2e3 3e3], [3e3 5e3 8e3], [17.5e3 20e3 22.5e3], [12.5e3 15e3 17.5e3]};
for k = 1:4
    cs = zeros(1,3);
    for j = 1:3
        q = tuned;  q.(pn{k}) = pv{k}(j);
        cs(j) = costFun(contactMetrics(simulate(q, dtSweep, T120, true, 'rk2')));
    end
    fprintf('  %s = %s -> cost %s\n', pn{k}, mat2str(pv{k}), mat2str(cs,4));
end
% robustness of the chosen set at other speeds
for vv = [100 120 140 160]
    q0 = p; q0.v = vv/3.6; q1 = tuned; q1.v = vv/3.6;
    T = ceil(((q0.D0+q0.W+q0.L)/q0.v + 4)/0.01)*0.01;
    m0 = contactMetrics(simulate(q0, dtFinal, T, true, 'rk2'));
    m1 = contactMetrics(simulate(q1, dtFinal, T, true, 'rk2'));
    fprintf('%3d km/h : default airtime %.3f s, theta %.3f | tuned airtime %.3f s, theta %.3f\n', ...
            vv, sum(m0.air), m0.pkTh, sum(m1.air), m1.pkTh);
end

%% 9b. WHERE DOES THE SMALL-ANGLE ASSUMPTION STOP BEING TRUSTWORTHY? --------
%  peak |theta| against speed for the default and the chosen design, with small-angle
%  kinematics (geo = 0) and with sin/cos kinematics (geo = 1, vertical chassis motion only).
vmap = 20:5:180;  if quick, vmap = 20:40:180; end
% columns: [v, thD, thDx, thT, thTx, airD, airDx, airT, airTx]  (D = default, T = chosen, x = sin/cos kinematics)
vm2 = zeros(numel(vmap), 9);  vm2(:,1) = vmap(:);
for i = 1:numel(vmap)
    for cfg = 1:2
        for gg = 0:1
            q = p; if cfg == 2, q.Kf = tuned.Kf; q.Kr = tuned.Kr; q.Cf = tuned.Cf; q.Cr = tuned.Cr; end
            q.v = vmap(i)/3.6;  q.geo = gg;
            T = ceil(((q.D0+q.W+q.L)/q.v + 4)/0.01)*0.01;
            m = contactMetrics(simulate(q, dtFinal, T, true, 'rk2'));
            vm2(i, 1 + 2*(cfg-1) + gg + 1) = m.pkTh;
            vm2(i, 5 + 2*(cfg-1) + gg + 1) = sum(m.air);
        end
    end
end
vm = vm2;
thLim = 0.3;                                              % small-angle limit [rad]
cfgName = {'Default car','Chosen design'};
for cfg = 1:2
    th = vm(:, 1 + 2*(cfg-1) + 1);  i1 = find(th > thLim, 1);
    vc = vm(i1-1,1) + (thLim - th(i1-1))/(th(i1) - th(i1-1))*(vm(i1,1) - vm(i1-1,1));
    fprintf('%s: peak pitch exceeds %.1f rad above about %.0f km/h\n', cfgName{cfg}, thLim, vc);
end
fprintf('Error of sin(theta) = theta at 0.3 rad: %.1f %%, of cos(theta) = 1: %.1f %%\n', 100*(0.3-sin(0.3))/sin(0.3), 100*(1-cos(0.3)));

%% 10. PLOTS (distinct line styles; shown in screenTheme, both a white and a black PNG set are exported) --
if doPlots
  runs = {};
  if savePlots, if strcmp(screenTheme, 'dark'), runs{end+1} = 'light'; else, runs{end+1} = 'dark'; end, end
  runs{end+1} = screenTheme;                 % the screen theme is drawn last so its figures stay open
  for thm = runs
    thm = thm{1};
    setappdata(groot, 'figTheme', thm);
    if strcmp(thm, 'dark')
        bg = [0.11 0.11 0.11];  fg = [0.92 0.92 0.92];  gridA = 0.30;
        cb = [0.40 0.70 1.00];  cr = [1.00 0.45 0.40];  cg = [0.45 0.90 0.50];  ck = [1 1 1];  co = [1.00 0.70 0.20];  cgy = [0.70 0.70 0.70];
    else
        bg = [1 1 1];           fg = [0 0 0];           gridA = 0.15;
        cb = [0.00 0.25 0.60];  cr = [0.80 0.10 0.10];  cg = [0.00 0.45 0.20];  ck = [0 0 0];  co = [0.85 0.45 0.00];  cgy = [0.50 0.50 0.50];
    end
    dflt = {'defaultFigureColor',bg; 'defaultAxesColor',bg; 'defaultAxesXColor',fg; 'defaultAxesYColor',fg; ...
            'defaultAxesZColor',fg; 'defaultAxesGridColor',fg; 'defaultAxesMinorGridColor',fg; 'defaultAxesGridAlpha',gridA; ...
            'defaultTextColor',fg; 'defaultLegendColor',bg; 'defaultLegendTextColor',fg; ...
            'defaultLegendEdgeColor',fg; 'defaultColorbarColor',fg; 'defaultAxesFontSize',11; ...
            'defaultLineLineWidth',1.6};
    for kd = 1:size(dflt,1)
        try, set(groot, dflt{kd,1}, dflt{kd,2}); catch, end
    end

    f = newFig('Name','Road','Position',[100 100 760 640]);
    subplot(2,1,1); plot(dd, Zd, '-', 'Color', ck); grid on; xlabel('Distance d [m]'); ylabel('Z [m]'); title('Road crest Z(d)');
    subplot(2,1,2); tt = lin50.t;
    plot(tt, lin50.road(:,1), '-', 'Color', cb); hold on; plot(tt, lin50.road(:,2), '--', 'Color', cr); grid on;
    xlabel('Time [s]'); ylabel('Road height [m]'); legend('front wheel', 'rear wheel (delayed L/v)', 'Location', 'best');
    finishFig(f, 'road', savePlots, thm, screenTheme);

    f = newFig('Name','Mode shapes','Position',[100 100 760 640]);
    for k = 1:4, subplot(2,2,k); bar(V(:,k), 'FaceColor', cgy*0.8, 'EdgeColor', ck); grid on;
        set(gca,'XTickLabel',{'x','\theta','z_f','z_r'}); title(sprintf('Mode %d: %.2f Hz', k, fn(k))); end
    finishFig(f, 'modes', savePlots, thm, screenTheme);

    f = newFig('Name','Convergence','Position',[100 100 760 560]);
    loglog(dts, conv.relX, 'o-', 'Color', cb, 'MarkerFaceColor', cb); hold on;
    loglog(dts, conv.relV, 's--', 'Color', cr, 'MarkerFaceColor', bg);
    loglog(dts, conv.relT, '^:', 'Color', cg, 'MarkerFaceColor', bg);
    loglog(dts(2:end), conv.relEu(2:end), 'd-.', 'Color', co, 'MarkerFaceColor', co);
    loglog(dts, conv.relX(1)*(dts/dts(1)).^2, '-', 'Color', cgy);
    loglog(dts(2:end), conv.relEu(2)*(dts(2:end)/dts(2)), '-', 'Color', cgy);
    grid on; xlabel('Time step \Deltat [s]'); ylabel('Relative error of the peak value');
    legend('RK2: peak x','RK2: peak velocity','RK2: peak pitch','Euler: peak x (unstable at 10 ms)','slope 2','slope 1','Location','southeast');
    finishFig(f, 'convergence', savePlots, thm, screenTheme);

    f = newFig('Name','Linear damping (log decrement)','Position',[100 100 820 480]);
    plot(lin50.t, lin50.q(:,1), '-', 'Color', cb); hold on; plot(lin50.t, lin50.road(:,1), '--', 'Color', ck);
    plot(ld.tp(1:3), ld.xp(1:3), 'o', 'Color', cr, 'MarkerFaceColor', cr); grid on;
    xlabel('Time [s]'); ylabel('Displacement [m]'); legend('chassis x','road (front)','peaks used','Location','best');
    finishFig(f, 'logdec', savePlots, thm, screenTheme);

    f = newFig('Name','Linear vs non-linear (default speed)','Position',[100 100 900 640]);
    nm = {'x [m]','\theta [rad]','z_f [m]','z_r [m]'};
    for k = 1:4, subplot(2,2,k);
        plot(lin50.t, lin50.q(:,k), '--', 'Color', cb, 'LineWidth', 2.2); hold on;
        plot(nl50.t, nl50.q(:,k), '-', 'Color', cr); grid on;
        xlabel('Time [s]'); ylabel(nm{k}); if k==1, legend('linear','non-linear','Location','best'); end; end
    finishFig(f, 'linnl', savePlots, thm, screenTheme);

    f = newFig('Name','Tyre force','Position',[100 100 820 520]);
    plot(nl50.t, nl50.Ft(:,1)/1e3, '-', 'Color', cb); hold on; plot(nl50.t, nl50.Ft(:,2)/1e3, '--', 'Color', cr);
    plot(lin50.t, lin50.Ft(:,1)/1e3, ':', 'Color', ck, 'LineWidth', 2); grid on;
    xlabel('Time [s]'); ylabel('Tyre force [kN]'); legend('front, non-linear','rear, non-linear','front, linear','Location','best');
    finishFig(f, 'tyreforce', savePlots, thm, screenTheme);

    f = newFig('Name','Smooth contact','Position',[100 100 860 640]);
    ls = {'-','--',':','-.'};  cs = {cb, cr, ck, co};
    subplot(2,1,1);
    for i = 1:4, plot(sm{i}.t, sm{i}.Ft(:,1)/1e3, ls{i}, 'Color', cs{i}); hold on; end
    xlim([1.7 2.6]); grid on; ylabel('Front tyre force [kN]'); legend(cases(:,1), 'Location', 'northwest');
    subplot(2,1,2);
    for i = 1:4, plot(sm{i}.t, sm{i}.Ft(:,2)/1e3, ls{i}, 'Color', cs{i}); hold on; end
    xlim([1.8 2.7]); grid on; xlabel('Time [s]'); ylabel('Rear tyre force [kN]');
    finishFig(f, 'smooth', savePlots, thm, screenTheme);

    f = newFig('Name','Speed study','Position',[100 100 980 700]);
    for i = 1:3
        subplot(3,3,i); plot(spd{i}.t, spd{i}.q(:,1), '-', 'Color', cb); hold on; plot(spd{i}.t, spd{i}.road(:,1), '--', 'Color', ck); grid on;
        title(sprintf('%d km/h', speeds(i))); ylabel('x [m]'); if i==1, legend('chassis x','road (front)','Location','best'); end
        subplot(3,3,3+i); plot(spd{i}.t, spd{i}.q(:,2)*180/pi, '-', 'Color', cr); hold on;
        plot(spd{i}.t([1 end]), 17.2*[1 1], ':', 'Color', ck); plot(spd{i}.t([1 end]), -17.2*[1 1], ':', 'Color', ck); grid on; ylabel('pitch [deg]');
        subplot(3,3,6+i); plot(spd{i}.t, spd{i}.Ft(:,1)/1e3, '-', 'Color', cb); hold on; plot(spd{i}.t, spd{i}.Ft(:,2)/1e3, '--', 'Color', cr); grid on;
        ylabel('tyre force [kN]'); xlabel('Time [s]'); if i==1, legend('front','rear','Location','best'); end
    end
    finishFig(f, 'speed', savePlots, thm, screenTheme);

    f = newFig('Name','Tuning at 120 km/h','Position',[100 100 980 700]);
    subplot(2,2,1);
    plot(allow, best(:,5), 'o-', 'Color', cb, 'MarkerFaceColor', cb); hold on;
    plot(allow(kk), best(kk,5), 'p', 'Color', cr, 'MarkerFaceColor', cr, 'MarkerSize', 12); grid on;
    xlabel('Allowed static sag per axle [m]'); ylabel('Best cost on the grid'); title('Cost against travel allowance');
    subplot(2,2,2);
    JKK = nan(nK, nK);
    for a = 1:nK, for b = 1:nK
        ii = sw(:,1) == Kg(a) & sw(:,2) == Kg(b) & bumpOK & sagF <= allowDefault + 1e-9 & sagR <= allowDefault + 1e-9;
        if any(ii), JKK(a,b) = min(sw(ii,5)); end
    end, end
    imagesc(Kg/1e3, Kg/1e3, JKK); set(gca,'YDir','normal'); colorbar; xlabel('K_r [kN/m]'); ylabel('K_f [kN/m]'); title('Best cost, feasible designs only');
    subplot(2,2,3); plot(base.t, base.q(:,2), '--', 'Color', cr); hold on; plot(tun.t, tun.q(:,2), '-', 'Color', cb);
    plot(base.t([1 end]), 0.3*[1 1], ':', 'Color', ck); grid on; ylabel('pitch [rad]'); xlabel('Time [s]'); legend('default','chosen','0.3 rad','Location','best');
    subplot(2,2,4); plot(base.t, base.Ft(:,2)/1e3, '--', 'Color', cr); hold on; plot(tun.t, tun.Ft(:,2)/1e3, '-', 'Color', cb); grid on;
    ylabel('rear tyre force [kN]'); xlabel('Time [s]');
    finishFig(f, 'tuning', savePlots, thm, screenTheme);

    f = newFig('Name','Small-angle validity map','Position',[100 100 820 520]);
    plot(vm(:,1), vm(:,2), '-o', 'Color', cr, 'MarkerFaceColor', cr, 'MarkerSize', 4); hold on;
    plot(vm(:,1), vm(:,3), '--', 'Color', cr);
    plot(vm(:,1), vm(:,4), '-s', 'Color', cb, 'MarkerFaceColor', cb, 'MarkerSize', 4);
    plot(vm(:,1), vm(:,5), '--', 'Color', cb);
    plot(vm([1 end],1), thLim*[1 1], ':', 'Color', ck, 'LineWidth', 2); grid on; ylim([0 1.6]);
    xlabel('Speed [km/h]'); ylabel('Peak |\theta| [rad]');
    legend('default, small-angle','default, sin/cos','chosen, small-angle','chosen, sin/cos','0.3 rad limit','Location','northwest');
    finishFig(f, 'validity', savePlots, thm, screenTheme);
end
end

%% ======================================================================
%  LOCAL FUNCTIONS
%% ======================================================================
function f = newFig(varargin)
% Create a figure in the current theme (appdata 'figTheme': 'dark' or 'light')
    thm = getappdata(groot, 'figTheme');
    if isempty(thm), thm = 'light'; end
    f = figure(varargin{:});
    try, theme(f, thm); catch, end          % R2025a+ figure theme
    try, f.Theme = thm; catch, end
    if strcmp(thm, 'dark'), set(f, 'Color', [0.11 0.11 0.11]); else, set(f, 'Color', 'w'); end
end

function finishFig(f, name, savePlots, thm, screenTheme)
% Export the figure (white set -> ./figures, black set -> ./figures_dark); close it if it is not for the screen
    if savePlots
        if strcmp(thm, 'dark'), folder = 'figures_dark'; else, folder = 'figures'; end
        saveFig(f, name, folder);
    end
    if ~strcmp(thm, screenTheme), close(f); end
end

function saveFig(f, name, folder)
% Export a figure as PNG into a folder inside the current folder. A full path is used on purpose:
% exist(folder,'dir') would also find a same-named folder elsewhere on the MATLAB path and skip mkdir.
    outDir = fullfile(pwd, folder);
    if ~isfolder(outDir)
        [ok, msg] = mkdir(outDir);
        if ~ok
            warning('Cannot create %s (%s). Saving to the temp folder instead.', outDir, msg);
            outDir = tempdir;
        end
    end
    fn = fullfile(outDir, [name '.png']);
    try
        exportgraphics(f, fn, 'Resolution', 300, 'BackgroundColor', f.Color);
    catch
        set(f, 'InvertHardcopy', 'off');
        print(f, fn, '-dpng', '-r300');
    end
    fprintf('  saved %s\n', fn);
end

function [M, Cm, Km, L1, L2] = buildMatrices(p, withTyre)
% Mass, damping and stiffness matrices of the 4DOF half-car, q = [x theta zf zr]
    Mt = p.Mf + p.Mr;
    L1 = p.Mr/Mt*p.L;                 % CoG -> front suspension (moment balance Mf*L1 = Mr*L2)
    L2 = p.Mf/Mt*p.L;                 % CoG -> rear  suspension
    kt = p.Kt*withTyre;
    M  = diag([Mt, p.J, p.m, p.m]);
    f = @(kf, kr, tf, tr) [ kf+kr,        kf*L1-kr*L2,      -kf,     -kr;
                            kf*L1-kr*L2,  kf*L1^2+kr*L2^2,  -kf*L1,   kr*L2;
                           -kf,          -kf*L1,             kf+tf,   0;
                           -kr,           kr*L2,             0,       kr+tr ];
    Km = f(p.Kf, p.Kr, kt, kt);       % suspension + tyre stiffness
    Cm = f(p.Cf, p.Cr, 0, 0);         % suspension damping only (no tyre damping)
end

function S = prep(p)
% Pre-computed quantities used by the right-hand side
    [M, Cs, Ks, L1, L2] = buildMatrices(p, false);   % chassis + suspension only
    S.Mi = inv(M);  S.Cs = Cs;  S.Ks = Ks;  S.L1 = L1;  S.L2 = L2;
    S.dst = [(p.Mf+p.m)*p.g/p.Kt, (p.Mr+p.m)*p.g/p.Kt];   % static tyre deflections [m]
end

function z = stepFun(d, d1, z1, d2, z2)
% STEP(d,d1,z1,d2,z2): smooth cubic step
    if d <= d1
        z = z1;
    elseif d >= d2
        z = z2;
    else
        al = (d - d1)/(d2 - d1);
        z = z1 + (z2 - z1)*al^2*(3 - 2*al);
    end
end

function z = roadZ(d, p)
% Road crest Z(d): two STEP functions (rise then fall)
    if d <= p.D0 + p.W/2
        z = stepFun(d, p.D0, 0, p.D0 + p.W/2, p.H);
    else
        z = stepFun(d, p.D0 + p.W/2, p.H, p.D0 + p.W, 0);
    end
end

function [yf, yr] = roadInput(t, p)
% d = v t at the front wheel; the rear wheel reaches each point L/v later
    yf = roadZ(p.v*t, p);
    yr = roadZ(p.v*t - p.L, p);
end

function y = smax(x, e)
% max(0,x) for e = 0, otherwise the smooth version (x + sqrt(x^2 + e^2))/2
    if e <= 0
        y = max(0, x);
    else
        y = 0.5*(x + sqrt(x.^2 + e^2));
    end
end

function [dy, a, Ft, rd, gp] = rhs(t, y, p, S, nonlinear)
% State derivative. y = [q; qd]. Ft = TOTAL tyre force [front rear] (N), gp = tyre compression [m].
    q = y(1:4);  qd = y(5:8);
    [yf, yr] = roadInput(t, p);  rd = [yf yr];
    % tyre compression = static deflection + road height - wheel displacement
    gp = [S.dst(1) + yf - q(3), S.dst(2) + yr - q(4)];
    if nonlinear
        Ft  = p.Kt*smax(gp, p.eps);   % unilateral contact: no tension, Kt -> 0 when airborne
        dF  = Ft - p.Kt*smax(S.dst, p.eps);   % force increment about static equilibrium
    else
        Ft  = p.Kt*gp;                % linear model: tyre can pull (unphysical)
        dF  = Ft - p.Kt*S.dst;
    end
    if p.geo == 0                     % small-angle kinematics (default)
        f = -S.Cs*qd - S.Ks*q + [0; 0; dF(1); dF(2)];
    else                              % sin/cos kinematics, vertical chassis translation only (check)
        s = sin(q(2));  c = cos(q(2));
        sf = q(3) - q(1) - S.L1*s;           sr = q(4) - q(1) + S.L2*s;
        sfd = qd(3) - qd(1) - S.L1*c*qd(2);  srd = qd(4) - qd(1) + S.L2*c*qd(2);
        Fsf = p.Kf*sf + p.Cf*sfd;            Fsr = p.Kr*sr + p.Cr*srd;
        f = [Fsf + Fsr; c*(S.L1*Fsf - S.L2*Fsr); -Fsf + dF(1); -Fsr + dF(2)];
    end
    a  = S.Mi*f;
    dy = [qd; a];
end

function dy = rhsODE(t, y, p, S, nonlinear)
    dy = rhs(t, y, p, S, nonlinear);
end

function out = simulate(p, dt, Tend, nonlinear, method)
% Fixed-step integrator: 'rk2' (Heun / explicit trapezoid) or 'euler'
    S = prep(p);  N = round(Tend/dt);  t = (0:N)*dt;
    y = zeros(N+1, 8);  qdd = zeros(N+1, 4);  Ft = zeros(N+1, 2);  rd = zeros(N+1, 2);  gp = zeros(N+1, 2);
    for n = 1:N+1
        [k1, a, F, r, g_] = rhs(t(n), y(n,:)', p, S, nonlinear);
        qdd(n,:) = a';  Ft(n,:) = F;  rd(n,:) = r;  gp(n,:) = g_;
        if n == N+1, break; end
        if strcmp(method, 'euler')
            y(n+1,:) = y(n,:) + dt*k1';
        else
            k2 = rhs(t(n) + dt, y(n,:)' + dt*k1, p, S, nonlinear);
            y(n+1,:) = y(n,:) + 0.5*dt*(k1' + k2');
        end
    end
    out.t = t';  out.q = y(:,1:4);  out.qd = y(:,5:8);  out.qdd = qdd;
    out.Ft = Ft;  out.road = rd;  out.gap = gp;  out.dt = dt;  out.p = p;
    if p.geo == 0, sth = out.q(:,2); else, sth = sin(out.q(:,2)); end
    out.sc = [out.q(:,3) - out.q(:,1) - S.L1*sth, out.q(:,4) - out.q(:,1) + S.L2*sth];  % spring compression change [m]
end

function [pk, tk] = peakInterp(t, x)
% Maximum of x with 3-point parabolic refinement (removes peak-sampling error)
    [~, i] = max(x);
    if i == 1 || i == numel(x), pk = x(i); tk = t(i); return; end
    y0 = x(i-1); y1 = x(i); y2 = x(i+1);
    den = y0 - 2*y1 + y2;
    if den == 0, del = 0; else, del = 0.5*(y0 - y2)/den; end
    pk = y1 - 0.25*(y0 - y2)*del;  tk = t(i) + del*(t(2) - t(1));
end

function idx = localMaxima(x)
    idx = find(x(2:end-1) > x(1:end-2) & x(2:end-1) >= x(3:end)) + 1;
end

function m = contactMetrics(o)
% Key outputs: airtime, number of airborne episodes, lift-off / touch-down times, peaks
    dt = o.dt;  m.air = zeros(1,2);  m.nEp = zeros(1,2);  m.tLift = nan(1,2);  m.tTouch = nan(1,2);
    for w = 1:2
        a = o.gap(:,w) <= 0;                           % airborne flag (tyre not compressed)
        m.air(w) = sum(a)*dt;
        st = find(diff([0; a(:)]) == 1);  en = find(diff([a(:); 0]) == -1);
        m.nEp(w) = numel(st);
        if ~isempty(st), m.tLift(w) = o.t(st(1)); m.tTouch(w) = o.t(en(1)) + dt; end
    end
    m.pkX  = peakInterp(o.t, o.q(:,1));
    m.pkTh = peakInterp(o.t, abs(o.q(:,2)));
    m.pkAcc = max(abs(o.qdd(:,1)));
    m.pkFt = max(o.Ft);  m.minFt = min(o.Ft);
    m.bump = max(o.sc);                                % largest extra spring compression [m]
end
