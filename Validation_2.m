%% Validation: manufactured solution
% Equation of motion (Section 4):  z'' + 2*zeta*wn*z' + wn^2*z = -y'',   x'' = y'' + z''
%
% Choose z(t) = zA*sin(w*t) + C at every frequency the pipeline evaluates for the chosen
% design, solve the equation of motion backwards for the base acceleration y''(t), and feed
% that y'' to ode45
clear; close all; clc;

%% Config (same values as DiffEqProjectPart2.m)
% Imperial units throughout: length in in, force in lbf, mass in slinch, time in s
config.g = 386.088; % in/s^2
config.m = 6430/175.126835; % slinch
config.maxDeflection = 0.5; % in
config.freqStep = 1; % Hz
config.fnSplitHz = 35; % Hz
config.sweepFreqs = [5, 20, 35, 35, 75, 85, 100]; % Hz
config.sweepGs = [.5, .8, .8, .6, .6, .9, .9]; % g
config.qsAxialGs = [-2, 6]; % g, + = compression

%% Design under test: the pipeline's chosen design
kIsolator = 4200; % lbf/in, OmniFlex 3000
zeta = 28/200;
result = minimaxIsolators(kIsolator, zeta, config);
design = result.low; % first minimum, the selected design
wn = sqrt(design.n*kIsolator/config.m); % rad/s
fprintf('Design under test: %d x OmniFlex 3000, fn = %.3f Hz, zeta = %.3f\n', ...
    design.n, wn/(2*pi), zeta);

opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
eom = @(t, s, yAccel) [s(2); -2*zeta*wn*s(2) - wn^2*s(1) - yAccel(t)]; % state s = [z; z']

%% Constant offset C: the worst quasi-static case
[~, iQs] = max(abs(config.qsAxialGs)); % index finding instead of using find()
qsWorstG = config.qsAxialGs(iQs); % g, +6 (compression)
C = -qsWorstG*config.g/wn^2; % in, constant part of z(t); wn^2*C = -y''_const
fprintf('Constant offset C = %.6f in (quasi-static %+g g)\n\n', C, qsWorstG);

%% Pipeline frequencies and transmissibility
rPeak = sqrt(sqrt(1 + 8*zeta^2) - 1)/(2*zeta);
rZPeak = sqrt(max(1 - 2*zeta^2, 0));
[freqs, inputG] = sweepGrid(config.sweepFreqs, config.sweepGs, config.freqStep, ...
    design.natFreqHz*[linspace(0.85, 1.15, 301), rPeak, rZPeak]); % same call as the pipeline
assert(isequal(freqs, design.freqs), 'Frequency grid does not match the pipeline''s');
Tpipe = design.maxAccelG./inputG; % pipeline: payload accel / base accel

%% Manufactured solution z(t) = zA*sin(w*t) + C at every pipeline frequency
nF = numel(freqs);
[Tmms, Tode, worstMms, worstOde] = deal(zeros(1, nF));
for i = 1:nF
    w = 2*pi*freqs(i);
    t = linspace(0, 3/freqs(i), 3001); % 3 forcing periods

    % Base acceleration amplitude per unit zA (system is linear), used to match the input level
    yUnit = @(t) -(-w^2*sin(w*t) + 2*zeta*wn*w*cos(w*t) + wn^2*sin(w*t));
    zA = inputG(i)*config.g/fitSine(t, yUnit(t), w); % in

    z = @(t) zA*sin(w*t) + C;
    zd = @(t) zA*w*cos(w*t);
    zdd = @(t) -zA*w^2*sin(w*t);
    yAccel = @(t) -(zdd(t) + 2*zeta*wn*zd(t) + wn^2*z(t)); % solved backwards from the EOM

    % Manufactured solution: deflection and payload acceleration amplitude
    Ain = fitSine(t, yAccel(t), w); % harmonic base acceleration amplitude
    Tmms(i) = fitSine(t, yAccel(t) + zdd(t), w)/Ain; % payload accel = y'' + z''
    worstMms(i) = abs(C) + zA; % worst |z| over a cycle

    % ode45 with matching initial conditions (solves for z only)
    sol = ode45(@(t, s) eom(t, s, yAccel), [0 t(end)], [z(0); zd(0)], opts);
    S = deval(sol, t);
    Tode(i) = fitSine(t, -(2*zeta*wn*S(2,:) + wn^2*S(1,:)), w)/Ain; % payload accel from z, z'
    [zAmpOde, zConstOde] = fitSine(t, S(1,:), w);
    worstOde(i) = abs(zConstOde) + zAmpOde;
end


%% Plots
figure(1);
theme("light");
title(tiledlayout(2, 1), 'Manufactured solution z = z_A sin(\\omegat) + C: 57 x OmniFlex 3000');

nexttile;
plot(freqs, Tpipe, 'k', 'LineWidth', 1.5, 'DisplayName', 'Pipeline (closed form)');
hold on;
plot(freqs(1:5:end), Tmms(1:5:end), 'bs', 'DisplayName', 'Manufactured solution');
plot(freqs(1:5:end), Tode(1:5:end), 'r.', 'MarkerSize', 10, 'DisplayName', 'ode45');
hold off;
xlabel('Frequency (Hz)'); ylabel('Payload / base accel.');
title('Transmissibility');
legend('Location', 'northeast');
grid on;

nexttile;
plot(freqs, worstMms, 'b', 'LineWidth', 1.5, 'DisplayName', 'Manufactured |C| + z_A');
hold on;
plot(freqs(1:5:end), worstOde(1:5:end), 'r.', 'MarkerSize', 10, 'DisplayName', 'ode45');
yline(design.worstZ, 'k--', 'LineWidth', 1, 'DisplayName', 'Pipeline worstZ'); % lines are 0.005 in apart,
yline(config.maxDeflection, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Limit');      % so the legend labels them
yline(abs(C), 'k:', 'Quasi-static', 'DisplayName', 'Quasi-static |C|');
hold off;
ylim([0.9*abs(C), 1.05*config.maxDeflection]); % keep the limit line and its label in view
xlabel('Frequency (Hz)'); ylabel('Worst |z| (in)');
title('Quasi-static + harmonic deflection');
legend('Location', 'eastoutside');
grid on;

%% Local functions
function [amp, offset] = fitSine(t, v, w)
% Fits f(t) = a*sin(w*t) + b*cos(w*t) + offset by least squares (exact for this form).
% amp = sqrt(a^2 + b^2) is the harmonic amplitude, offset the constant part.
coef = [sin(w*t(:)), cos(w*t(:)), ones(numel(t), 1)] \ v(:);
amp = hypot(coef(1), coef(2));
offset = coef(3);
end

