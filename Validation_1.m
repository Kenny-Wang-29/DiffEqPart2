clear;
clc;
close all;

%% Physical parameters
N = 57; %number of desired isolators - determined by kenny
kSingle = 4200;
kTotal = N * kSingle; % total stiffness
m = 6430 / 175.126835; % mass in imperical units - slinch (=12 slugs, 1ft/s^2)
g = 386.088; % g in inches per seconds squared
zeta = 28 / 200; % converts given 28% structural damping into discous damping of 0.14
b = 2 * zeta * sqrt(m * kTotal); % calculates viscous damping coefficient 
aBase = 6 * g; % constant acceleraton applied to rocket base

%% Hand prediction - derived from hooke's law, isolating for deflection F = k(del), del = F/k = ma/k
expectedCompression = m * aBase / kTotal; % analytical expected compression 
expectedZ = -expectedCompression; % sets to negative because it is compression


%% Run Kenny's code with constant base acceleration and zero vibration
config.m = m; 
config.g = g;
config.maxDeflection = 0.5; %allowable deflection
config.qsAxialGs = [0, 6]; % applies 2 cases for quasi-static load, 0g and 6g
config.sweepFreqs = [5, 20, 35, 35, 75, 85, 100]; % different sweep frequnecies tested
config.sweepGs = zeros(size(config.sweepFreqs)); % makes a zero vector each sweeps calculated - turning off vibration at every frequency
config.freqStep = 1; % base frequency spacing at 1hz 
config.fnSplitHz = sqrt((N - 0.5) * kSingle / m) / (2 * pi); % sets isolator search at exactly 57 isolators, which is the desired input
% tests fixed design for function made for multiple designs
% half unit controls the search, kenny's code rounds up to 57

result = minimaxIsolators(kSingle, zeta, config); % Calls isolator search fuction, returns desired outputs
kenny = result.high % extracts upper range results, which start at 57 - "high" set in function

assert(kenny.n == N, ... % confirms that the isolator count from the function output is 57, which is desired input
    'Error. The test must evaluate exactly 57 isolators. 57 is not currently counted'); % prints error message if count fails

%% Independent time-domain solution

equationOfMotion = @(t, y) [
    y(2) % is the first derrivative of y(1), which is velocity, since y is displacement
    -aBase - (b * y(2) + kTotal * y(1)) / m % second derrivative - derived from rearranging original equation of motion 
];

time = linspace(0, 2, 2001); % starts a large vector to store time values, creating 2001 entries between 0 and 2 seconds
% 2 seconds is tested to allow for vibrations to settle - proven to work
% from graph, which at t = 2 has died down

initialState = [0; 0]; % sets initial state z(0) = 0, isolators start uncompressed, zdot(0) = 0, payload starts at rest relative to rocket
options = odeset('RelTol', 1e-9, 'AbsTol', 1e-11); %sets tolerance to control numerical error - abs matters when close to zero

[t, y] = ode45(equationOfMotion, time, initialState, options); % calculates differential eqn with above variables as inputs
%(1 - equation it is solving, 2 - time inputs it is solving over, 3 -
%initial conditons 4 - tolerances to keep) stored in [t,y] outputs

z = y(:, 1); % full displacement output from ode calcualtion - displacement relative to base at each time output
zDot = y(:, 2); % full velocity output from ode calc. - velcoty relative to base
payloadAccelG = -(b * zDot + kTotal * z) / (m * g); % finds absolute acceleration for each time output

%% Result Comparison
fprintf('Constant base acceleration test: %d OmniFlex 3000 isolators\n\n', N); % overview line explaining the type of isolator analyzed
fprintf('Hand prediction for compression:     %.6f in\n', expectedCompression); % displays analytical solution 
fprintf('Compression from Kenny''s code:       %.6f in\n', kenny.worstZ); % displays compression calcualted from kenny's code
fprintf('Compression from ode45 at t = 2 s:   %.6f in\n\n', -z(end)); % takes last displacement from ode45 function (at t = 2s)
% negative to keep sign convention of compression being negative 

fprintf('Harmonic displacement from Kenny:    %.6f in (expected 0)\n', kenny.maxZ); % maximum displacement from Kenny's calcs. 
% zero is expected because the oscillations are set to zero to isolate 6g worst case

fprintf('Harmonic acceleration from Kenny:    %.6f g  (expected 0)\n', kenny.peakAccelG); % max acceleration from Kenny's calcs.
% zero is expected because vibration input is also zero

fprintf('Total payload acceleration at 2 s:   %.6f g  (expected 6)\n\n', ... % calculated acceleration at 2 seconds from ODE
    payloadAccelG(end));
% should be 6 because acceleration has settled with base, so both
% accelerate at max of 6g

tolIn = 1e-6; % sets error tolerance for calculation comparisons
tolG = 1e-6; % sets error tolerance for calculation comparisons

% comapres Kenny's displacement with the analytical solution
kennyPass = abs(kenny.worstZ - expectedCompression) < tolIn ...
    && abs(kenny.maxZ) < tolIn ...
    && abs(kenny.peakAccelG) < tolG;

% comapres the ode's displamcennt soltuion with the analytical solution
odePass = abs(z(end) - expectedZ) < tolIn ...
    && abs(payloadAccelG(end) - 6) < tolG;

if kennyPass && odePass % statement displays whether validation works
    fprintf('PASS: Both calculations agree with the predicted response.\n');
else
    fprintf('FAIL: At least one result falls outside the test tolerance.\n');
end

%% Plot the time-domain response
figure;

subplot(2, 1, 1);
plot(t, z, 'b', 'LineWidth', 1.5);
hold on;
yline(expectedZ, 'k--', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Relative displacement (in)');
title('Isolator displacement under a constant +6g base acceleration');
legend('ode45 solution', 'Predicted settled displacement');

subplot(2, 1, 2);
plot(t, payloadAccelG, 'r', 'LineWidth', 1.5);
hold on;
yline(6, 'k--', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Payload acceleration (g)');
title('Absolute acceleration of the payload');
legend('ode45 solution', 'Predicted settled acceleration');