%% ========================================================================
%  POWER PLANT ENGINE COOLING CIRCUIT (RADIATOR-COOLED)
%  Dynamic model, temperature control, digital twin and machine-learning
%  fault detection
%  ------------------------------------------------------------------------
%  Author  : Amin Vafaei
%  Tools   : GNU Octave or MATLAB (base product, no toolboxes needed)
%  Run     : open this file and press Run (F5), or type the file name
%            (power_plant_cooling_twin) in the Command Window.
%            Keep all .m files of this project in the same folder.
%
%  FILES
%    power_plant_cooling_twin.m  - this main script (scenarios, plots)
%    simulate_circuit.m          - runs one simulation from steady state
%    circuit_ode.m               - the model equations dy/dt = f(t,y)
%    effectiveness_crossflow.m   - eps-NTU relation of the radiator
%    estimate_UA.m               - physics-based radiator health estimate
%    ml_features.m               - inputs (features) of the ML model
%    first_sustained.m           - detects conditions that last N samples
%    report_event.m              - prints events in the summary
%
%  PURPOSE
%  Engine power plants normally cool the engines' high-temperature (HT)
%  cooling water with radiators: finned-tube coolers with fans that reject
%  the heat to the ambient air. This script models that circuit and uses
%  the model to:
%    1) compare a wax-element thermostatic valve with a PI-controlled
%       valve during engine load steps,
%    2) show how the valve adapts when the ambient temperature changes
%       (from a Nordic winter day to a hot climate),
%    3) detect radiator fouling (dust, pollen, insects on the fins) during
%       normal operation, with two methods:
%       a) PHYSICS-BASED DIGITAL TWIN: a healthy copy of the model runs
%          alongside the plant, and the radiator UA is estimated online
%          from the measured temperatures,
%       b) MACHINE LEARNING: a regression model learns from healthy
%          operating data how the valve normally behaves, and flags a
%          fault when the measurements no longer fit what it learned.
%       Both are compared with the conventional high-temperature alarm.
%
%  SYSTEM LAYOUT
%
%                   Q_eng (heat from combustion, depends on load)
%                         |
%        T_in       +-----v------+      T_e        +--------------+
%   +-------------->|   ENGINE   |---------------->| THERMOSTATIC |
%   |               | (jacket    |                 | 3-WAY VALVE  |
%   |               |  water +   |                 +--+--------+--+
%   |               |  metal)    |          bypass    |        | to radiator
%   |               +------------+          (1-phi)   |        | (phi)
%   |                                                 |  +-----v--------+
%   |   +------+        mixing point                  |  |   RADIATOR   |<== ambient air (T_amb)
%   +---| PUMP |<----------(+)<-----------------------+  |  (fans)      |==> warm air out
%       +------+            ^                            +-----+--------+
%                           |              T_rad               |
%                           +----------------------------------+
%
%  MODEL EQUATIONS (lumped, "0D" dynamic thermal model)
%    Engine node   : C_e   * dT_e/dt   = Q_eng(load) - m*cp*(T_e - T_in)
%    Radiator node : C_rad * dT_rad/dt = m_rad*cp*(T_e - T_rad) - Q_rad
%    Radiator duty : Q_rad = eps * C_min * (T_e - T_amb)
%                    (eps-NTU method, cross-flow, both fluids unmixed)
%    Mixing point  : T_in  = (1 - phi)*T_e + phi*T_rad
%    Radiator flow : m_rad = phi*m,  phi = phi_leak + (1 - phi_leak)*x
%    Valve actuator: tau_v * dx/dt = x_cmd - x     (x = valve position 0..1)
%    Controller    : wax element -> x_cmd from a fixed temperature band
%                    PI          -> x_cmd = Kp*(e + I/Ti), e = T_e - T_set
%
%  MAIN SIMPLIFICATIONS (candidates for later improvement)
%    - Constant pump flow and constant fan speed (real plants often
%      control fan speed too).
%    - Linear valve characteristic, small leakage flow when "closed".
%    - Pipe transport delays and heat losses neglected.
%    - Engine heat to HT water is a linear function of load.
%    - Time is compressed: load changes every 20 min, a "day" of ambient
%      temperature lasts 2 hours, and fouling develops over a few hours
%      instead of weeks or months. The thermal dynamics (about a minute)
%      are much faster than these changes, so the behaviour is the same.
%
%  STATE VECTOR  y = [T_e; T_rad; x; I]
%    T_e   engine (HT water) outlet temperature [degC]
%    T_rad radiator water outlet temperature    [degC]
%    x     valve position, 0 = all bypass, 1 = all to radiator [-]
%    I     PI controller integral state         [K*s]
%  ========================================================================

clear; close all; clc;

%% ------------------------------------------------------------------------
%  1. PARAMETERS
%  Representative values for one engine of about 2 MW. Replace them with
%  data from an engine or power plant product guide for a specific case.
%  ------------------------------------------------------------------------
p.cp        = 4.19;    % specific heat of cooling water            [kJ/kg/K]
p.m         = 16;      % HT circuit water flow (pump)              [kg/s]
p.Q_HT_100  = 600;     % heat to HT water at 100 % engine load     [kW]
p.Q_frac_0  = 0.20;    % fraction of Q_HT_100 at 0 % load          [-]

p.C_e       = 2800;    % heat capacity of engine node (water+metal) [kJ/K]
p.C_rad     = 500;     % heat capacity of radiator + piping water   [kJ/K]

p.m_air     = 50;      % air flow through the radiator (fans)      [kg/s]
p.cp_air    = 1.006;   % specific heat of air                      [kJ/kg/K]
p.UA_clean  = 20;      % radiator heat transfer capacity, clean    [kW/K]
%  (sized so that at 100 % load and 35 degC ambient the clean radiator can
%   lose about 30 % of its UA to fouling before the valve is fully open)

p.phi_leak  = 0.02;    % leakage to radiator when valve "closed"   [-]
p.tau_v     = 15;      % valve actuator time constant              [s]

% Temperature control
p.T_set     = 91;      % engine outlet temperature setpoint (PI)   [degC]
p.T_open    = 89;      % wax element: valve starts to open         [degC]
p.T_full    = 97;      % wax element: valve fully open             [degC]
p.Kp        = 0.08;    % PI proportional gain                      [1/K]
p.Ti        = 90;      % PI integral time                          [s]
p.valveType = 'PI';    % 'PI' or 'wax' (changed per scenario below)

% Alarm and monitoring
p.T_alarm     = 96;    % high-temperature alarm, engine outlet     [degC]
p.health_warn = 0.85;  % warn when estimated UA < 85 % of clean    [-]

%% ------------------------------------------------------------------------
%  2. SCENARIO 1 - LOAD STEPS: WAX-ELEMENT VALVE vs PI-CONTROLLED VALVE
%  Load 50 % -> 100 % at 10 min -> 30 % at 40 min. Ambient 20 degC.
%  ------------------------------------------------------------------------
in1.load    = @(t) 0.5 + 0.5*(t >= 600) - 0.7*(t >= 2400);  % [-] 0..1
in1.T_amb   = @(t) 20 + 0*t;                                % [degC]
in1.UAratio = @(t) 1 + 0*t;                                 % clean radiator
tEnd1 = 70*60;                                              % [s]

pW = p;  pW.valveType = 'wax';
pP = p;  pP.valveType = 'PI';
fprintf('Running scenario 1 ...\n');
[t1, yW, oW] = simulate_circuit(pW, in1, tEnd1);
[~,  yP, oP] = simulate_circuit(pP, in1, tEnd1);

figure('Name', 'Scenario 1 - load steps', 'Color', 'w');
subplot(3,1,1);
plot(t1/60, oP.load*100, 'k', 'LineWidth', 1.5); grid on;
ylabel('Engine load [%]'); title('Scenario 1: engine load steps');
subplot(3,1,2);
plot(t1/60, yW(:,1), 'r', t1/60, yP(:,1), 'b', 'LineWidth', 1.5); hold on;
plot([0 tEnd1/60], [p.T_set p.T_set], 'k--'); grid on;
ylabel('T_e engine outlet [\circC]');
legend('Wax-element valve', 'PI-controlled valve', 'Setpoint', 'Location', 'northeast');
subplot(3,1,3);
plot(t1/60, yW(:,3)*100, 'r', t1/60, yP(:,3)*100, 'b', 'LineWidth', 1.5); grid on;
ylabel('Valve to radiator [%]'); xlabel('Time [min]');

%% ------------------------------------------------------------------------
%  3. SCENARIO 2 - AMBIENT TEMPERATURE FROM -10 degC TO +40 degC
%  Shows the same plant from a Nordic winter day to a hot climate (time
%  compressed). Engine at 85 % load, PI valve, clean radiator.
%  Note: the HT water (about 90 degC) is much hotter than the air, so only
%  a small part of the flow needs to pass through the radiator. This is
%  typical of thermostatic mixing circuits.
%  ------------------------------------------------------------------------
in2.load    = @(t) 0.85 + 0*t;
in2.T_amb   = @(t) -10 + 50*min(max((t - 600)/3000, 0), 1); % ramp 10-60 min
in2.UAratio = @(t) 1 + 0*t;
tEnd2 = 70*60;

fprintf('Running scenario 2 ...\n');
[t2, y2, o2] = simulate_circuit(pP, in2, tEnd2);

figure('Name', 'Scenario 2 - ambient temperature', 'Color', 'w');
subplot(3,1,1);
plot(t2/60, o2.T_amb, 'k', 'LineWidth', 1.5); grid on;
ylabel('T_{amb} ambient [\circC]'); title('Scenario 2: ambient temperature rise');
subplot(3,1,2);
plot(t2/60, y2(:,1), 'b', t2/60, o2.T_in, 'c', t2/60, y2(:,2), 'g', 'LineWidth', 1.5);
grid on; ylabel('Temperature [\circC]');
legend('T_e engine outlet', 'T_{in} engine inlet', 'T_{rad} radiator outlet', 'Location', 'east');
subplot(3,1,3);
plot(t2/60, y2(:,3)*100, 'b', 'LineWidth', 1.5); grid on;
ylabel('Valve to radiator [%]'); xlabel('Time [min]');

%% ------------------------------------------------------------------------
%  4. SCENARIO 3 - RADIATOR FOULING DURING NORMAL OPERATION
%  Eight hours of operation (time compressed):
%    - engine load changes every 20 min between 50 % and 100 %,
%    - ambient temperature follows a daily cycle between 20 and 35 degC,
%    - the radiator is clean for the first 180 min; then fouling reduces
%      its UA gradually to 50 % of the clean value at 480 min.
%
%  "Plant"        : the model WITH fouling, plus sensor noise. In a real
%                   plant this would be the measured data.
%  "Digital twin" : the same model WITHOUT fouling, fed with the same
%                   inputs (load, ambient temperature). It shows how a
%                   healthy plant would behave at this moment.
%  ------------------------------------------------------------------------
loadSteps = [0.80 1.00 0.60 0.90 0.50 1.00 0.70 0.85 1.00 0.55 0.75 0.95 ...
             0.65 1.00 0.80 0.50 0.90 1.00 0.70 0.60 1.00 0.85 0.75 1.00];
in3.load    = @(t) loadSteps(min(floor(t/1200) + 1, numel(loadSteps)));
in3.T_amb   = @(t) 27.5 - 7.5*cos(2*pi*t/7200);              % 2 h "day"
in3.UAratio = @(t) 1 - 0.5*min(max((t - 180*60)/(300*60), 0), 1);
tEnd3 = 480*60;
tTrain = 170*60;            % end of the healthy training period [s]

fprintf('Running scenario 3 (plant and digital twin, takes a while) ...\n');
[t3, y3, o3] = simulate_circuit(pP, in3, tEnd3);           % plant

inTwin = in3;  inTwin.UAratio = @(t) 1 + 0*t;              % healthy twin
[~, yT, ~] = simulate_circuit(pP, inTwin, tEnd3);

% --- Add realistic sensor noise to the plant signals ---------------------
rng(1);                                          % repeatable noise
meas.T_e   = y3(:,1) + 0.2*randn(size(t3));      % temperature sensors +-0.2 K
meas.T_rad = y3(:,2) + 0.2*randn(size(t3));
meas.T_amb = o3.T_amb + 0.2*randn(size(t3));
meas.x     = y3(:,3) + 0.01*randn(size(t3));     % valve position +-1 %
meas.load  = o3.load;                            % load from engine control

% --- Causal 5-minute moving average, as it would run online -------------
N    = 300;                                      % samples (1 s each)
filt = @(s) filter(ones(N,1)/N, 1, s);
f.T_e = filt(meas.T_e);  f.T_rad = filt(meas.T_rad);
f.T_amb = filt(meas.T_amb);  f.x = filt(meas.x);  f.load = filt(meas.load);
valid = (1:numel(t3))' > N;                      % filter filled

% --- (a) PHYSICS-BASED DIGITAL TWIN --------------------------------------
UA_est = estimate_UA(p, f.T_e, f.T_rad, f.T_amb, f.x);
health = UA_est / p.UA_clean;                    % radiator health index
health(~valid) = NaN;
resid_twin = f.x - filt(yT(:,3));                % measured - twin valve
resid_twin(~valid) = NaN;

% --- (b) MACHINE LEARNING: regression on healthy data --------------------
% Training data: the healthy period only. The model learns how the valve
% opening normally depends on engine load and ambient temperature.
train = valid & (t3 <= tTrain);
X     = ml_features(f.load, f.T_amb);
w     = X(train,:) \ f.x(train);                 % least-squares fit
x_ml  = X * w;                                   % ML prediction, all data
resid_ml = f.x - x_ml;                           % measured - predicted
resid_ml(~valid) = NaN;

% Alarm limit learned from the healthy data: mean + 4 standard deviations
% of the training residual (how much "normal" behaviour varies).
r_tr   = resid_ml(train);
thr_ml = mean(r_tr) + 4*std(r_tr);
R2     = 1 - sum(r_tr.^2) / sum((f.x(train) - mean(f.x(train))).^2);

% --- When does each method raise a flag? ---------------------------------
Nsus   = 600;                                    % must last 10 min
iPhys  = first_sustained(valid & health < p.health_warn, Nsus);
iML    = first_sustained(valid & resid_ml > thr_ml, Nsus);
iSat   = find(y3(:,3) > 0.99, 1);                % valve fully open
iAlarm = find(y3(:,1) > p.T_alarm, 1);           % conventional alarm

% --- Figure 3: digital twin ----------------------------------------------
tm = t3/60;
figure('Name', 'Scenario 3a - digital twin', 'Color', 'w');
subplot(4,1,1);
plot(tm, o3.load*100, 'k', tm, o3.T_amb*2, 'Color', [0.85 0.5 0], 'LineWidth', 1.2);
grid on; ylabel('Inputs');
legend('Load [%]', 'Ambient [\circC] x 2', 'Location', 'southeast');
title('Scenario 3: radiator fouling - physics-based digital twin');
subplot(4,1,2);
plot(tm, o3.UAratio*100, 'k', 'LineWidth', 1.5); hold on;
plot(tm, health*100, 'm', 'LineWidth', 1.0);
plot([0 tm(end)], p.health_warn*[100 100], 'm--'); grid on;
ylabel('Radiator UA [%]'); ylim([30 130]);
legend('True UA (unknown in reality)', 'Estimated from measurements', ...
       'Cleaning warning limit', 'Location', 'southwest');
subplot(4,1,3);
plot(tm, meas.x*100, 'Color', [0.75 0.75 1]); hold on;
plot(tm, yT(:,3)*100, 'g', 'LineWidth', 1.2); grid on;
ylabel('Valve [%]');
legend('Measured (plant)', 'Healthy digital twin', 'Location', 'northwest');
subplot(4,1,4);
plot(tm, meas.T_e, 'Color', [1 0.7 0.7]); hold on;
plot([0 tm(end)], [p.T_alarm p.T_alarm], 'r--'); grid on;
ylabel('T_e [\circC]');
xlabel('Time [min]   (dotted lines: green = ML warning, magenta = digital twin warning, red = alarm)');
legend('Engine outlet temperature', 'High-temperature alarm', 'Location', 'northwest');

% --- Figure 4: machine learning ------------------------------------------
figure('Name', 'Scenario 3b - machine learning', 'Color', 'w');
subplot(2,1,1);
plot(tm, f.x*100, 'b', 'LineWidth', 1.2); hold on;
plot(tm, x_ml*100, 'Color', [0 0.6 0], 'LineWidth', 1.2); grid on;
yl = ylim; plot(tTrain/60*[1 1], yl, 'k--'); ylim(yl);
ylabel('Valve [%] (filtered)');
legend('Measured', 'ML prediction (healthy behaviour)', 'End of training', ...
       'Location', 'northwest');
title('Scenario 3: radiator fouling - machine-learning detector');
subplot(2,1,2);
plot(tm, resid_ml*100, 'b', 'LineWidth', 1.2); hold on;
plot([0 tm(end)], thr_ml*[100 100], 'r--'); grid on;
ylabel('Residual [%-pts]'); ylim([-5 30]);   % zoom on the early detection
xlabel('Time [min]   (dotted lines: green = ML warning, magenta = digital twin warning, red = alarm)');
legend('Measured minus ML prediction', 'Learned alarm limit (4\sigma)', ...
       'Location', 'northwest');

% --- Mark detection times on figures 3 and 4 -----------------------------
% Dotted lines: magenta = digital twin, green = ML, red = conventional alarm
marks = {iPhys, 'm:'; iML, 'g:'; iAlarm, 'r:'};
figs  = [3 3 3 3 4 4];  subs = [1 2 3 4 1 2];  nsub = [4 4 4 4 2 2];
for k = 1:numel(figs)
    figure(figs(k)); subplot(nsub(k), 1, subs(k)); hold on; yl = ylim;
    for j = 1:size(marks, 1)
        if ~isempty(marks{j,1})
            plot(tm(marks{j,1})*[1 1], yl, marks{j,2}, 'LineWidth', 1.8, ...
                 'HandleVisibility', 'off');
        end
    end
    ylim(yl);
end

%% ------------------------------------------------------------------------
%  5. SUMMARY IN THE COMMAND WINDOW
%  ------------------------------------------------------------------------
fprintf('\n===== SCENARIO 1: load steps (ambient 20 degC) =====\n');
fprintf('Steady T_e at 100 %% load: wax valve %.1f degC, PI valve %.1f degC\n', ...
        yW(t1==2399,1), yP(t1==2399,1));
fprintf('Steady T_e at  30 %% load: wax valve %.1f degC, PI valve %.1f degC\n', ...
        yW(end,1), yP(end,1));
fprintf('Peak T_e after 50->100 %% step: wax %.1f degC, PI %.1f degC\n', ...
        max(yW(t1>600 & t1<2400,1)), max(yP(t1>600 & t1<2400,1)));

fprintf('\n===== SCENARIO 2: ambient -10 -> +40 degC (85 %% load) =====\n');
fprintf('Valve opening at -10 degC ambient: %.0f %%\n', y2(t2==600,3)*100);
fprintf('Valve opening at +40 degC ambient: %.0f %%\n', y2(end,3)*100);

fprintf('\n===== SCENARIO 3: radiator fouling during operation =====\n');
fprintf('ML model trained on %d healthy samples, R^2 = %.3f, ', sum(train), R2);
fprintf('alarm limit = %.2f %%-pts\n', thr_ml*100);
report_event('ML detector flags abnormal behaviour', iML, t3, o3);
report_event(sprintf('Digital twin cleaning warning (UA < %.0f %%)', ...
             p.health_warn*100), iPhys, t3, o3);
report_event('Valve fully open (no control margin left)', iSat, t3, o3);
report_event('Conventional high-temperature alarm', iAlarm, t3, o3);
if ~isempty(iAlarm)
    if ~isempty(iML)
        fprintf('-> ML detector warned %.0f min before the alarm.\n', (t3(iAlarm) - t3(iML))/60);
    end
    if ~isempty(iPhys)
        fprintf('-> Digital twin warned %.0f min before the alarm.\n', (t3(iAlarm) - t3(iPhys))/60);
    end
end
