function [t, y, out] = simulate_circuit(p, in, tEnd)
% SIMULATE_CIRCUIT  Run the cooling circuit model, starting from steady state.
%   p    : parameter struct
%   in   : struct of input functions of time: in.load, in.T_amb, in.UAratio
%   tEnd : simulation end time [s]
%   Returns time vector t (1 s steps), state matrix y and struct "out" with
%   other signals (engine inlet temperature, heat flows, inputs).

    opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-6, 'MaxStep', 2);

    % 1) Initial steady state: hold the inputs at their t = 0 values and
    %    let the model settle for 2 hours.
    in0.load    = @(t) in.load(0);
    in0.T_amb   = @(t) in.T_amb(0);
    in0.UAratio = @(t) in.UAratio(0);
    [~, ys] = ode45(@(t, y) circuit_ode(t, y, p, in0), [0 7200], [90; 50; 0.2; 0], opts);
    y0 = ys(end, :)';

    % 2) Simulate the scenario, with output every second
    t = (0:1:tEnd)';
    [t, y] = ode45(@(t, y) circuit_ode(t, y, p, in), t, y0, opts);

    % 3) Re-compute algebraic signals for plotting
    n = numel(t);
    out.T_in = zeros(n,1); out.Q_eng = zeros(n,1); out.Q_rad = zeros(n,1);
    out.load = zeros(n,1); out.T_amb = zeros(n,1); out.UAratio = zeros(n,1);
    for k = 1:n
        [~, a] = circuit_ode(t(k), y(k,:)', p, in);
        out.T_in(k)  = a.T_in;   out.Q_eng(k)   = a.Q_eng;
        out.Q_rad(k) = a.Q_rad;  out.load(k)    = a.load;
        out.T_amb(k) = a.T_amb;  out.UAratio(k) = a.UAratio;
    end
end
