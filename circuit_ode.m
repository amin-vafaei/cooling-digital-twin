function [dydt, a] = circuit_ode(t, y, p, in)
% CIRCUIT_ODE  Model equations of the radiator-cooled HT circuit: dy/dt = f(t, y).
%   y  = [T_e; T_rad; x; I]   (see the main script for definitions)
%   p  = parameter struct, in = struct of input functions of time
%   Also returns struct "a" with intermediate (algebraic) values for plotting.

    % --- unpack states ---------------------------------------------------
    T_e   = y(1);           % engine outlet temperature      [degC]
    T_rad = y(2);           % radiator water outlet temp.    [degC]
    x     = y(3);           % valve position (0..1)          [-]
    I     = y(4);           % PI controller integral state   [K*s]

    % --- inputs at time t ------------------------------------------------
    load  = in.load(t);                       % engine load (0..1)    [-]
    T_amb = in.T_amb(t);                      % ambient air temp.     [degC]
    UA    = p.UA_clean * in.UAratio(t);       % radiator UA (fouling) [kW/K]

    % --- engine heat to HT water (simple linear load dependence) ---------
    Q_eng = p.Q_HT_100 * (p.Q_frac_0 + (1 - p.Q_frac_0) * load);    % [kW]

    % --- valve: share of the water flow sent to the radiator ------------
    xs    = min(max(x, 0), 1);
    phi   = p.phi_leak + (1 - p.phi_leak) * xs;
    m_rad = phi * p.m;                                            % [kg/s]

    % --- radiator duty by eps-NTU method (cross-flow, both unmixed) -----
    C_w   = m_rad * p.cp;               % water heat capacity rate   [kW/K]
    C_air = p.m_air * p.cp_air;         % air heat capacity rate     [kW/K]
    C_min = min(C_w, C_air);
    C_r   = C_min / max(C_w, C_air);
    eps   = effectiveness_crossflow(UA / C_min, C_r);
    Q_rad = eps * C_min * (T_e - T_amb);                          % [kW]

    % --- mixing point before the pump ------------------------------------
    T_in = (1 - phi) * T_e + phi * T_rad;

    % --- temperature controller -> valve command -------------------------
    e = T_e - p.T_set;                       % control error [K]
    switch p.valveType
        case 'wax'      % wax element: opening is a fixed function of temperature
            x_cmd_raw = (T_e - p.T_open) / (p.T_full - p.T_open);
            dI = 0;
        case 'PI'       % electronic PI controller with anti-windup
            x_cmd_raw = p.Kp * (e + I / p.Ti);
            if (x_cmd_raw >= 1 && e > 0) || (x_cmd_raw <= 0 && e < 0)
                dI = 0;                       % valve saturated: stop integrating
            else
                dI = e;
            end
        otherwise
            error('Unknown valveType "%s"', p.valveType);
    end
    x_cmd = min(max(x_cmd_raw, 0), 1);

    % --- differential equations (energy balances + valve actuator) ------
    dT_e   = (Q_eng - p.m * p.cp * (T_e - T_in)) / p.C_e;
    dT_rad = (m_rad * p.cp * (T_e - T_rad) - Q_rad) / p.C_rad;
    dx     = (x_cmd - x) / p.tau_v;

    dydt = [dT_e; dT_rad; dx; dI];

    % --- intermediate values ---------------------------------------------
    a = struct('T_in', T_in, 'Q_eng', Q_eng, 'Q_rad', Q_rad, 'load', load, ...
               'T_amb', T_amb, 'UAratio', in.UAratio(t));
end
