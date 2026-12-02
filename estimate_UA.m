function UA = estimate_UA(p, T_e, T_rad, T_amb, x)
% ESTIMATE_UA  Estimate the radiator UA from measured signals
% (physics-based health monitoring):
%   1) water flow through the radiator from valve position
%   2) radiator duty from the water-side energy balance
%   3) effectiveness = duty / maximum possible duty
%   4) find the NTU that gives this effectiveness (bisection, because the
%      cross-flow relation cannot be inverted by hand), then UA = NTU*C_min
% Valid near steady state, so the signals should be filtered beforehand.

    UA = nan(size(T_e));
    C_air = p.m_air * p.cp_air;
    for k = 1:numel(T_e)
        phi   = p.phi_leak + (1 - p.phi_leak) * min(max(x(k), 0), 1);
        C_w   = phi * p.m * p.cp;
        C_min = min(C_w, C_air);
        C_r   = C_min / max(C_w, C_air);

        Q   = C_w * (T_e(k) - T_rad(k));                 % radiator duty [kW]
        eps = Q / (C_min * (T_e(k) - T_amb(k)));         % effectiveness [-]

        lo = 1e-4;  hi = 10;                             % NTU search range
        if ~(eps > effectiveness_crossflow(lo, C_r) && ...
             eps < effectiveness_crossflow(hi, C_r))
            continue;                                    % outside valid range
        end
        for it = 1:40                                    % bisection on NTU
            mid = 0.5 * (lo + hi);
            if effectiveness_crossflow(mid, C_r) < eps, lo = mid; else, hi = mid; end
        end
        UA(k) = 0.5 * (lo + hi) * C_min;
    end
end
