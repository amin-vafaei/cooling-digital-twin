function eps = effectiveness_crossflow(NTU, C_r)
% EFFECTIVENESS_CROSSFLOW  eps-NTU relation of a cross-flow heat exchanger
% with both fluids unmixed (typical of a finned-tube radiator).
% Standard approximation found in heat transfer textbooks (e.g. Incropera).
%   NTU = UA / C_min,  C_r = C_min / C_max
    if C_r < 1e-9
        eps = 1 - exp(-NTU);
    else
        eps = 1 - exp((NTU.^0.22 ./ C_r) .* (exp(-C_r .* NTU.^0.78) - 1));
    end
end
