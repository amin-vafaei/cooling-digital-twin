function report_event(name, idx, t, o)
% REPORT_EVENT  Print when an event happened and the true UA at that time.
    if isempty(idx)
        fprintf('%-46s: not reached\n', name);
    else
        fprintf('%-46s: t = %5.1f min (true UA = %3.0f %% of clean)\n', ...
                name, t(idx)/60, o.UAratio(idx)*100);
    end
end
