function idx = first_sustained(cond, N)
% FIRST_SUSTAINED  Index of the first sample where "cond" has been true for
% N consecutive samples (avoids false alarms from short spikes).
% Returns [] if this never happens.
    idx = [];
    count = 0;
    for k = 1:numel(cond)
        if cond(k), count = count + 1; else, count = 0; end
        if count >= N, idx = k; return; end
    end
end
