function timing_ms = trace_timing(readoutTE_ms)
%TRACE_TIMING Rows are RT, preparation eTE, PPD, and readout TE in ms.
arguments
    readoutTE_ms (1,:) double {mustBeFinite, mustBePositive}
end

% ndgrid is flattened column-wise, so PPD varies fastest.
[ppd, ete, rt] = ndgrid([50 100 200 500 800 1000], ...
    [0.44 100 200 300 400], [100 2000 10000]);
preparation = [15000, rt(:).'; 0, ete(:).'; 0, ppd(:).'];
frames = size(preparation, 2);
timing_ms = [repmat(preparation, 1, numel(readoutTE_ms)); repelem(readoutTE_ms, frames)];
end
