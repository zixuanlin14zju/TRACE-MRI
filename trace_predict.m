function signal = trace_predict(parameters, timing_ms, csfT1_ms, csfT2_ms)
%TRACE_PREDICT Predict TRACE signals for one voxel.
% Parameters are [fCSF, keq in s^-1, tissue T1 in ms, tissue T2 in ms, M0].
fraction = parameters(1);
keq = parameters(2) / 1000;
if ~isfinite(fraction) || fraction <= 0 || fraction >= 1
    error('TRACE:Fraction', 'The CSF fraction must be between zero and one.');
end

r1 = [1/csfT1_ms; 1/parameters(3)];
r2 = [1/csfT2_ms; 1/parameters(4)];
m0 = parameters(5) * [fraction; 1-fraction];
kin = keq / fraction;
kout = keq / (1-fraction);
exchange = [-kin, kout; kin, -kout];
longitudinal = exchange - diag(r1);
transverse = exchange - diag(r2);
offset = longitudinal \ (m0 .* r1);

% Reuse the matrix exponential for repeated durations within one prediction.
n = size(timing_ms, 2);
[longTimes, ~, longOrder] = unique([timing_ms(1,:), timing_ms(3,:)]);
[transTimes, ~, transOrder] = unique([timing_ms(2,:), timing_ms(4,:)]);
longStep = zeros(2, 2, numel(longTimes));
transStep = zeros(2, 2, numel(transTimes));
for i = 1:numel(longTimes)
    longStep(:,:,i) = expm(longitudinal * longTimes(i));
end
for i = 1:numel(transTimes)
    transStep(:,:,i) = expm(transverse * transTimes(i));
end

identity = eye(2);
signal = zeros(1, n);
for i = 1:n
    state = (longStep(:,:,longOrder(i)) - identity) * offset;
    state = transStep(:,:,transOrder(i)) * state;
    delay = longStep(:,:,longOrder(n+i));
    state = delay * state + (delay - identity) * offset;
    state = transStep(:,:,transOrder(n+i)) * state;
    signal(i) = sum(state);
end
end
