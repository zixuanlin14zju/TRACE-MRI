function fit = trace_fit(readoutFiles, readoutTE_ms, maskFile, outputDir, config)
%TRACE_FIT Fit both TRACE readouts with the supplied two-stage estimator.
% Supply one concatenated 4-D NIfTI or two 4-D NIfTIs in ascending TE order.
arguments
    readoutFiles (1,:) string
    readoutTE_ms (1,2) double {mustBeFinite, mustBePositive}
    maskFile (1,1) string
    outputDir (1,1) string
    config.CsfT1_ms (1,1) double {mustBeFinite, mustBePositive} = 4400
    config.CsfT2_ms (1,1) double {mustBeFinite, mustBePositive} = 2100
    config.Seed (1,1) double {mustBeInteger, mustBeNonnegative} = 1
    config.UseParallel (1,1) logical = false
end

if ~ismember(numel(readoutFiles), [1 2])
    error('TRACE:ReadoutCount', 'Provide one concatenated NIfTI or two separate readout NIfTIs.');
end
if readoutTE_ms(1) >= readoutTE_ms(2) || ...
        (numel(readoutFiles) == 2 && readoutFiles(1) == readoutFiles(2))
    error('TRACE:ReadoutOrder', 'Provide two distinct readouts in ascending TE order.');
end
if ~all(isfile(readoutFiles)) || ~isfile(maskFile)
    error('TRACE:MissingInput', 'The input NIfTI file(s) and fitting mask must exist.');
end
workers = 0;
if config.UseParallel
    if ~license('test', 'Distrib_Computing_Toolbox')
        error('TRACE:ParallelToolbox', 'UseParallel requires Parallel Computing Toolbox.');
    end
    pool = gcp;
    workers = pool.NumWorkers;
end

[mask, maskInfo] = read_nifti(maskFile);
[nx, ny, nz] = size(mask);
if nz ~= 1 || any(~ismember(mask(:), [0, 1])) || ~any(mask(:))
    error('TRACE:Mask', 'The fitting mask must be binary, nonempty, and single-slice.');
end
Idx = find(mask == 1);
x = trace_timing(readoutTE_ms);
framesPerTE = size(x, 2) / 2;
if numel(readoutFiles) == 1
    signals = load_readout(readoutFiles, maskInfo, [nx, ny], Idx, size(x, 2));
    y1 = signals(:, 1:framesPerTE);
    y2 = signals(:, framesPerTE+1:end);
else
    y1 = load_readout(readoutFiles(1), maskInfo, [nx, ny], Idx, framesPerTE);
    y2 = load_readout(readoutFiles(2), maskInfo, [nx, ny], Idx, framesPerTE);
end
readoutM0 = y1(:,1);
if ~isfolder(outputDir)
    mkdir(outputDir);
end

Ninit = 30;
keq_init = logspace(log10(0.001/1000), log10(0.25/1000), Ninit);
PC_init = linspace(0.001, 0.999, Ninit);
R1T_init = 1 ./ linspace(2000, 700, Ninit);
R2T_init = 1 ./ linspace(100, 35, Ninit);
R1C_fixed = 1 / config.CsfT1_ms;
R2C_fixed = 1 / config.CsfT2_ms;

% Stage 1: estimate fraction, tissue relaxation, and M0 without exchange.
lb = [PC_init(1);  R1T_init(1);  R2T_init(1);   100];
ub = [PC_init(end);R1T_init(end);R2T_init(end); 4000];  % last one is M0 range

y1(~isfinite(y1)) = 0;
y2(~isfinite(y2)) = 0;
M0_acq = readoutM0;

pc = zeros(1, numel(Idx));
M0 = zeros(1, numel(Idx));

options = optimoptions('lsqcurvefit', 'Display', 'none');

startStream = RandStream('mt19937ar', 'Seed', config.Seed);
stage1Seeds = randi(startStream, 2^31-1, 1, numel(Idx));
parfor (i = 1:numel(Idx), workers)
    stream = RandStream('mt19937ar', 'Seed', stage1Seeds(i));
    random_init = [PC_init(randperm(stream, Ninit)); ...
                   R1T_init(randperm(stream, Ninit)); ...
                   R2T_init(randperm(stream, Ninit))];

    residRMS = inf(Ninit, 1);
    fitParams = nan(4, Ninit);

    y = [y1(i,:), y2(i,:)];
    y_scale = sqrt(mean(y.^2));
    M0_init = M0_acq(i,1);

    for k = 1:Ninit
        x0 = [random_init(:,k); M0_init];
        modelfun = @(para, xdata) signal_without_exchange(para, xdata, R1C_fixed, R2C_fixed);
        try
            [para_fit,~,residual] = lsqcurvefit(modelfun, x0, x, y, lb, ub, options);
            if y_scale > 0
                residRMS(k) = sqrt(mean(residual.^2)) / y_scale;
            else
                residRMS(k) = inf;
            end
            fitParams(:,k) = para_fit;
        catch
            % keep inf/nan
        end
    end

    [minresi, idx_best] = min(residRMS);
    if ~isfinite(minresi) || any(~isfinite(fitParams(:, idx_best)))
        continue;
    end

    pc(i) = fitParams(1, idx_best);
    M0(i) = fitParams(4, idx_best);
end

pc_map = zeros([nx ny nz]);
pt_map = zeros([nx ny nz]);
M0_map = zeros([nx ny nz]);
pc_map(Idx) = pc;
pt_map(Idx) = 1 - pc;
M0_map(Idx) = M0;

% Stage 2: estimate exchange while keeping the stage 1 fraction and M0 fixed.
Idxpc = find(pc_map > 0.0);

y1 = y1(pc > 0, :);
y2 = y2(pc > 0, :);
lb = [keq_init(1); R1T_init(1); R2T_init(1)];
ub = [keq_init(end); R1T_init(end); R2T_init(end)];
nVoxel = numel(Idxpc);
nStart = max(10, round(Ninit / 3));

% output vectors
keq     = zeros(1, nVoxel);
r1t_pr  = zeros(1, nVoxel);
r2t_pr  = zeros(1, nVoxel);
resi_pr = zeros(1, nVoxel);

keq_unc_rel = inf(1, nVoxel);
at_upper_bound = false(1, nVoxel);
stable_multistart = false(1, nVoxel);

pc_map_idxpc = pc_map(Idxpc);
M0_map_idxpc = M0_map(Idxpc);

bound_tol = 1e-3 * (ub(1) - lb(1));

stage2Seeds = randi(startStream, 2^31-1, 1, nVoxel);
parfor (i = 1:nVoxel, workers)
    stream = RandStream('mt19937ar', 'Seed', stage2Seeds(i));
    random_init = [keq_init(randi(stream, Ninit, 1, nStart)); ...
                   R1T_init(randi(stream, Ninit, 1, nStart)); ...
                   R2T_init(randi(stream, Ninit, 1, nStart))];

    residRMS = inf(nStart, 1);
    fitParams = nan(3, nStart);
    residual_store = cell(nStart, 1);
    J_store = cell(nStart, 1);

    y = [y1(i,:), y2(i,:)];
    y_scale = sqrt(mean(y.^2));
    est_PC = pc_map_idxpc(i);
    est_M0 = M0_map_idxpc(i);

    modelfun = @(para, xdata) trace_predict([est_PC, para(1)*1000, 1/para(2), 1/para(3), est_M0], ...
        xdata, config.CsfT1_ms, config.CsfT2_ms);
    for k = 1:nStart
        x0 = random_init(:,k);
        try
            [para_fit,~,residual,~,~,~,J] = lsqcurvefit(modelfun, x0, x, y, lb, ub, options);
            if y_scale > 0
                residRMS(k) = sqrt(mean(residual.^2)) / y_scale;
            else
                residRMS(k) = inf;
            end
            fitParams(:,k) = para_fit;
            residual_store{k} = residual;
            J_store{k} = J;
        catch
            % keep defaults
        end
    end

    % multi-start consistency
    valid_ms = isfinite(residRMS) & all(isfinite(fitParams), 1)';
    if any(valid_ms)
        resid_valid = residRMS(valid_ms);
        params_valid = fitParams(:, valid_ms);

        [~, order_ms] = sort(resid_valid, 'ascend');
        nTop = min(3, numel(order_ms));
        top_idx = order_ms(1:nTop);
        keq_top = params_valid(1, top_idx);

        mean_keq = abs(mean(keq_top));
        stable_multistart(i) = mean_keq > 0 && std(keq_top) / mean_keq < 0.2;
    end

    % choose best fit
    [minresi, idx_best] = min(residRMS);
    if ~isfinite(minresi) || any(~isfinite(fitParams(:, idx_best)))
        continue;
    end

    best_para = fitParams(:, idx_best);
    residual_best = residual_store{idx_best};
    Jbest = J_store{idx_best};

    keq(i)    = best_para(1);
    r1t_pr(i) = best_para(2);
    r2t_pr(i) = best_para(3);
    resi_pr(i)= minresi;

    at_upper_bound(i) = abs(best_para(1) - ub(1)) < bound_tol;

    % Estimate the relative uncertainty of the fitted exchange coefficient.
    if ~isempty(Jbest) && ~isempty(residual_best)
        JTJ = full(Jbest' * Jbest);
        if rcond(JTJ) > 1e-12
            sigma2 = mean((residual_best / y_scale).^2);
            covariance = sigma2 * pinv(JTJ);
            variance_keq = covariance(1,1);
            if isfinite(variance_keq) && variance_keq >= 0 && abs(best_para(1)) > 0
                keq_unc_rel(i) = sqrt(variance_keq) / abs(best_para(1));
            end
        end
    end
end

% Construct the maps and apply exchange QC.
keq_map = zeros([nx ny nz]);
t1t_prmap = zeros([nx ny nz]);
t2t_prmap = zeros([nx ny nz]);
resi_prmap = zeros([nx ny nz]);
keq_map(Idxpc) = keq .* 1000;
t1t_prmap(Idxpc) = 1 ./ r1t_pr;
t2t_prmap(Idxpc) = 1 ./ r2t_pr;
resi_prmap(Idxpc) = resi_pr;

ki_map = zeros([nx ny nz]);
ko_map = zeros([nx ny nz]);
valid_pc = pc_map > 0;
valid_pt = pt_map > 0;
ki_map(valid_pc) = keq_map(valid_pc) ./ pc_map(valid_pc);
ko_map(valid_pt) = keq_map(valid_pt) ./ pt_map(valid_pt);

final_good_mask = false([nx ny nz]);
final_good_mask(Idxpc) = resi_pr > 0 & resi_pr <= 0.4 & ~at_upper_bound & ...
    stable_multistart & isfinite(keq_unc_rel) & keq_unc_rel < 0.5 & keq > 0;

keq_map_final = keq_map;
keq_map_final(~final_good_mask) = NaN;
ki_map_final = ki_map;
ki_map_final(~final_good_mask) = NaN;
ko_map_final = ko_map;
ko_map_final(~final_good_mask) = NaN;

% Exclude voxels at either fitted fCSF bound from the directional maps.
fraction_at_bound = abs(pc_map - 0.001) <= 1e-7 | abs(pc_map - 0.999) <= 1e-7;
ki_map_final(fraction_at_bound) = NaN;
ko_map_final(fraction_at_bound) = NaN;

write_map(pc_map, maskInfo, fullfile(outputDir, 'pc.nii'));
write_map(pt_map, maskInfo, fullfile(outputDir, 'pt.nii'));
write_map(resi_prmap, maskInfo, fullfile(outputDir, 'resi.nii'));
write_map(t1t_prmap, maskInfo, fullfile(outputDir, 't1t.nii'));
write_map(t2t_prmap, maskInfo, fullfile(outputDir, 't2t.nii'));
write_map(M0_map, maskInfo, fullfile(outputDir, 'M0.nii'));
write_map(keq_map_final, maskInfo, fullfile(outputDir, 'keq.nii'));
write_map(ki_map_final, maskInfo, fullfile(outputDir, 'kin.nii'));
write_map(ko_map_final, maskInfo, fullfile(outputDir, 'kout.nii'));

fit = struct('fCSF', pc_map, 'keq_s', keq_map, 'kin_s', ki_map, ...
    'kout_s', ko_map, 'qcMask', final_good_mask);
if ~any(keq_map(:) > 0)
    warning('TRACE:NoSuccessfulFits', 'No masked voxel yielded a successful exchange fit.');
end
end

function signals = load_readout(file, maskInfo, inplaneSize, indices, frameCount)
[volume, info] = read_nifti(file);
if ~isequal(size(volume), [inplaneSize, 1, frameCount])
    error('TRACE:ReadoutShape', 'Expected an in-plane by 1 by %d NIfTI at %s.', frameCount, file);
end
if max(abs(info.Transform.T - maskInfo.Transform.T), [], 'all') > 1e-4
    error('TRACE:ReadoutGeometry', 'Readout and mask must share the same NIfTI affine.');
end
samples = reshape(volume, [], frameCount);
signals = double(samples(indices, :));
end

function [volume, info] = read_nifti(file)
info = niftiinfo(file);
volume = niftiread(info);
end

function write_map(values, info, file)
info.ImageSize = [size(values,1), size(values,2), size(values,3)];
info.PixelDimensions = [info.PixelDimensions, 1];
info.PixelDimensions = info.PixelDimensions(1:3);
info.Datatype = 'double';
info.BitsPerPixel = 64;
info.MultiplicativeScaling = 1;
info.AdditiveOffset = 0;
info.Description = '';
niftiwrite(double(values), file, info);
end

function M_signals = signal_without_exchange(para, T, R1C_fixed, R2C_fixed)
    PC = para(1,:);
    R1T = para(2,:);
    R2T = para(3,:);
    M0 = para(4,:);

    R1C = R1C_fixed;
    R2C = R2C_fixed;

    TI = T(1,:);
    TE = T(2,:);
    PLD = T(3,:);
    TE_ro = T(4,:);

    M_signals = (M0 .* PC .* (1 - exp(-TI .* R1C)) .* exp(-TE .* R2C) .* exp(-PLD .* R1C) + ...
                 M0 .* PC .* (1 - exp(-PLD .* R1C))) .* exp(-TE_ro .* R2C) + ...
                (M0 .* (1 - PC) .* (1 - exp(-TI .* R1T)) .* exp(-TE .* R2T) .* exp(-PLD .* R1T) + ...
                 M0 .* (1 - PC) .* (1 - exp(-PLD .* R1T))) .* exp(-TE_ro .* R2T);
end
