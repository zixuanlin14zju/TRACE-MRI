function summary = trace_roi_statistics(fitDir, roiFile, cpFile, csvFile, options)
%TRACE_ROI_STATISTICS Summarize a four-label ROI or a legacy ROI/CP pair.
arguments
    fitDir (1,1) string
    roiFile (1,1) string
    cpFile (1,1) string = ""
    csvFile (1,1) string = ""
    options.FitMaskFile (1,1) string = ""
end
if csvFile == ""
    csvFile = fullfile(fitDir, 'roi_statistics.csv');
end

pcFile = fullfile(fitDir, 'pc.nii');
pcInfo = niftiinfo(pcFile);
pc = double(niftiread(pcInfo));
expectedSize = size(pc);
if options.FitMaskFile == ""
    ptFile = fullfile(fitDir, 'pt.nii');
    if ~isfile(ptFile)
        error('TRACE:MissingFitMask', 'Provide FitMaskFile to compute mean fCSF when pt.nii is unavailable.');
    end
    pt = load_matched(ptFile, pcInfo, expectedSize);
    % TRACE writes complementary fractions in the fit mask and zeros outside it.
    fitMask = pc > 0 | pt > 0;
else
    fitMask = load_matched(options.FitMaskFile, pcInfo, expectedSize);
end
if ~all(ismember(fitMask(:), [0 1])) || ~any(fitMask(:))
    error('TRACE:StatsFitMask', 'The fitting mask must be binary and nonempty.');
end

exchangeFiles = fullfile(fitDir, ["keq.nii", "kin.nii", "kout.nii"]);
if ~any(isfile(exchangeFiles))
    exchangeFiles = fullfile(fitDir, ["keq_s_final_good.nii", ...
        "ki_s_final_good_fcsf.nii", "ko_s_final_good_fcsf.nii"]);
end
if ~all(isfile(exchangeFiles))
    error('TRACE:MissingExchangeMaps', 'Provide a complete set of exchange maps in %s.', fitDir);
end
keq = load_matched(exchangeFiles(1), pcInfo, expectedSize);
kin = load_matched(exchangeFiles(2), pcInfo, expectedSize);
kout = load_matched(exchangeFiles(3), pcInfo, expectedSize);
roi = load_matched(roiFile, pcInfo, expectedSize);

lowCsf = pc > 0 & pc < 0.1;
high = pc >= 0.1;
if cpFile == ""
    if any(~ismember(roi(:), 0:4))
        error('TRACE:RoiLabels', 'Use labels 0 to 4 for a combined ROI.');
    end
    regionMasks = {roi == 1, roi == 2, roi == 3, roi == 4 & lowCsf};
else
    cp = load_matched(cpFile, pcInfo, expectedSize);
    if any(~ismember(roi(:), 0:3)) || any(~ismember(cp(:), 0:1))
        error('TRACE:RoiLabels', 'Use ROI labels 0 to 3 and a separate binary CP mask.');
    end
    lv = high & (roi == 1 | (roi == 2 & cp == 0));
    regionMasks = {lv, cp == 1, high & roi == 3, lowCsf};
end
regionNames = ["LV", "CP", "SAS", "parenchyma"];
maps = {keq, kin, kout};
names = ["keq", "kin", "kout"];

columnCount = numel(maps) * numel(regionNames) + 1;
values = nan(1, columnCount);
columns = strings(1, columnCount);
column = 0;
for metric = 1:numel(maps)
    map = maps{metric};
    for region = 1:numel(regionMasks)
        column = column + 1;
        values(column) = legacy_trimmed_mean(map(regionMasks{region}));
        columns(column) = names(metric) + "_" + regionNames(region) + "_s_inv";
    end
end

values(end) = mean(pc(fitMask == 1));
columns(end) = "fCSF_mean_in_mask";
summary = array2table(values, 'VariableNames', cellstr(columns));
writetable(summary, csvFile);
end

function values = load_matched(file, reference, expectedSize)
info = niftiinfo(file);
values = double(niftiread(info));
% A trailing singleton slice may be encoded as a 2-D or a 3-D NIfTI.
if ~isequal(size(values), expectedSize) || ...
        max(abs(info.Transform.T - reference.Transform.T), [], 'all') > 1e-4
    error('TRACE:RoiGeometry', 'Map, mask, or ROI does not match the fitting grid: %s', file);
end
end

function value = legacy_trimmed_mean(values)
values = values(isfinite(values));
trimCount = floor(0.1 * numel(values));
if trimCount > 0
    [~, high] = maxk(values, trimCount);
    [~, low] = mink(values, trimCount);
    values([high; low]) = [];
end
value = mean(values, 'all');
end
