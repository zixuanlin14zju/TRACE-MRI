function [summary, fit] = run_trace_example(outputDir, options)
%RUN_TRACE_EXAMPLE Fit the complete bundled slice and write its ROI summary.
arguments
    outputDir (1,1) string = fullfile(pwd, 'outputs', 'examples')
    options.UseParallel (1,1) logical = false
end

exampleDir = fullfile(fileparts(mfilename('fullpath')), 'examples');
readouts = fullfile(exampleDir, 'example_data.nii.gz');
maskFile = fullfile(exampleDir, 'fit_mask.nii.gz');

fit = trace_fit(readouts, [17 60], maskFile, outputDir, UseParallel=options.UseParallel);
summary = trace_roi_statistics(outputDir, fullfile(exampleDir, 'ROI.nii.gz'), FitMaskFile=maskFile);
end
