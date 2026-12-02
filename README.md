# TRACE MRI

T1/T2 Relaxation-Assisted CSF–Tissue Exchange imaging (TRACE) estimates water exchange between cerebrospinal fluid (CSF) and tissue. This repository contains the Siemens single-slice MATLAB fitting workflow and region-of-interest (ROI) statistics.

## Requirements

- MATLAB R2024b, the version used for the original analysis.
- Image Processing Toolbox for NIfTI I/O and Optimization Toolbox for `lsqcurvefit`.
- Parallel Computing Toolbox only when `UseParallel=true`. The default is serial execution.

The repository uses MATLAB's built-in NIfTI functions. Add the repository directory to the MATLAB path or open it as the current folder.

## Run the de-identified example

`examples/example_data.nii.gz` contains both readouts of the same slice in a single 96 × 96 × 1 × 182 NIfTI. Frames 1–91 are from the 17-ms readout, and frames 92–182 are from the 60-ms readout. Each block starts with one reference frame and contains 90 prepared contrasts.

`examples/timing.csv` lists the frame index in the combined NIfTI (`measurement_1_based`), the index within each readout (`frame_in_readout_1_based`), and the RT, eTE, PPD, and readout TE in milliseconds. The reference frame has `frame_in_readout_1_based = 1` in each readout.

Run the bundled measured example from MATLAB after adding the repository directory to the MATLAB path.

```matlab
summary = run_trace_example;
```

The main function fits all 3,381 voxels in the bundled single-slice fitting mask. It saves the nine fitting maps and the ROI summary under `outputs/examples` in the current working directory. Pass an output directory as the first argument to change that location. Set `UseParallel=true` to use Parallel Computing Toolbox.

Intensities are preserved within the fitting mask and are zero outside it. The CSV supplies the per-frame timings for inspection, and the fitter generates this design through `trace_timing.m`.

`ROI.nii.gz` is a single segmentation on the same de-identified voxel grid as the readouts. Its labels are 0 for background, 1 for the lateral ventricles (LV), 2 for the choroid plexus (CP), 3 for the subarachnoid space (SAS), and 4 for brain parenchyma. For this example, the labels were assigned once using the original ROI and CP masks, the fitting mask, and the reference fit's 10% CSF fraction cutoff. `ROI_labels.txt` contains the ITK-SNAP colors, and `ROI_preview.png` shows the four regions. The ROI summary is written to `outputs/examples/roi_statistics.csv`.

## Model and outputs

| Files | Contents |
| --- | --- |
| `pc.nii`, `pt.nii` | Fitted CSF and tissue fractions |
| `resi.nii` | Signal-normalized residual RMSE from the second stage |
| `t1t.nii`, `t2t.nii` | Tissue T1 and T2 from the second stage |
| `M0.nii` | Equilibrium magnetization scale from the first stage |
| `keq.nii` | Equilibrium exchange coefficient after quality control |
| `kin.nii`, `kout.nii` | CSF-to-tissue and tissue-to-CSF exchange rates after quality control and the fraction-bound adjustment |

Exchange quality control keeps fits with normalized RMSE in (0, 0.4], excludes upper-bound exchange fits, and applies the stability and relative-uncertainty criteria. Excluded voxels are set to NaN in the exchange maps. In the directional maps, voxels at either fitted fCSF bound (0.001 or 0.999, with tolerance 1e-7) are set to NaN.

`trace_roi_statistics` writes `roi_statistics.csv` with one row and 13 columns per scan. The table contains `keq`, `kin`, and `kout` for LV, CP, SAS, and brain parenchyma, plus mean fCSF within the fitting mask (`fCSF_mean_in_mask`). The example passes its fitting mask explicitly. When calling the statistics function separately, pass `FitMaskFile` or let the function recover the fitting mask from `pc.nii` and `pt.nii`.

In combined-ROI mode, LV, CP, and SAS are read from their fixed labels. Each exchange summary omits NaN/Inf values and removes `floor(0.1*n)` values from each tail.

## MATLAB files

| File | Purpose |
| --- | --- |
| `run_trace_example.m` | Runs the complete workflow on the bundled measured example. |
| `trace_fit.m` | Loads the NIfTIs and fitting mask, performs two-stage voxel fitting and exchange quality control, and saves the nine fitting maps. |
| `trace_timing.m` | Builds the 182-frame timing matrix in acquisition order. |
| `trace_predict.m` | Computes the signal from the two-compartment exchange model. |
| `trace_roi_statistics.m` | Summarizes the fitted exchange maps by ROI and writes a CSV. |
