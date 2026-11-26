# Module 1 — BOLD extraction

DataLad module for extracting regional BOLD time series from
OpenNeuro AOMIC-PIOP1 (ds002785), version 2.0.0.

The pipeline uses fMRIPrep derivatives, nuisance-confound
regression, and six regions of the extended Multiple Demand
Network (eMDN).

## Main entry point

    bash code/participant_job_openneuro sub-0001

The wrapper requires OPENNEURO_DS, MATLAB_CMD and SPM12_PATH.

## Outputs

- 480 × 6 BOLD time-series CSV
- MATLAB MAT file
- ROI metadata JSON
- Input provenance manifest

The recommended execution method is the orchestration script
in the parent superdataset.

## Reproducing and validating results

The recommended execution method is the parent superdataset's `code/reproduce_openneuro.sh` orchestration script. Each participant's extraction is recorded using `datalad run`.

### Replaying a recorded execution

Identify the execution commit using:

`git log --oneline --grep='Reproduce OpenNeuro BOLD: sub-0001'`

Replay the corresponding computation on a separate verification branch:

`datalad rerun --branch verify-bold-rerun <BOLD_RUN_COMMIT>`

Replace `<BOLD_RUN_COMMIT>` with the actual execution commit identifier. Run the replay from a compatible history with a clean working tree. The required OpenNeuro inputs, MATLAB and SPM12 must be accessible.

### Numerical validation

From the parent superdataset, with `MATLAB_CMD` configured:

```bash
"$MATLAB_CMD" -batch "R=load('reference/bolds/sub-0001.mat'); T=load('bolds/results/bold_signals/sub-0001_emdn_bold_signals_mni.mat'); assert(isequal(size(R.roi_ts_all),size(T.roi_ts_all))); fprintf('Maximum BOLD difference: %.16g\n',max(abs(R.roi_ts_all(:)-T.roi_ts_all(:))));"
```

In the validated macOS/MATLAB R2022b/SPM12 environment, the maximum absolute difference was zero across all 20 participants.

### Provenance

Each extraction records its OpenNeuro source inputs and dataset revision. DataLad records the execution command and resulting outputs. Numerical values should be compared rather than binary MAT-file hashes.
