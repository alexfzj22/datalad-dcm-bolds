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
