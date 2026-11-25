function write_bold_rois_sidecar_json(json_outf,roi_info,preprocessing,inputs,spatial_info)
% WRITE_BOLD_ROI_SIDECAR_JSON
%
% Creates a JSON metadata sidecar describing ROI extraction and preprocessing.
%
% ======================
% INPUT STRUCTURES
% ======================
%
% out_json_file : full output path to JSON file
%
% roi_info struct fields:
%   .type            = 'spheres'
%   .roi_labels      = cellstr
%   .sphere_centers  = [N x 3] MNI coords (optional)
%   .sphere_radius   = radius in mm (optional)
%
% preprocessing struct fields:
%   .confounds_file
%   .denoising_method
%   .highpass_Hz
%   .lowpass_Hz
%   .smoothing_FWHM_mm
%   .motion_regression (true/false)
%   .physio_regression (true/false)
%   .global_signal (true/false)
%
% inputs struct fields:
%   .bold_file
%   .brain_mask
%   .confounds_tsv
%
% spatial_info struct fields:
%   .space           (e.g. 'MNI152NLin6Asym')
%   .voxel_size_mm   [x y z]
%   .affine          4x4 matrix
%
% ======================
% OUTPUT
% ======================
% Writes JSON sidecar compatible with BIDS-derivatives conventions
%

% -------------------------------------------------
% Metadata container
% -------------------------------------------------

meta = struct();

meta.GeneratedBy.Name        = 'Custom MATLAB ROI extraction pipeline';
meta.GeneratedBy.Version     = '1.0';
meta.GeneratedBy.Timestamp   = datestr(datetime('now','TimeZone','UTC'), 'yyyy-mm-ddTHH:MM:SSZ');

meta.Software.MATLAB         = version;
meta.Software.SPM           = spm('Ver');

% -------------------------------------------------
% ROI information
% -------------------------------------------------

meta.ROI.Type          = roi_info.type;
meta.ROI.SphereCenters_MNI_mm = roi_info.sphere_centers;
meta.ROI.SphereRadius_mm = roi_info.sphere_radius;
meta.ROI.Labels        = roi_info.rois_labels;

meta.ROI.SignalExtraction.Method = 'FirstEigenvariate_SVD';
meta.ROI.SignalExtraction.ZScore = true;

% -------------------------------------------------
% Preprocessing info
% -------------------------------------------------

meta.Preprocessing = preprocessing;

% -------------------------------------------------
% Input provenance
% -------------------------------------------------

meta.Inputs.BOLD_File      = inputs.bold_file;
meta.Inputs.BrainMask_File = inputs.brain_mask;
meta.Inputs.Confounds_File = inputs.confounds_tsv;

% -------------------------------------------------
% Spatial reference
% -------------------------------------------------

meta.Spatial.Space         = spatial_info.space;
meta.Spatial.VoxelSize_mm  = spatial_info.voxel_size_mm;
meta.Spatial.Affine        = spatial_info.affine;

% -------------------------------------------------
% BIDS derivatives compatibility hints
% -------------------------------------------------

meta.BIDS_Derivative.Type        = 'ROI time series';
meta.BIDS_Derivative.Description = ...
    'Mean-centered first eigenvariate extracted from denoised BOLD data';

% -------------------------------------------------
% Write JSON
% -------------------------------------------------

json_text = jsonencode(meta, 'PrettyPrint', true);

fid = fopen(json_outf, 'w');
if fid == -1
    error('Cannot create JSON file: %s', json_outf);
end

fwrite(fid, json_text, 'char');
fclose(fid);

fprintf('ROI metadata JSON written:\n%s\n', json_outf);

end
