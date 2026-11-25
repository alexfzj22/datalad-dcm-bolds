function [roi_ts_all,metrics,roi_info,preprocessing,inputs,spatial_info] = bolds_atlas(fname_bold, confounds_file, brain_mask_nii, schaefer_atlas_nii, parcel_ids, roi_labels)
%ROIS_METRICS_BOLDS_SCHAEFER
% Extract ROI time series and temporal SNR using a Schaefer parcellation atlas.
%
% Inputs:
%   fname_bold         - full path to BOLD image (.nii or .nii.gz)
%   confounds_file     - full path to fMRIPrep confounds (.tsv) used by regress_fmriprep_confounds
%   brain_mask_nii     - full path to brain mask (.nii or .nii.gz)
%   schaefer_atlas_nii - full path to Schaefer atlas (.nii or .nii.gz), integer labels per voxel
%
% Optional:
%   parcel_ids         - vector of atlas label IDs to extract (default: all unique >0)
%   roi_labels         - cellstr labels for each parcel (default: "Schaefer_<ID>")
%
% Outputs:
%   roi_ts_all         - [time x nROI] matrix of z-scored first eigenvariates (denoised)
%   metrics            - IQMs returned by regress_fmriprep_confounds
%
% Requirements:
%   - SPM on MATLAB path (spm_vol, spm_read_vols, spm_reslice, etc.)
%   - regress_fmriprep_confounds on MATLAB path
%
% Notes:
%   - If atlas/mask are not in the same grid as BOLD, the function reslices them to BOLD space.
%   - Atlas reslicing uses nearest-neighbor interpolation.

% -------------------------
% Handle optional arguments
% -------------------------
if nargin < 5 || isempty(parcel_ids),        parcel_ids = []; end
if nargin < 6 || isempty(roi_labels),        roi_labels = {}; end

% -------------------------
% Helper: gunzip if needed
% -------------------------
gunzip_if_needed = @(fp) local_gunzip_if_needed(fp);

% -------------------------
% Load BOLD image
% -------------------------
bold_nii = gunzip_if_needed(fname_bold);
V = spm_vol(bold_nii);
Y = spm_read_vols(V);
[nx, ny, nz, nt] = size(Y);

% -------------------------
% Load brain mask
% -------------------------
mask_nii = gunzip_if_needed(brain_mask_nii);
V_mask = spm_vol(mask_nii);
brain_mask = spm_read_vols(V_mask) > 0;

% -------------------------
% Load Schaefer atlas
% -------------------------
atlas_nii = gunzip_if_needed(schaefer_atlas_nii);
V_atlas = spm_vol(atlas_nii);
atlas = spm_read_vols(V_atlas);

% -------------------------
% Ensure mask/atlas are in BOLD space (grid + orientation)
% -------------------------
% If dimensions mismatch or affine mismatch, reslice to BOLD.
if ~isequal(V_mask.dim, V(1).dim) || max(abs(V_mask.mat(:) - V(1).mat(:))) > 1e-6
    fprintf('Reslicing brain mask to BOLD space...\n');
    mask_nii = local_reslice_to_target(mask_nii, bold_nii, 0); % nearest
    V_mask = spm_vol(mask_nii);
    brain_mask = spm_read_vols(V_mask) > 0;
end

if ~isequal(V_atlas.dim, V(1).dim) || max(abs(V_atlas.mat(:) - V(1).mat(:))) > 1e-6
    fprintf('Reslicing Schaefer atlas to BOLD space (nearest-neighbor)...\n');
    atlas_nii = local_reslice_to_target(atlas_nii, bold_nii, 0); % nearest
    V_atlas = spm_vol(atlas_nii);
    atlas = spm_read_vols(V_atlas);
end

% Atlas should be integer labels
atlas = round(atlas);

% -------------------------
% Determine parcels to extract
% -------------------------
if isempty(parcel_ids)
    parcel_ids = unique(atlas(:));
    parcel_ids(parcel_ids == 0) = [];
end
nROI = numel(parcel_ids);

% Default ROI labels if not provided / wrong length
if isempty(roi_labels) || numel(roi_labels) ~= nROI
    roi_labels = cell(nROI, 1);
    for i = 1:nROI
        roi_labels{i} = sprintf('Schaefer_%d', parcel_ids(i));
    end
else
    roi_labels = roi_labels(:);
end


% -------------------------
% Regress confounds (whole brain voxel-wise)
% -------------------------
disp('Regressing confounds...');
[Y_denoised, metrics] = regress_fmriprep_confounds(Y, confounds_file);

% -------------------------
% Extract ROI time series (first eigenvariate; denoised)
% -------------------------
disp('Extracting ROI time series (SVD eigenvariate)...');
roi_ts_all = nan(nt, nROI);

Y_den_2d = reshape(Y_denoised, [], nt); % [vox x time]

for i = 1:nROI
    pid = parcel_ids(i);

    roi_mask = (atlas == pid) & brain_mask;

    roi_voxels = find(roi_mask);
    if isempty(roi_voxels)
        warning('No voxels found for parcel %d (%s)', pid, roi_labels{i});
        continue;
    end

	label = roi_labels{i};
	if iscell(label)
    		label = label{1};
	end

    fprintf('ROI %s (ID=%d): %d voxels found.\n', label, pid, numel(roi_voxels));

    roi_data = Y_den_2d(roi_voxels, :)'; % [time x voxels]

    % SVD first eigenvariate
    [u, s, ~] = svd(roi_data, 'econ');
    eig1 = u(:,1) * s(1,1);

    % Z-score
    eig1_z = (eig1 - mean(eig1)) / std(eig1);
    roi_ts_all(:, i) = eig1_z;
end

roi_info.type        = 'schaefer';
roi_info.atlas_name = 'Schaefer2018_100Parcels_7Networks';
roi_info.atlas_file = atlas_nii;
roi_info.parcel_ids = parcel_ids;
roi_info.roi_labels = roi_labels;

preprocessing.confounds_file      = confounds_file;
preprocessing.denoising_method    = 'regress_fmriprep_confounds';
preprocessing.highpass_Hz         = 0.008;
preprocessing.lowpass_Hz          = 0.09;
preprocessing.smoothing_FWHM_mm   = 6;
preprocessing.motion_regression   = true;
preprocessing.physio_regression   = true;
preprocessing.global_signal       = false;

inputs.bold_file    = fname_bold;
inputs.brain_mask   = brain_mask_nii;
inputs.confounds_tsv = confounds_file;

V = spm_vol(fname_bold);

spatial_info.space        = 'MNI152NLin6Asym';
spatial_info.voxel_size_mm = abs(diag(V(1).mat(1:3,1:3)))';
spatial_info.affine       = V(1).mat;

end

% =========================================================================
% Local helpers
% =========================================================================
function nii_out = local_gunzip_if_needed(fp)
% Returns path to .nii (unzipped). If fp is already .nii, returns it.
[pth, nam, ext] = fileparts(fp);
if strcmpi(ext, '.gz')
    out = gunzip(fp);
    nii_out = out{1};
else
    nii_out = fp;
end
end

function resliced_nii = local_reslice_to_target(src_nii, target_nii, interp)
% Reslice src_nii to target_nii space using SPM.
% interp: 0 nearest-neighbor, 1 trilinear, etc.
%
% Output is SPM's "r<name>.nii" in the same folder as src_nii.

P = char(target_nii, src_nii);

flags = struct();
flags.mask   = 0;
flags.mean   = 0;
flags.interp = interp;
flags.which  = 1;   % reslice only the second image to the first
flags.wrap   = [0 0 0];
flags.prefix = 'r';

spm_reslice(P, flags);

[pth, nam, ext] = fileparts(src_nii);
resliced_nii = fullfile(pth, ['r' nam ext]);
end
