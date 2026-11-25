function [roi_ts_all, metrics, roi_info, preprocessing, inputs, spatial_info] = ...
    bolds_rois(fname_bold, confounds_file, brain_mask_nii, ...
               roi_coords, roi_labels)

% BOLDS_ROIS
% Extract regional BOLD time series from spherical MNI ROIs.
%
% Inputs:
%   fname_bold     - fMRIPrep BOLD image (.nii.gz)
%   confounds_file - fMRIPrep confounds TSV
%   brain_mask_nii - corresponding brain mask (.nii.gz)
%   roi_coords     - ROI centres in MNI millimetres [N x 3]
%   roi_labels     - labels of the ROIs
%
% Outputs:
%   roi_ts_all     - BOLD eigenvariates [time x ROIs]
%   metrics        - QC metrics from confound regression
%   roi_info       - ROI definition metadata
%   preprocessing  - preprocessing metadata
%   inputs         - input file metadata
%   spatial_info   - image geometry metadata
%
% Original pipeline methodology:
%   - 8 mm spherical ROIs
%   - Brain-mask intersection
%   - First SVD eigenvariate
%   - Z-score normalization
%
% Updates for AOMIC-PIOP1:
%   - Temporary NIfTI decompression
%   - Exact MNI-space spherical ROI geometry
%   - Affine and image dimension validation
%   - Masked, block-wise nuisance regression
%   - BOLD signal validation
%   - Correct spatial metadata

% ---------------------------------------------------------
% Configuration
% ---------------------------------------------------------

radius_mm = 8;

num_rois = size(roi_coords, 1);

if size(roi_coords, 2) ~= 3
    error('ROI coordinates must be an N x 3 matrix.');
end

if numel(roi_labels) ~= num_rois
    error('Number of ROI labels does not match coordinates.');
end

% ---------------------------------------------------------
% Temporary working directory
% ---------------------------------------------------------

tmp_dir = tempname;

mkdir(tmp_dir);

% Automatically remove temporary decompressed images
% when this function exits.
cleanup_tmp = onCleanup(@() rmdir(tmp_dir, 's'));

% ---------------------------------------------------------
% Load BOLD image
% ---------------------------------------------------------

fprintf('Decompressing BOLD image...\n');

bold_unzipped = gunzip(fname_bold, tmp_dir);

V = spm_vol(bold_unzipped{1});

nt = numel(V);

[nx, ny, nz] = deal(V(1).dim(1), ...
                    V(1).dim(2), ...
                    V(1).dim(3));

fprintf('BOLD dimensions: %d x %d x %d\n', ...
        nx, ny, nz);

fprintf('Number of BOLD volumes: %d\n', nt);

% ---------------------------------------------------------
% Load brain mask
% ---------------------------------------------------------

fprintf('Decompressing brain mask...\n');

mask_unzipped = gunzip(brain_mask_nii, tmp_dir);

V_mask = spm_vol(mask_unzipped{1});

if numel(V_mask) ~= 1
    error('Expected a single 3D brain mask.');
end

brain_mask = spm_read_vols(V_mask);

% ---------------------------------------------------------
% Validate image geometry
% ---------------------------------------------------------

if ~isequal(V(1).dim, V_mask.dim)
    error('BOLD and brain mask dimensions differ.');
end

affine_difference = ...
    max(abs(V(1).mat(:) - V_mask.mat(:)));

if affine_difference > 1e-4
    error('BOLD and mask affine matrices differ.');
end

brain_mask = isfinite(brain_mask) & ...
             (brain_mask > 0);

if ~any(brain_mask(:))
    error('Brain mask is empty.');
end

fprintf('Brain-mask voxels: %d\n', ...
        nnz(brain_mask));

% ---------------------------------------------------------
% Load BOLD data
% ---------------------------------------------------------

fprintf('Reading BOLD volumes using SPM12...\n');

Y = spm_read_vols(V);

if size(Y, 4) ~= nt
    error('Unexpected number of BOLD volumes.');
end

% ---------------------------------------------------------
% Confound regression
% ---------------------------------------------------------

fprintf('Regressing confounds...\n');

[Y_denoised, metrics] = ...
    regress_fmriprep_confounds( ...
        Y, confounds_file, brain_mask);

% Release original BOLD array after regression.
clear Y

% ---------------------------------------------------------
% Prepare ROI extraction
% ---------------------------------------------------------

fprintf('Extracting ROI time series...\n');

roi_ts_all = zeros(nt, num_rois);

% Reshape BOLD to [voxels x time].
Y2D = reshape(Y_denoised, [], nt);

% Release the named 4D array.
clear Y_denoised

% Voxel-to-world affine components.
A = V(1).mat(1:3, 1:3);

b = V(1).mat(1:3, 4);

% Continuous voxel coordinates.
% The SPM voxel grid uses 1-based indexing.
[x, y, z] = ndgrid(1:nx, 1:ny, 1:nz);

roi_voxel_counts = zeros(num_rois, 1);

% ---------------------------------------------------------
% ROI extraction loop
% ---------------------------------------------------------

for i = 1:num_rois

    label = roi_labels{i};

    if iscell(label)
        label = label{1};
    end

    if isstring(label)
        label = char(label);
    end

    if ~ischar(label) || isempty(label)
        label = sprintf('ROI_%03d', i);
    end

    fprintf('\nProcessing ROI %d / %d: %s\n', ...
            i, num_rois, label);

    % Original MNI centre in millimetres.
    center_mni = roi_coords(i, :)';

    % Convert to continuous voxel coordinates.
    % Do not round: this preserves the intended centre.
    center_vox = A \ (center_mni - b);

    % Voxel offsets.
    dx = x - center_vox(1);
    dy = y - center_vox(2);
    dz = z - center_vox(3);

    % Transform offsets to millimetres.
    dx_mm = A(1,1)*dx + A(1,2)*dy + A(1,3)*dz;

    dy_mm = A(2,1)*dx + A(2,2)*dy + A(2,3)*dz;

    dz_mm = A(3,1)*dx + A(3,2)*dy + A(3,3)*dz;

    % Squared physical distance to MNI centre.
    dist2_mm = dx_mm.^2 + dy_mm.^2 + dz_mm.^2;

    % Sphere intersected with functional brain mask.
    roi_mask = (dist2_mm <= radius_mm^2) & ...
               brain_mask;

    roi_voxels = find(roi_mask);

    roi_voxel_counts(i) = numel(roi_voxels);

    if isempty(roi_voxels)
        error('No valid voxels for ROI %d (%s).', ...
              i, label);
    end

    fprintf('ROI %s: %d voxels found.\n', ...
            label, numel(roi_voxels));

    % ---------------------------------------------
    % Extract voxelwise time series
    % ---------------------------------------------

    roi_data = Y2D(roi_voxels, :)';

    if any(~isfinite(roi_data(:)))
        error('Non-finite BOLD values in ROI %s.', ...
              label);
    end

    % ---------------------------------------------
    % First SVD eigenvariate
    % ---------------------------------------------

    [u, s, ~] = svd(roi_data, 'econ');

    eig1 = u(:, 1) * s(1, 1);

    % ---------------------------------------------
    % Z-score normalization
    % ---------------------------------------------

    eig_mean = mean(eig1);
    eig_std = std(eig1);

    if ~isfinite(eig_std) || eig_std <= eps
        error('Invalid eigenvariate variance in ROI %s.', ...
              label);
    end

    eig1_z = (eig1 - eig_mean) / eig_std;

    roi_ts_all(:, i) = eig1_z;

end

% ---------------------------------------------------------
% Validate output
% ---------------------------------------------------------

if any(~isfinite(roi_ts_all(:)))
    error('Non-finite values in extracted ROI signals.');
end

if ~isequal(size(roi_ts_all), [nt, num_rois])
    error('Unexpected ROI time-series dimensions.');
end

fprintf('\nROI extraction completed successfully.\n');

fprintf('Output matrix: %d time points x %d ROIs\n', ...
        size(roi_ts_all, 1), ...
        size(roi_ts_all, 2));

% ---------------------------------------------------------
% ROI metadata
% ---------------------------------------------------------

roi_info = struct();

roi_info.type = 'spheres';

roi_info.sphere_centers = roi_coords;

roi_info.sphere_radius = radius_mm;

roi_info.rois_labels = roi_labels;

roi_info.voxel_counts = roi_voxel_counts;

% ---------------------------------------------------------
% Preprocessing metadata
% ---------------------------------------------------------

preprocessing = struct();

preprocessing.confounds_file = confounds_file;

preprocessing.denoising_method = ...
    'regress_fmriprep_confounds';

% These operations are not explicitly performed by
% the functions supplied here. Do not report them as
% applied without verifying upstream preprocessing.
preprocessing.highpass_Hz = NaN;

preprocessing.lowpass_Hz = NaN;

preprocessing.smoothing_FWHM_mm = NaN;

preprocessing.motion_regression = true;

preprocessing.physio_regression = true;

preprocessing.global_signal = false;

% ---------------------------------------------------------
% Input provenance
% ---------------------------------------------------------

inputs = struct();

inputs.bold_file = fname_bold;

inputs.brain_mask = brain_mask_nii;

inputs.confounds_tsv = confounds_file;

% ---------------------------------------------------------
% Spatial metadata
% ---------------------------------------------------------

spatial_info = struct();

spatial_info.space = 'MNI152NLin2009cAsym';

spatial_info.voxel_size_mm = ...
    sqrt(sum(V(1).mat(1:3,1:3).^2, 1));

spatial_info.affine = V(1).mat;

% ---------------------------------------------------------
% Temporary NIfTI cleanup
% ---------------------------------------------------------

% Remove SPM header references before deleting the
% temporary decompressed NIfTI files.
clear V V_mask

% Invokes the onCleanup handler.
clear cleanup_tmp

end
