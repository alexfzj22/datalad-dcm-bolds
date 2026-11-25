
function [Y_denoised, metrics] = regress_fmriprep_confounds(bold_4D, confound_tsv, brain_mask)
% REGRESS_FMRIPREP_CONFOUNDS
% Regress fMRIPrep nuisance variables from 4D BOLD data.
%
% Inputs:
%   bold_4D       - 4D BOLD image [X Y Z T]
%   confound_tsv  - path to fMRIPrep confounds TSV
%   brain_mask    - optional 3D brain mask
%
% Outputs:
%   Y_denoised    - denoised 4D BOLD image
%   metrics       - structure containing:
%                   MEAN_DVARS, MEAN_FD, MAX_FD
%
% The nuisance regression specification follows the original
% DCM pipeline:
%   - Six motion parameters
%   - Six motion derivatives
%   - White matter and CSF
%   - Available anatomical/temporal CompCor components
%   - Available ICA-AROMA motion components
%   - Available motion outlier regressors
%
% No global signal or intercept is added.
%
% Updates:
%   - Explicit handling of initial motion-derivative NaNs
%   - Finite-value and dimension checks
%   - Direct least-squares solution X \ Y
%   - Block-wise voxel regression to limit peak memory use
%   - Optional brain-mask restriction

% ---------------------------------------------------------
% Read confounds
% ---------------------------------------------------------

confounds = readtable(confound_tsv, ...
    'FileType', 'text', ...
    'Delimiter', '\t', ...
    'VariableNamingRule', 'preserve');

names = confounds.Properties.VariableNames;

% ---------------------------------------------------------
% Quality-control metrics
% ---------------------------------------------------------

metrics = struct();

iqms = {'dvars', 'framewise_displacement'};

for i = 1:numel(iqms)

    column_name = iqms{i};

    if ~ismember(column_name, names)
        error('Missing QC metric: %s', column_name);
    end

    data_column = confounds.(column_name);

    finite_values = data_column(isfinite(data_column));

    if isempty(finite_values)
        error('No finite values for QC metric: %s', ...
              column_name);
    end

    % Preserve original treatment of undefined values:
    % replace them with the mean of finite observations.
    data_column(~isfinite(data_column)) = ...
        mean(finite_values);

    switch column_name

        case 'dvars'
            metrics.MEAN_DVARS = mean(data_column);

        case 'framewise_displacement'
            metrics.MEAN_FD = mean(data_column);
            metrics.MAX_FD = max(data_column);

    end
end

% ---------------------------------------------------------
% Original nuisance-regressor specification
% ---------------------------------------------------------

cols = { ...
    'trans_x', 'trans_y', 'trans_z', ...
    'rot_x', 'rot_y', 'rot_z', ...
    'trans_x_derivative1', ...
    'trans_y_derivative1', ...
    'trans_z_derivative1', ...
    'rot_x_derivative1', ...
    'rot_y_derivative1', ...
    'rot_z_derivative1', ...
    'white_matter', 'csf'};

missing = setdiff(cols, names);

if ~isempty(missing)
    error('Missing confound columns: %s', ...
          strjoin(missing, ', '));
end

compcor_cols = ...
    startsWith(names, 'a_comp_cor_') | ...
    startsWith(names, 't_comp_cor_');

aroma_cols = startsWith(names, 'aroma_motion_');

outlier_cols = startsWith(names, 'motion_outlier_');

selected_cols = [ ...
    cols, ...
    names(compcor_cols), ...
    names(aroma_cols), ...
    names(outlier_cols)];

X = table2array(confounds(:, selected_cols));

% ---------------------------------------------------------
% Handle undefined motion derivatives
% ---------------------------------------------------------

derivative_cols = ...
    (startsWith(selected_cols, 'trans_') | ...
     startsWith(selected_cols, 'rot_')) & ...
     contains(selected_cols, '_derivative1');

initial_missing = derivative_cols & isnan(X(1, :));

X(1, initial_missing) = 0;

% No other missing values should remain.

if any(~isfinite(X(:)))
    error(['Non-finite nuisance regressors remain ' ...
           'after handling motion derivatives.']);
end

% ---------------------------------------------------------
% Validate dimensions
% ---------------------------------------------------------

sz = size(bold_4D);

if numel(sz) < 4
    error('Input BOLD image must be four-dimensional.');
end

nt = sz(4);

if size(X, 1) ~= nt
    error(['Confounds have %d observations, ' ...
           'but BOLD contains %d volumes.'], ...
           size(X, 1), nt);
end

nreg = size(X, 2);

fprintf('BOLD volumes: %d\n', nt);
fprintf('Nuisance regressors: %d\n', nreg);
fprintf('CompCor components: %d\n', sum(compcor_cols));
fprintf('Motion outlier regressors: %d\n', ...
        sum(outlier_cols));

% ---------------------------------------------------------
% Validate regression design
% ---------------------------------------------------------

design_rank = rank(X);

fprintf('Design matrix rank: %d\n', design_rank);

if design_rank < nreg
    warning(['The nuisance design is rank deficient. ' ...
             'MATLAB will compute a least-squares solution.']);
end

% ---------------------------------------------------------
% Define spatial mask
% ---------------------------------------------------------

spatial_size = sz(1:3);

if nargin < 3 || isempty(brain_mask)
    brain_mask = true(spatial_size);
else

    if ~isequal(size(brain_mask), spatial_size)
        error('Brain mask dimensions do not match BOLD.');
    end

    brain_mask = isfinite(brain_mask) & ...
                 (brain_mask > 0);

end

voxel_indices = find(brain_mask(:));

if isempty(voxel_indices)
    error('Brain mask contains no valid voxels.');
end

num_voxels = numel(voxel_indices);

fprintf('Voxels selected for regression: %d\n', ...
        num_voxels);

% ---------------------------------------------------------
% Reshape BOLD data
% ---------------------------------------------------------

% Rows = spatial voxels; columns = time points.
Y = reshape(bold_4D, [], nt);

% Allocate output. Outside-mask voxels remain zero.
Y_denoised = zeros(sz, 'double');

% ---------------------------------------------------------
% Block-wise nuisance regression
% ---------------------------------------------------------

block_size = 1000;

num_blocks = ceil(num_voxels / block_size);

fprintf('Regressing BOLD data in %d blocks...\n', ...
        num_blocks);

for b = 1:num_blocks

    first_idx = (b - 1) * block_size + 1;

    last_idx = min(b * block_size, num_voxels);

    idx = voxel_indices(first_idx:last_idx);

    % BOLD data for this block: [time x voxels]
    Y_block = double(Y(idx, :))';

    if any(~isfinite(Y_block(:)))
        error('Non-finite BOLD values in block %d.', b);
    end

    % Same direct least-squares regression as the
    % original pipeline, now applied block-wise.
    B = X \ Y_block;

    Y_residual = Y_block - X * B;

    % Store residuals in the corresponding voxels.
    % Linear indexing into a 4D array uses the same
    % voxel ordering as reshape(..., [], nt).
    for t = 1:nt
        offset = (t - 1) * prod(spatial_size);
        Y_denoised(offset + idx) = Y_residual(t, :)';
    end

    if mod(b, 10) == 0 || b == num_blocks
        fprintf('Completed %d / %d blocks\n', ...
                b, num_blocks);
    end

end

fprintf('Confound regression completed.\n');

end
