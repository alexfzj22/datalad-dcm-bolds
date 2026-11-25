function [roi_ts_all,metrics] = wrapper_bolds(subid,fname_bold,confounds_file,brain_mask_file,root_ds)
% WRAPPER_BOLDS Extract regional BOLD time series for one subject.
%
% Inputs:
%   subid           - subject identifier
%   fname_bold      - path to the fMRIPrep-preprocessed BOLD image
%   confounds_file  - path to the fMRIPrep confounds file
%   brain_mask_file - path to the corresponding brain mask
%   root_ds         - root path of the current analysis dataset
%
% Outputs:
%   roi_ts_all      - regional BOLD time series
%   metrics         - quality-control metrics
% -------------------------------------------------------------------------
% SPM12
% -------------------------------------------------------------------------
% The SPM12 location is supplied through the SPM12_PATH environment
% variable. In the INM7 deployment this variable is defined in the
% pipeline configuration and passed to the HTCondor execution node.

spm12_path = getenv('SPM12_PATH');

if isempty(spm12_path)
    error('SPM12_PATH is not defined. Set it in the pipeline configuration and pass it to the HTCondor execution environment.');
end

if ~isfolder(spm12_path)
    error('SPM12 directory does not exist: %s', spm12_path);
end

addpath(spm12_path, '-begin');
spm('defaults', 'fmri');
fprintf('Using SPM12 from: %s\n', spm12_path);

% -------------------------------------------------------------------------
% Pipeline paths
% -------------------------------------------------------------------------

% ---------------------------------------------------------
% Pipeline paths
% ---------------------------------------------------------

% Use the root dataset passed to the wrapper rather
% than relying on MATLAB's current working directory.

cwd = root_ds;

path_networks = fullfile(root_ds, 'code', 'pipeline');

if ~isfolder(path_networks)
    error('Pipeline directory not found: %s', path_networks);
end

addpath(path_networks, '-begin');

path_atlas = fullfile(path_networks, 'atlas_2mm.nii.gz');
disp('I have started computations!');

fprintf('BOLD file:      %s\n', fname_bold);
fprintf('Confounds file: %s\n', confounds_file);
fprintf('Brain mask:     %s\n', brain_mask_file);
fprintf('Root dataset:   %s\n', root_ds);

% ---------------------------------------------------------
% Resolve input paths
% ---------------------------------------------------------

% Support both absolute and relative paths.
% Absolute paths are used directly.
% Relative paths are resolved against the dataset root.

if startsWith(fname_bold, filesep)
    curr_name1 = fname_bold;
else
    curr_name1 = fullfile(root_ds, fname_bold);
end

if startsWith(confounds_file, filesep)
    curr_name2 = confounds_file;
else
    curr_name2 = fullfile(root_ds, confounds_file);
end

if startsWith(brain_mask_file, filesep)
    curr_name3 = brain_mask_file;
else
    curr_name3 = fullfile(root_ds, brain_mask_file);
end

% Verify all input files exist.
assert(isfile(curr_name1), ...
    'BOLD image not found: %s', curr_name1);

assert(isfile(curr_name2), ...
    'Confounds file not found: %s', curr_name2);

assert(isfile(curr_name3), ...
    'Brain mask not found: %s', curr_name3);

fprintf('Resolved BOLD file:      %s\n', curr_name1);
fprintf('Resolved confounds file: %s\n', curr_name2);
fprintf('Resolved brain mask:     %s\n', curr_name3);

% -------------------------------------------------------------------------
% Output directory
% -------------------------------------------------------------------------

folder = fullfile('results','bold_signals');
full_path = fullfile(root_ds,folder);

if ~exist(full_path,'dir')
    mkdir(full_path);
end

% -------------------------------------------------------------------------
% Network definition
% -------------------------------------------------------------------------

csvfile = fullfile(path_networks,'current_network.csv');

opts = detectImportOptions(csvfile,'Delimiter',';');
opts.RowNamesColumn = 1;
T = readtable(csvfile,opts);

parcel_ids = T.parcel_id;
roi_labels = T.Label;
method = cell2mat(T.method(1));
net = cell2mat(T.suffix(1));
roi_coords = [T.x T.y T.z];

fprintf('BOLD extraction method: %s\n',method);
fprintf('Current network label: %s\n',net);

switch lower(method)

    % ============================================================
    % MNI COORDINATE SPHERES
    % ============================================================
    case 'mni'

        outf_name     = [subid net '_bold_signals_mni.mat'];
        outf_name_csv = [subid net '_bold_signals_mni.csv'];
        json_name     = [subid net '_bold_signals_mni.json'];

        outf      = fullfile(full_path,outf_name);
        outf_csv  = fullfile(full_path,outf_name_csv);
        json_outf = fullfile(full_path,json_name);

        fprintf('Output MAT file: %s\n',outf);

	[roi_ts_all,metrics,roi_info,preprocessing,inputs,spatial_info]=bolds_rois(curr_name1,curr_name2,curr_name3,roi_coords,roi_labels);  

        write_bold_rois_sidecar_json(json_outf,roi_info,preprocessing,inputs,spatial_info);

    % ============================================================
    % ATLAS PARCELLATION
    % ============================================================
    case 'atlas'

        outf_name     = [subid net '_bold_signals_atlas.mat'];
        outf_name_csv = [subid net '_bold_signals_atlas.csv'];
        json_name     = [subid net '_bold_signals_atlas.json'];

        outf      = fullfile(full_path,outf_name);
        outf_csv  = fullfile(full_path,outf_name_csv);
        json_outf = fullfile(full_path,json_name);

        fprintf('Output MAT file: %s\n',outf);

	[roi_ts_all,metrics,roi_info,preprocessing,inputs,spatial_info]=bolds_atlas(curr_name1,curr_name2,curr_name3,path_atlas,parcel_ids,roi_labels);

	write_bold_atlas_sidecar_json(json_outf,roi_info,preprocessing,inputs,spatial_info);

    otherwise
        error('Unknown BOLD extraction method: %s',method);
end

% -------------------------------------------------------------------------
% Save results
% -------------------------------------------------------------------------

disp('Saving results...');

save(outf,'roi_ts_all');
writematrix(roi_ts_all,outf_csv,'FileType','auto');

end

