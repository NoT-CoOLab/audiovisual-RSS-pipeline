%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN.M - Main script for the audiovisual RSS pipeline
% Study: GammaAV
%
% Adapt the parameters specific to your study here, including:
%   - Folder paths
%   - Stimulation frequency
%   - Subject codes
%
% The pipeline includes:
%   - Semi-automatic cleaning of EEG data
%   - Source reconstruction of unimodal data and extraction of peak activity voxels
%   - Source reconstruction of multimodal data and sign flipping
%   - Backsorting trials based on their true phases (Δ audio-visual)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Setup 

% Start with a clean environment
clear; close

% Define project-specific paths
paths.code = '\\analyse7\Project0417\code_GitHub\audiovisual-RSS-pipeline\'; % contains this script and all functions called by it
paths.data.raw = '\\analyse7\Project0417\raw\'; % one subfolder per subject, named sub-[subject code]; each with two subfolders, 'beh' and 'eeg'
paths.data.derivative = '\\analyse7\Project0417\derivative_Laura\'; % one subfolder per subject, named sub-[subject code]; each with two subfolders, 'beh' and 'eeg'
paths.outputs.all = '\\analyse7\Project0417\outputs_Laura'; % output subfolders will be created in this directory
paths.outputs.uni = fullfile(paths.outputs.all, '\unimodal\'); % for unimodal condition outputs
paths.outputs.multi = fullfile(paths.outputs.all, '\multimodal\'); % for unimodal condition outputs

% Start with default MATLAB paths to avoid the unintended use of unrelated functions
restoredefaultpath; % this removes all custom paths added by the user

% Add code folder with subfolders to the MATLAB path
addpath(genpath(paths.code));

% Initialize Fieldtrip
paths.fieldtrip.base = setup_fieldtrip;
paths.fieldtrip.headmodel = fullfile(paths.fieldtrip.base, 'template', 'headmodel\'); % default headmodel, in the absence of subject MRI scans

% Load default Fieldtrip variables
defaults.mri = load(fullfile(paths.fieldtrip.headmodel, 'standard_mri'), 'mri'); % MRI template, in mm
defaults.vol = load(fullfile(paths.fieldtrip.headmodel, 'standard_bem'), 'vol'); % volume conduction template, in mm
cfg = []; cfg.layout='biosemi128'; defaults.lay = ft_prepare_layout(cfg, []); clearvars cfg;
defaults.atlas = ft_read_atlas('\\analyse7\Project0417\template\ROI_MNI_V4.nii', 'format', 'aal', 'labelfile', '\\analyse7\Project0417\template\ROI_MNI_V4.txt');

% Ensure the main output folders exist
setup_dir(paths.outputs.all, false);
setup_dir(paths.outputs.uni, false);
setup_dir(paths.outputs.multi, false);

% Define filenames used for all subjects
filenames.digitize = '_elec_pos_trim.pos'; % obtained from Polhemus
filenames.uni.preproc = '_unimodal_preprocessed'; % this assumes all unimodal conditions are in one EEG file
filenames.uni.source_power = '_power-source-norm'; % output of source_reconstruct_unimodal(), one per unimodal condition
filenames.uni.source_itpc = '_itpc-source-norm'; % output of source_reconstruct_unimodal(), one per unimodal condition
filenames.multi.preproc = '_multimodal-encoding_preprocessed'; % this assumes a file with only encoding data, not encoding + recall
filenames.leadfield = '_grid'; % output of create_subject_headmodels()
filenames.leadfield_sl = '_grid_sl_finite'; % output of source_reconstruct_unimodal()
filenames.elec_aligned = '_elec_ft'; % output of create_subject_headmodels()

% Define trial codes
trialcodes.uni.aud = 1;
trialcodes.uni.vis = 2;
trialcodes.uni.blk = 3;

% Define subject codes as strings
subject_codes = string(1:24); % e.g. ["101","102","103"...], or ["con1","con2","exp1"...]

% Define experimental stimulation frequency
stim_freq = 40.0; % float

% Mark exceptions (leave the sub-structures empty if no exceptions occurred)
exceptions.digitize = {}; % subjects for whom any electrodes were wrongly digitized 
exceptions.digitize = {'3' {'D32'}}; % a cell with column 1 = subject codes as char, and column 2 = one cell per subject with electrode names as char, e.g. {'3' {'D32'}; '10' {'A1','B12'}}

exceptions.conditions = {}; % subjects who lack data in a certain condition
exceptions.conditions.uni.vis = {'13'}; % fieldname = abbreviated condition name; value = a cell of chars
exceptions.conditions.uni.blk = {'13'}; % fieldname = abbreviated condition name; value = a cell of chars
exceptions.conditions.uni.aud = {};

%% Clean the data

% Clean behavioral data
...

% Filter all EEG data
...

% Semi-automatedly preprocess the unimodal data
...

% Semi-automatedly preprocess the multimodal data
...


%% Run the source reconstruction pipeline

% Create a headmodel for each subject
create_subject_headmodels(paths, filenames, defaults, exceptions, subject_codes, []);

% Source-reconstruct unimodal data
source_reconstruct_unimodal(paths, filenames, defaults, exceptions, trialcodes, stim_freq, subject_codes, [], [])

% Get group-level voxels
group_voxel_table = extract_unimodal_group_peak_voxels(paths, filenames, defaults, exceptions, subject_codes);

% Source-reconstruct multimodal data and apply sign flipping
...

% Backsort trials and compute subject-level ERPs
...

% Visualize grand-average ERPs, phase distributions, and realigned accuracy trends
... 

