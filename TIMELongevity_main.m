%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN.M - Main script for the audiovisual RSS pipeline
% Study: TIME LongevityEEG - Theta RSS
%
% Adapt the parameters specific to your study here, including:
%   - Folder paths and filenames
%   - Analysis parameters
%   - Subject and trial codes
%
% The pipeline includes:
%   - Source reconstruction of unimodal data and extraction of peak activity voxels
%   - Source reconstruction of multimodal data and sign flipping
%   - Backsorting trials based on their true phases (Δ audio-visual)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Setup paths

% Start with a clean environment
clear; close

% Start with default MATLAB paths to avoid the unintended use of unrelated functions
%restoredefaultpath; % this removes all custom paths added by the user

% Define project-specific paths
% Define project-specific paths
paths.project_folder = 'T:\longevity_2024';
paths.code = 'C:\Users\eleonorm\OneDrive - University of Glasgow\Documents\GitHub\CooLab\audiovisual-RSS-pipeline'; % contains this script and all functions called by it
paths.data.raw = fullfile(paths.project_folder, 'raw'); % one subfolder per subject, named sub-[subject code]; each with two subfolders, 'beh' and 'eeg'
paths.data.derivative = fullfile(paths.project_folder, 'derivatives'); % one subfolder per subject, named sub-[subject code]; each with two subfolders, 'beh' and 'eeg'
paths.outputs.all = fullfile(paths.project_folder, 'outputs'); % output subfolders will be created in this directory
paths.outputs.uni = fullfile(paths.outputs.all, 'unimodal'); % for unimodal condition outputs
paths.outputs.multi = fullfile(paths.outputs.all, 'multimodal'); % for unimodal condition outputs
paths.outputs.headmodel = fullfile(paths.outputs.all, 'headmodel'); % for headmodel sanity check outputs

% Add code folder with subfolders to the MATLAB path
addpath(genpath(paths.code));

% Ensure the main output folders exist
[~] = setup_dir(paths.outputs.all, false); % false = without a subfolder labelled as today's date
[~] = setup_dir(paths.outputs.uni, false);
[~] = setup_dir(paths.outputs.multi, false);
[~] = setup_dir(paths.outputs.headmodel, false);

% Initialize Fieldtrip
paths.fieldtrip.base = setup_fieldtrip;
paths.fieldtrip.headmodel = fullfile(paths.fieldtrip.base, 'template', 'headmodel'); % default headmodel, in the absence of subject MRI scans

% Add Circular Stats toolbox to path
% paths.circstats = 'C:\Users\eleonorm\AppData\Roaming\MathWorks\MATLAB Add-Ons\Collections\Circular Statistics Toolbox (Directional Statistics)';
% addpath(paths.circstats)


%% Setup defaults

% Load default Fieldtrip variables
defaults.mri = load(fullfile(paths.fieldtrip.headmodel, 'standard_mri'), 'mri'); % MRI template, in mm
defaults.vol = load(fullfile(paths.fieldtrip.headmodel, 'standard_bem'), 'vol'); % boundary element model, in mm
defaults.grid = load(fullfile(paths.project_folder, 'template','grid.mat'));
cfg = []; cfg.layout='biosemi128'; defaults.lay = ft_prepare_layout(cfg, []); clearvars cfg;
defaults.atlas = ft_read_atlas(fullfile(paths.fieldtrip.base,'template','atlas','aal','ROI_MNI_V4.nii'), 'format', 'aal', 'labelfile', fullfile(paths.project_folder,'template','ROI_MNI_V4.txt'));

% Define fiducials as MRI coordinates
% Note: use ft_sourceplot([], defaults.mri.mri) to check the positions yourself (click on the fiducial points)
% As long as these values are used consistently, it's fine, because we're realigning the electrodes interactively based on the
% fiducials anyway. This is just a first approximation. I (LH) did not find standard Fieldtrip values for this  
defaults.vox.nas   = [92 210 35];     
defaults.vox.lpa   = [9 112 26];     
defaults.vox.rpa   = [175 112 26];    
defaults.vox.trans = defaults.mri.mri.transform;   % mri transformation matrix

% Define default times (in s) and frequencies (in Hz) of interest for this study
defaults.foi = 4.0; % THETA - exact frequency of interest = frequency of stimulation 
defaults.foi_band = [(defaults.foi-0.5) (defaults.foi+0.5)]; % narrow band around the frequency of interest to average over
defaults.foi_steps_pow_itpc = (defaults.foi-1):0.5:(defaults.foi+1); % min freq : steps : max freq to compute power and itpc
defaults.toi_band = [0.75 2.75]; % narrow band around the time of interest to average over
defaults.toi_steps_pow_itpc = -2:0.05:5; % min time : steps : max time to compute power and itpc
defaults.trial_buffered = [-2 5]; % timeband in s including the full trial and pre-trial + post-trial buffers without stimulation
%defaults.lcmv_bandpass_freqs = [(defaults.foi -2.5) (defaults.foi +5)]; %
% lower and upper frequency limits for the bandpass filter to apply before
% the LCMV beamformer for multimodal data (we don't use it for theta)
defaults.backsort_bandpass_freqs = [(defaults.foi-2.5) (defaults.foi+5)]; % lower and upper frequency limits for the bandpass filter to apply before conversion of source-level multimodal data to Hilbert angles (for theta we use [1.5 9] Hz)
defaults.backsort_time_window = [1.0 2.0]; % time window for phase difference estimation (s post stimulus onset)
defaults.baseline = [-1.75 -0.25]; % timeband for baseline correction 
defaults.normalize = 'baseline'; % Normalization approach for all power and ITPC data: 'baseline', 'shuffle', or 'balanced' (see normalize_output())
defaults.phase_condition = '0_180';   % or '90_270'

% Column indices for variables stored in FieldTrip's trialinfo matrix.
% If trialinfo were stored as a cell array of structs instead, these
% values could alternatively be the field names (char).
defaults.phase_trialinfo = 7; % column containing stimulus phase (e.g., 0 or 180 degrees)
defaults.beh_trialinfo = 8; % column containing behavioural outcome (e.g., correct=1, incorrect=0)
defaults.pair_repetitions = true; % if the experiment has repeated presentations of the same pair
defaults.pair_trialinfo = 6; % your pair_id column

% Define permutation parameters
defaults.seed = 0; % default seed for reproducibility (an arbitrary number)
defaults.nperm_beh_std = 100; % number of permutations to compute the standard deviation of accuracy values across bins (trial backsorting)
defaults.n_perm_shuffle = 100; % number of permutations for shuffled normalization
defaults.alpha = 0.05; % standard threshold for statistical significance (e.g., for Rayleigh tests)

% Optional grouping setup (only used if the experiment has groups)
defaults.groups.use_groups = true;     % Enable group-based analyses
defaults.participants_file = fullfile(paths.data.raw, 'participants.csv'); % Path to the BIDS participants.tsv file containing subjects metadata
% must contain at least the columns: participant_id (subject identifier, e.g., sub-01) and group (group label)
defaults.groups.group_column = 'group'; % Name of the column in participants.tsv that defines the subject group

% Maximum frequency of interest for which source-level time courses are plotted
% during sign flipping (in source_reconstruct_multimodal). At low frequencies
% (theta, alpha), one cycle is slow enough (~80-250 ms) to be visible as a
% waveform and useful for checking sign polarity. At higher frequencies
% (beta, gamma), oscillations are too fast to be interpretable in a raw time
% course and the plot adds little diagnostic value.
defaults.plot_timecourse_max_foi = 12; % Hz
defaults.plot_bandpass_freqs = [(defaults.foi-1) (defaults.foi+1)]; % narrow filter for time series visualisation only

%% Setup filenames 

% Define filenames used for all subjects
filenames.digitize = '_elec_pos_trim.pos'; % obtained from Polhemus
filenames.uni.source_power = '_power-source-norm_base_new'; % output of source_reconstruct_unimodal(), one per unimodal condition
filenames.uni.source_itpc = '_itpc-source-norm_base_new'; % output of source_reconstruct_unimodal(), one per unimodal condition
filenames.multi.preproc = '_task-ratings_preprocessed_fs-512.mat'; % this assumes a file with only encoding data, not encoding + recall
filenames.multi.source_ROIs = '_multimodal_sources-flipped_mixed-coords_LeftAud-d-coords.mat';  %'_multimodal_sources-flipped_mixed-coords_LeftAud-d-coords'; % this contains time-series data for each source-level ROI (vis, aud left, aud right)
filenames.multi.filters_ROIs = '_multimodal_lcmv-filters_mixed-coords_LeftAud-d-coords.mat'; % this contains the LCMV filters for each source-level ROI (vis, aud left, aud right)
filenames.elec_aligned = '_elec_ft'; % output of create_subject_headmodels()
filenames.leadfield = '_leadfield'; % output of create_subject_headmodels()
filenames.leadfield_scd = '_leadfield_scd'; % output of source_reconstruct_unimodal()
filenames.uni.aud_source_timeseries = '_aud_unimodal_source_trials.mat'; % output of source_reconstruct_unimodal()
filenames.uni.vis_source_timeseries = '_vis_unimodal_source_trials.mat'; % output of source_reconstruct_unimodal()

% Unimodal task - Option A: single file for all unimodal conditions
% filenames.uni.preproc = '_unimodal_preprocessed_fs-512.mat'; % this assumes all unimodal conditions are in one EEG file

% Option B: different unimodal files per condition
filenames.uni.preproc = struct();
filenames.uni.preproc.aud = '_task-uni_preprocessed_fs-512.mat'; % unimodal sounds recording
filenames.uni.preproc.vis = '_task-ratings_preprocessed_fs-512.mat'; % unimodal videos recording


%% Setup trial & subject codes

% Define trial codes matching those in the data structure field 'trialinfo'
trialcodes.uni.aud = 'all'; % 'all'
trialcodes.uni.vis = 'all';
trialcodes.beh.correct = 1;
trialcodes.beh.incorrect = 0;

% Define subject codes as strings (not char, else they merge into one string)
subject_codes = get_subjects_list(paths.data.raw); % e.g. ["101","102","103"...], or ["con1","con2","exp1"...]


%% Define any exceptions

% Mark exceptions (leave the sub-structures empty if no exceptions occurred)
exceptions.digitize = {}; % subjects for whom any electrodes were wrongly digitized 
% exceptions.digitize = {'3' {'D32'}}; % a cell with column 1 = subject codes as char, and column 2 = one cell per subject with electrode names as char, e.g. {'3' {'D32'}; '10' {'A1','B12'}}

exceptions.conditions = {}; % subjects who lack data in a certain condition
% exceptions.conditions.uni.vis = {'13'}; % fieldname = abbreviated condition name; value = a cell of chars
% exceptions.conditions.uni.blk = {'13'}; % fieldname = abbreviated condition name; value = a cell of chars
% exceptions.conditions.uni.aud = {};


%% Run the source reconstruction pipeline

% Create a headmodel for each subject (interactive user input required)
create_subject_headmodels(paths, filenames, defaults, exceptions, [], subject_codes);

% Source-reconstruct unimodal data (passive - can run in the background)
source_reconstruct_unimodal(paths, filenames, defaults, exceptions, trialcodes, subject_codes, []);

% Get group-level voxels (interactive user input required)
voxel_table = extract_unimodal_group_peak_voxels(paths, filenames, defaults, exceptions, subject_codes);

% If one auditory source is bad, uncomment the line below and set it to
% 'right_only' or 'left_only'. If both sources are good, leave it commented
% out (both hemispheres will be averaged).
% defaults.aud_sources = 'right_only';

% Auto-load voxel_table if not in workspace
if ~exist('voxel_table', 'var') || isempty(voxel_table)
    voxel_table_path = fullfile(paths.outputs.uni, 'unimodal_peak_voxels_group.mat');
    
    if exist(voxel_table_path, 'file')
        fprintf('voxel_table not found in workspace. Loading from disk...\n');
        load(voxel_table_path, 'voxel_table');
        fprintf('voxel_table loaded successfully.\n');
    else
        error('voxel_table not found in workspace or on disk (%s).\nRun extract_unimodal_group_peak_voxels() first.', voxel_table_path);
    end
end

% Source-reconstruct multimodal data and apply sign flipping (interactive user input required)
source_reconstruct_multimodal(paths, filenames, defaults, exceptions, voxel_table, subject_codes);

% Backsort trials; then, visualize grand-average ERPs, phase distributions, and realigned accuracy trends
data_for_stats = backsort_trials_by_phase(paths, filenames, defaults, trialcodes, subject_codes);

