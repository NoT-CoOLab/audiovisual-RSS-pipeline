%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN.M - Main script for the audiovisual RSS pipeline
%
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
% restoredefaultpath; % this removes all custom paths added by the user

% TODO: Define project-specific paths
paths.project_folder = ''; % e.g. '/home/username/my-project' or 'C:\Projects\my-project'
paths.code = fullfile(paths.project_folder, 'code'); % contains this script and all functions called by it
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

% TODO: Set this to the location of the Circular Statistics Toolbox.
% Available at: https://uk.mathworks.com/matlabcentral/fileexchange/10676
% Leave empty ('') if it is already on your MATLAB path.
paths.circstats = 'C:\\MathWorks\MATLAB Add-Ons\Collections\Circular Statistics Toolbox (Directional Statistics)';
if ~isempty(paths.circstats)
    addpath(paths.circstats);
end


%% Setup defaults

% Load default Fieldtrip variables
defaults.mri = load(fullfile(paths.fieldtrip.headmodel, 'standard_mri'), 'mri'); % MRI template, in mm
defaults.vol = load(fullfile(paths.fieldtrip.headmodel, 'standard_bem'), 'vol'); % boundary element model, in mm
cfg = []; cfg.layout='biosemi128'; defaults.lay = ft_prepare_layout(cfg, []); clearvars cfg;
defaults.atlas = ft_read_atlas(fullfile(paths.project_folder,'template','ROI_MNI_V4.nii'), 'format', 'aal', 'labelfile', fullfile(paths.project_folder,'template','ROI_MNI_V4.txt'));

% Define gridpoints for the sourcemodel in cm - this includes more gridpoints than when creating in mm
defaults.grid.xgrid = -7 : 1 : 7;
defaults.grid.ygrid = -10 : 1 : 7;
defaults.grid.zgrid = -6 : 1 : 8;

% Define fiducials as MRI coordinates
% Note: use ft_sourceplot([], defaults.mri.mri) to check the positions yourself (click on the fiducial points)
% As long as these values are used consistently, it's fine, because we're realigning the electrodes interactively based on the
% fiducials anyway. This is just a first approximation. 
defaults.vox.nas   = [92 210 35];     
defaults.vox.lpa   = [9 112 26];     
defaults.vox.rpa   = [175 112 26];    
defaults.vox.trans = defaults.mri.mri.transform;   % mri transformation matrix

% Define default times (in seconds) and frequencies (in Hz) of interest for
% this study:

% TODO: Set defaults.foi to your stimulation frequency (Hz).
% The value below was used in Hainke, Neumaier et al. (2026); change as needed.
defaults.foi = 40.0; % exact frequency of interest = frequency of stimulation; e.g., defaults.foi = 40.0;
defaults.foi_band = [(defaults.foi-0.5) (defaults.foi+0.5)]; % narrow band around the frequency of interest to average over
defaults.foi_steps_pow_itpc = (defaults.foi-1):0.5:(defaults.foi+1); % min freq : steps : max freq to compute power and itpc
defaults.lcmv_bandpass_freqs = [(defaults.foi -17.5) (defaults.foi +17.5)]; % lower and upper frequency limits for the bandpass filter to apply before the LCMV beamformer for multimodal data
defaults.backsort_bandpass_freqs = [(defaults.foi-2.5) (defaults.foi+2.5)]; % lower and upper frequency limits for the bandpass filter to apply before conversion of source-level multimodal data to Hilbert angles

% TODO: Adjust all time parameters to match your trial structure.
% The values below were used in Hainke, Neumaier et al. (2026), reflecting a
% 7-second stimulation epoch with 2 s pre- and 2 s post-trial buffers,
% onset at t = 0. Change as needed.
defaults.toi_band = [0.75 2.75]; % narrow band around the time of interest to average over
defaults.toi_steps_pow_itpc = -2:0.05:4; % min time : steps : max time to compute power and itpc
defaults.trial_buffered = [-2 4]; % timeband in s including the full trial and pre-trial + post-trial buffers without stimulation
defaults.backsort_time_window = [0.5 2.5]; % time window for phase difference estimation (s post stimulus onset)
defaults.baseline = [-1.75 -0.25]; % timeband for baseline correction 

% Define processing options
defaults.normalize = 'baseline'; % Normalization approach for all power and ITPC data: 'baseline', 'shuffle', or 'balanced' (see normalize_output())
defaults.filter_uni = false; % boolean false/true: apply bandpass filter before beamformer in unimodal source localization? 
defaults.phase_condition = '90_270'; % phases of interest; can be 0_180 or 90_270

% Define permutation parameters
defaults.seed = 0; % default seed for reproducibility (an arbitrary number)
defaults.nperm_beh_std = 100; % number of permutations to compute the standard deviation of accuracy values across bins (trial backsorting)
defaults.n_perm_shuffle = 100; % number of permutations for shuffled normalization
defaults.alpha = 0.05; % standard threshold for statistical significance (e.g., for Rayleigh tests)


%% Setup filenames 

% Define filenames used for all subjects
filenames.digitize = '_elec_pos_trim.pos'; % obtained from Polhemus
filenames.uni.preproc = '_unimodal_preprocessed'; % this assumes all unimodal conditions are in one EEG file
filenames.uni.source_power = '_power-source-norm'; % output of source_reconstruct_unimodal(), one per unimodal condition
filenames.uni.source_itpc = '_itpc-source-norm'; % output of source_reconstruct_unimodal(), one per unimodal condition
filenames.multi.preproc = '_multimodal-encoding_preprocessed'; % this assumes a file with only encoding data, not encoding + recall
filenames.multi.source_ROIs = '_multimodal_sources-flipped'; % this contains time-series data for each source-level ROI (vis, aud left, aud right), after sign-flipping
filenames.elec_aligned = '_elec-mm'; % output of create_subject_headmodels()
filenames.leadfield = '_leadfield-mm'; % output of create_subject_headmodels()
filenames.leadfield_scd = '_leadfield-scd'; % output of source_reconstruct_unimodal()


%% Setup trial & subject codes

% TODO: Define trial codes matching those in the data structure field 'trialinfo'
trialcodes.uni.aud = 1;
trialcodes.uni.vis = 2;
trialcodes.uni.blk = 3;
trialcodes.beh.correct = 1;
trialcodes.beh.incorrect = 0;

% Column indices for variables stored in FieldTrip's trialinfo matrix.
% If trialinfo were stored as a cell array of structs instead, these
% values could alternatively be field names (char); change as needed.
defaults.phase_trialinfo = 7;     % column containing stimulus phase (e.g., 0 or 180 degrees)
defaults.beh_trialinfo   = 8;     % column containing behavioural outcome (correct = 1, incorrect = 0)

% If your experiment includes repeated presentations of the same stimulus pair,
% set pair_repetitions to true and specify the trialinfo column that contains
% a unique identifier for each pair (used to group repeated trials together).
defaults.pair_repetitions = true; % set to false if each stimulus pair is presented only once
defaults.pair_trialinfo   = 6;    % column containing the unique stimulus pair ID

% Define subject codes based on a directory with one subfolder per participant
% Note: the subfolders should be named exactly as the participant codes (e.g., 'sub-1', or 'con101'); each such folder must
% include a subfolder named 'eeg' (following BIDS convention)
subject_codes = get_subjects_list(paths.data.derivative);

%% Define any exceptions

% TODO: Mark exceptions (leave the sub-structures empty if no exceptions occurred)
exceptions.digitize = {}; % subjects for whom any electrodes were wrongly digitized 
% e.g.:
% exceptions.digitize = {'sub-3' {'D32'}}; % a cell with column 1 = subject codes as char, and column 2 = one cell per subject with electrode names as char, e.g. {'3' {'D32'}; '10' {'A1','B12'}}

exceptions.conditions = {}; % subjects who lack data in a certain condition
% e.g.:
%exceptions.conditions.uni.vis = {'sub-13'}; % fieldname = abbreviated condition name; value = a cell of chars
%exceptions.conditions.uni.blk = {'sub-13'}; % fieldname = abbreviated condition name; value = a cell of chars
%exceptions.conditions.uni.aud = {};


%% Run the source reconstruction pipeline

% Create a headmodel for each subject (interactive user input required)
create_subject_headmodels(paths, filenames, defaults, exceptions, trialcodes, subject_codes);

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


