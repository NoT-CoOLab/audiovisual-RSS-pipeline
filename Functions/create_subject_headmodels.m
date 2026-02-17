function create_subject_headmodels(paths, filenames, defaults, exceptions, subject_codes, subset)
% CREATE_SUBJECT_HEADMODELS - Compute subject-specific leadfields
% This uses Fieldtrip's default MRI and BEM structures, in the absence of subject-specific MRI scans.
% It requires one file per subject containing digitized electrode positions (e.g., Polhemus Fastrack).
% Electrodes defined by the user as having been wrongly digitized are excluded.
% Each subject's electrode positions are aligned to the Fieldtrip MRI and BEM templates.
% The aligned electrode structure and the computed leadfield are stored as derivative data for further analyses.
%
% Inputs:
%   paths (struct): Study-specific paths, including .fieldtrip.headmodel, .data.raw, .data.derivative
%   filenames (struct): Study-specific filenames, including .digitize, .uni.preproc, .leadfield, .elec_aligned
%   defaults (struct): Default Fieldtrip variables including .mri, .vol, .lay, .grid
%   exceptions (struct): Study-specific exceptions, including .digitize 
%   subject_codes (array of str): One string per subject code, for all study subjects
%   subset (array of str): One string per subject code, for a subset of subjects to analyse. If empty, defaults to subject_codes
%
% Outputs (saved to disk):
%   elec_ft (struct): Each subject's electrode structure aligned to the headmodel
%   grid (struct): Each subject's leadfield used for source reconstruction


%% Prepare default Fieldtrip variables

% Define the fiducial locations marked in the MRI and warp them onto the BEM
% ft_sourceplot([], defaults.mri.mri) % use this to check the positions yourself (click on the fiducial points)
% As long as these values are used consistently, it's fine, because we're realigning the electrodes interactively based on the
% fiducials anyway. This is just a first approximation. I (LH) did not find standard Fieldtrip values for this  
vox.nas   = [92 210 35];     % approximate nasion position, Same result by Viktor
vox.lpa   = [9 112 26];      % approximate lpa position, Viktor: [7 104 16]
vox.rpa   = [175 112 26];    % approximate rpa position, Viktor: [174 104 16]
vox.trans = defaults.mri.mri.transform;   % mri transformation matrix

% Warp fiducial locations onto the Boundary Element Model (BEM)
head.nas  = ft_warp_apply(vox.trans, vox.nas, 'homogenous'); % Nasion warped onto BEM
head.lpa  = ft_warp_apply(vox.trans, vox.lpa, 'homogenous'); % LPA warped onto BEM
head.rpa  = ft_warp_apply(vox.trans, vox.rpa, 'homogenous'); % RPA warped onto BEM
bem_fid.elecpos = [head.nas; head.lpa; head.rpa];
bem_fid.label   = {'Nasion', 'LPA', 'RPA'};
bem_fid.unit    = 'mm';


%% Process subjects

% Select a subset of subjects if specified
if isempty(subset)
    subjects_to_process = subject_codes;
else
    subjects_to_process = subset;
end

% To catch any errors
subjects_failed = [];

for s = subjects_to_process

    try

    %% Load data

    % Subject-specific input paths
    subj_code = char(s); % Get subject code as a char for compatibility with filenames
    paths_subj.raw.eeg = fullfile(paths.data.raw, subj_code, 'eeg');
    paths_subj.derivative.eeg = fullfile(paths.data.derivative, subj_code, 'eeg');

    % Load the file containing individually digitized electrode positions
    filename_subj_digitize = fullfile(paths_subj.raw.eeg, [subj_code, filenames.digitize]); 
    elec_cm = ft_read_sens(filename_subj_digitize); % this subject's digitized electrode structure, in cm
    elec_mm = ft_convert_units(elec_cm, 'mm'); % Match elec units to vol units

    % Ensure elec labels match layout labels
    elec_mm.label(1:128,1) = defaults.lay.label(1:128);
    elec_mm.label{129} = 'Nasion'; % compatibility

    % Exception: remove wrongly digitized electrodes from the elec structure, if any
    elec_mm = handle_exception_digitize(exceptions, subj_code, elec_mm);


    %% Align electrode structure to the BEM

    cfg             = [];
    cfg.method      = 'fiducial'; %'template';
    cfg.target      = bem_fid; % defined above, same for all subjects
    cfg.elec        = elec_mm;
    cfg.fiducial    = {'Nasion', 'LPA', 'RPA'}; 
    elec_aligned_fiducials = ft_electroderealign(cfg);

    % Plot the aligned MRI fiducials and the digitized electrodes
    figure;
    ft_plot_mesh(bem_fid.elecpos,'vertexcolor','green', 'vertexmarker','o'); % plot fiducials in green
    ft_plot_mesh(elec_aligned_fiducials.chanpos,'vertexcolor','red','vertexmarker','o') % plot the re-aligned electrodes in red
    ft_plot_mesh(defaults.vol.vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05); % add the mesh in grey


    %% Interactively align the electrodes to the BEM

    cfg           = [];
    cfg.method    = 'interactive';
    cfg.elec      = elec_aligned_fiducials;
    cfg.headshape = defaults.vol.vol.bnd(1);
    elec_aligned_manual	= ft_electroderealign(cfg);


    %% Project the electrodes to the head surface

    cfg = [];
    cfg.method           = 'project';
    cfg.elec             = elec_aligned_manual;
    cfg.headshape        = defaults.vol.vol.bnd(1);
    cfg.tolerance        = 5;              % mm search radius
    cfg.projectpreferred = 'surface';
    elec_aligned_snapped = ft_electroderealign(cfg);

    % Plot the re-aligned electrodes
    figure;
    ft_plot_mesh(elec_aligned_snapped.chanpos,'vertexcolor','red','vertexmarker','o') % plot aligned electrodes in red
    ft_plot_mesh(defaults.vol.vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);

    elec_ft = elec_aligned_snapped; % the 'final' electrode structure (fully aligned)


    %% Prepare the subject-specific grid used for source reconstruction

    % Convert to cm to match gridpoints
    % TODO (@Danying): Can we do this in mm, or is there a reason to use cm? 
    % The default mri, default vol, and beamformer use mm. It would be nicer to have all in one unit.
    % The implementation is easy; the question is whether that breaks anything down the line, as the leadfields' unit also changes
    vol_cm = ft_convert_units(defaults.vol.vol,'cm');
    elec_ft = ft_convert_units(elec_ft,'cm'); 

    % Define the gridpoints
    cfg              = [];
    cfg.grid.xgrid   = defaults.grid.grid.xgrid; % -7 : 1 : 7;
    cfg.grid.ygrid   = defaults.grid.grid.ygrid; % -10 : 1 : 7;
    cfg.grid.zgrid   = defaults.grid.grid.zgrid; % -6 : 1 : 8;
    cfg.headmodel    = vol_cm;
    cfg.elec         = elec_ft;
    grid_sourcemodel = ft_prepare_sourcemodel(cfg);

    % Optional: visualize modeled gridpoints inside the brain
    % figure;
    % ft_plot_mesh(grid_sourcemodel.pos(grid_sourcemodel.inside,:))
    % ft_plot_mesh(vol_cm.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);
    % ft_plot_mesh(vol_cm.bnd(2),'edgecolor','none','facealpha',0.4);
    % ft_plot_mesh(vol_cm.bnd(3),'edgecolor','none','facecolor',[0.4 0.6 0.4],'facealpha',0.6);


    %% Load unimodal preprocessed data

    load(fullfile(paths_subj.raw.eeg, [subj_code filenames.uni.preproc]), 'preproc_data');

    % Exception: remove wrongly digitized electrodes from the preproc_data structure as well
    if ~isempty(exceptions.digitize) && any(strcmp(subj_code, exceptions.digitize(:,1)))
        cfg = []; 
        cfg.channel = setdiff(preproc_data.label, electrodes_to_remove);
        preproc_data = ft_selectdata(cfg, preproc_data);
    end


    %% Prepare the leadfield
    cfg              = [];
    cfg.grid         = grid_sourcemodel; 
    cfg.vol          = vol_cm;
    cfg.elec         = elec_ft;
    cfg.channel      = preproc_data.label;  % explicit, to lock ordering
    grid             = ft_prepare_leadfield(cfg, preproc_data); 


    %% Save subject-specific variables
    output_dir = fullfile(paths_subj.derivative.eeg);
    [~] = setup_dir(output_dir, false);
    save(fullfile(output_dir, [subj_code filenames.elec_aligned]), 'elec_ft') 
    save(fullfile(output_dir, [subj_code filenames.leadfield]), 'grid')

    fprintf('\n✅ Subj %s processed successfully.\n', subj_code)

    catch 
        subjects_failed = [subjects_failed s];
    end

end

if ~isempty(subjects_failed)
    fprintf('\n⚠ WARNING: The code failed for the following subjects:\n')
    for s = subjects_failed
        fprintf('\nSubj %s\n', s);
    end
else
    fprintf('\n✅ All selected subjects processed successfully\n')
end

end