function create_subject_headmodels(paths, filenames, defaults, exceptions, trialcodes, subjects_to_process)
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
%   defaults (struct): Default project parameters including .vol, .lay, .grid, .vox
%   exceptions (struct): Study-specific exceptions, including .digitize 
%   subjects_to_process (array of str): One string per subject code, for all study subjects (subject_codes) or a subset of subjects to analyse
%
% Outputs (saved to disk):
%   elec_ft (struct): Each subject's electrode structure aligned to the headmodel
%   grid (struct): Each subject's leadfield used for source reconstruction


%% Prepare default Fieldtrip variables

% Warp fiducial locations marked in the MRI onto the Boundary Element Model (BEM)
vox = defaults.vox;
head.nas  = ft_warp_apply(vox.trans, vox.nas, 'homogenous'); % Nasion warped onto BEM
head.lpa  = ft_warp_apply(vox.trans, vox.lpa, 'homogenous'); % LPA warped onto BEM
head.rpa  = ft_warp_apply(vox.trans, vox.rpa, 'homogenous'); % RPA warped onto BEM
bem_fid.elecpos = [head.nas; head.lpa; head.rpa];

bem_fid.label   = {'Nasion', 'LPA', 'RPA'};
bem_fid.unit    = 'mm';


%% Process subjects

% To catch any errors
subjects_failed = [];

for s = 1:length(subjects_to_process)

%     try

    %% Load data

    % Subject-specific input paths
    subj_code = subjects_to_process{s}; % Get subject code as a char for compatibility with filenames

    paths_subj.raw.eeg = fullfile(paths.data.raw, subj_code, 'eeg');
    paths_subj.derivative.eeg = fullfile(paths.data.derivative, subj_code, 'eeg');

    % Checks if the derivative folder exists for this subject; if not, creates it
    [~] = setup_dir(paths_subj.derivative.eeg, false);

    % Load for subject if already processed
    elec_out = fullfile(paths_subj.derivative.eeg, [subj_code filenames.elec_aligned '.mat']);
    lf_out   = fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield '.mat']);

    if exist(elec_out, 'file') && exist(lf_out, 'file')
%         fprintf('\n⏭ %s already processed (found elec + leadfield). Skipping.\n', subj_code);
%         continue
        load(elec_out, 'elec_ft');
%         load(lf_out, 'grid');
    end

%     % Load the file containing individually digitized electrode positions
%     filename_subj_digitize = fullfile(paths_subj.raw.eeg, [subj_code, filenames.digitize]); 
%     elec_cm = ft_read_sens(filename_subj_digitize); % this subject's digitized electrode structure, in cm
%     elec_mm = ft_convert_units(elec_cm, 'mm'); % Match elec units to vol units
% 
%     % Ensure elec labels match layout labels (Note: this assumes a Biosemi 128-ch layout)
%     elec_mm.label(1:128,1) = defaults.lay.label(1:128);
%     elec_mm.label{129} = 'Nasion'; % compatibility
% 
%     % Exception: remove wrongly digitized electrodes from the elec structure, if any
%     [elec_mm, electrodes_to_remove] = handle_exception_digitize(exceptions, subj_code, elec_mm);
% 
% 
%     %% Align electrode structure to the BEM
% 
%     cfg             = [];
%     cfg.method      = 'fiducial'; %'template';
%     cfg.target      = bem_fid; % defined above, same for all subjects
%     cfg.elec        = elec_mm;
%     cfg.fiducial    = {'Nasion', 'LPA', 'RPA'}; 
%     elec_aligned_fiducials = ft_electroderealign(cfg);
% 
%     % Plot the aligned MRI fiducials and the digitized electrodes
%     figure;
%     ft_plot_mesh(bem_fid.elecpos,'vertexcolor','green', 'vertexmarker','o'); % plot fiducials in green
%     ft_plot_mesh(elec_aligned_fiducials.chanpos,'vertexcolor','red','vertexmarker','o') % plot the re-aligned electrodes in red
%     ft_plot_mesh(defaults.vol.vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05); % add the mesh in grey
% 
% 
%     %% Interactively align the electrodes to the BEM
% 
%     cfg           = [];
%     cfg.method    = 'interactive';
%     cfg.elec      = elec_aligned_fiducials;
%     cfg.headshape = defaults.vol.vol.bnd(1);
%     elec_aligned_manual	= ft_electroderealign(cfg);
% 
% 
%     %% Project the electrodes to the head surface
% 
%     cfg = [];
%     cfg.method           = 'project';
%     cfg.elec             = elec_aligned_manual;
%     cfg.headshape        = defaults.vol.vol.bnd(1);
%     cfg.tolerance        = 5;              % mm search radius
%     cfg.projectpreferred = 'surface';
%     elec_aligned_snapped = ft_electroderealign(cfg);
% 
%     % Plot the re-aligned electrodes
%     figure;
%     ft_plot_mesh(elec_aligned_snapped.chanpos,'vertexcolor','red','vertexmarker','o') % plot aligned electrodes in red
%     ft_plot_mesh(defaults.vol.vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);
%     saveas(gcf, fullfile(paths.outputs.headmodel, [subj_code '_elec-aligned.fig'])); % save as matlab figure for interactive rotation
% 
%     elec_ft = elec_aligned_snapped; % the 'final' electrode structure (fully aligned)


    %% Prepare the subject-specific grid used for source reconstruction

%     % Convert to cm to match gridpoints
%     vol_cm = ft_convert_units(defaults.vol.vol,'cm');
%     elec_ft = ft_convert_units(elec_ft,'cm'); 
% 
%     % Define the gridpoints
%     cfg              = [];
%     cfg.grid.xgrid   = defaults.grid.grid.xgrid; % -7 : 1 : 7;
%     cfg.grid.ygrid   = defaults.grid.grid.ygrid; % -10 : 1 : 7;
%     cfg.grid.zgrid   = defaults.grid.grid.zgrid; % -6 : 1 : 8;
%     cfg.headmodel    = vol_cm;
%     cfg.elec         = elec_ft;
%     grid_sourcemodel = ft_prepare_sourcemodel(cfg);

    % Optional: visualize modeled gridpoints inside the brain
    % figure;
    % ft_plot_mesh(grid_sourcemodel.pos(grid_sourcemodel.inside,:))
    % ft_plot_mesh(vol_cm.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);
    % ft_plot_mesh(vol_cm.bnd(2),'edgecolor','none','facealpha',0.4);
    % ft_plot_mesh(vol_cm.bnd(3),'edgecolor','none','facecolor',[0.4 0.6 0.4],'facealpha',0.6);


    %% Load unimodal preprocessed data
    if isstruct(filenames.uni.preproc)
        load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.uni.preproc.vis]), 'preproc_data'); % Handle case where separate unimodal files exist (e.g., aud and vis)
    else
        load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.uni.preproc]), 'preproc_data');
    end

    % Exception: remove wrongly digitized electrodes from the preproc_data structure as well
    if ~isempty(exceptions.digitize) && any(strcmp(subj_code, exceptions.digitize(:,1)))
        electrodes_to_remove = {'D32'}; % TEMP
        cfg = []; 
        cfg.channel = setdiff(preproc_data.label, electrodes_to_remove);
        preproc_data = ft_selectdata(cfg, preproc_data);
    end


%     %% Prepare the leadfield
%     cfg              = [];
%     cfg.grid         = grid_sourcemodel; 
%     cfg.vol          = vol_cm;
%     cfg.elec         = elec_ft;
%     cfg.channel      = preproc_data.label;  % explicit, to lock ordering
%     grid             = ft_prepare_leadfield(cfg, preproc_data); 
% 
% 
%     %% Save subject-specific variables
%     save(fullfile(paths_subj.derivative.eeg, [subj_code filenames.elec_aligned]), 'elec_ft') 
%     save(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield]), 'grid')
% 
%     fprintf('\n✅ %s processed successfully.\n', subj_code)


%% Test: compute leadfield in mm

    % Convert to cm to match gridpoints
    vol_mm = defaults.vol.vol;
    elec_ft_mm = ft_convert_units(elec_ft,'mm'); 

    % Define the gridpoints
    cfg              = [];
    cfg.grid.xgrid   = defaults.grid.grid.xgrid *10; 
    cfg.grid.ygrid   = defaults.grid.grid.ygrid *10; 
    cfg.grid.zgrid   = defaults.grid.grid.zgrid *10;
    cfg.headmodel    = vol_mm;
    cfg.elec         = elec_ft_mm;
    grid_sourcemodel_mm = ft_prepare_sourcemodel(cfg);

    % Prepare the leadfield
    cfg              = [];
    cfg.grid         = grid_sourcemodel_mm; 
    cfg.vol          = vol_mm;
    cfg.elec         = elec_ft_mm;
    cfg.channel      = preproc_data.label;  % explicit, to lock ordering
    grid_mm          = ft_prepare_leadfield(cfg, preproc_data); 
    grid = grid_mm; 
    save(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield '-mm']), 'grid')

    % NOTE: the leadfield values are 2 orders of magnitude smaller than in grid (cm)!

    
    %% Quick P1 ERP source localization check after electrode alignment
    % TODO (@Danying): Could you check if this part is correct and a valid sanity-check for the headmodels?
    % We tried with LCMV but something was off
%     if ~isstruct(filenames.uni.preproc)
%         cfg = [];
%         cfg.trials = find(cell2mat(cellfun(@(x) isequal(x.condition, trialcodes.uni.vis), preproc_data.trialinfo, 'UniformOutput', false))); % select visual
%         preproc_data = ft_selectdata(cfg, preproc_data);
%     end
%     qc_headmodel_p1(paths, subj_code, preproc_data, defaults, elec_ft, grid, grid_sourcemodel, vol_cm);
    

%     catch ME
%         subjects_failed = [subjects_failed string(subj_code)];
%         fprintf('\n❌ %s failed: %s\n', subj_code, ME.message);
%     end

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