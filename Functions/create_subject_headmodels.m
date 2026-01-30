function create_subject_headmodels(paths, filenames, exceptions, subject_codes, subset)
% CREATE_SUBJECT_HEADMODELS - Compute subject-specific leadfields
% This uses Fieldtrip's default MRI and BEM structures, in the absence of subject-specific MRI scans.
% It requires one file per subject containing digitized electrode positions (e.g., Polhemus Fastrack).
% Electrodes defined by the user as having been wrongly digitized are excluded.
% Each subject's electrode positions are aligned to the Fieldtrip MRI and BEM templates.
% The aligned electrode structure and the computed leadfield are stored as derivative data for further analyses.
%
% Inputs:
%   paths (struct): Study-specific paths, including .fieldtrip.headmodel, .data.raw, .data.derivative
%   filenames (struct): Study-specific filenames, including .digitize, .uni.preproc
%   exceptions (struct): Study-specific exceptions, including .digitize 
%   subject_codes (array of str): One string per subject code, for all study subjects
%   subset (array of str): One string per subject code, for a subset of subjects to analyse
%
% Outputs (saved to disk):
%   ...

%% Prepare default Fieldtrip variables

% Load default fieldtrip variables
defaults.mri = load(fullfile(paths.fieldtrip.headmodel, 'standard_mri'), 'mri'); % MRI template, in mm
defaults.vol = load(fullfile(paths.fieldtrip.headmodel, 'standard_bem'), 'vol'); % volume conduction template, in mm

% Biosemi electrode layout
cfg = [];
cfg.layout='biosemi128';
defaults.lay = ft_prepare_layout(cfg, []); 

% Define the fiducial locations marked in the MRI and warp them onto the BEM
% TODO: Check where these exact coordinates came from
% TODO: Confirm if they are the most appropriate
vox.nas   = [92 210 35];     % approximate nasion position, Same result by Viktor
vox.lpa   = [9 112 26];      % approximate lpa position, Viktor: [7 104 16], Laura: [9 112 26]
vox.rpa   = [175 112 26];    % approximate rpa position, Viktor: [174 104 16], Laura: [175 112 26]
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
    paths_subj.raw.eeg = fullfile(paths.data.raw, ['sub-' subj_code], 'eeg\');
    paths_subj.derivative.eeg = fullfile(paths.data.derivative, ['sub-' subj_code], 'eeg\');

    % Load the file containing individually digitized electrode positions
    filename_subj_digitize = [paths_subj.raw.eeg, 'sub-', subj_code, filenames.digitize]; 
    elec_cm = ft_read_sens(filename_subj_digitize); % this subject's digitized electrode structure, in cm
    elec_mm = ft_convert_units(elec_cm, 'mm'); % Match elec units to vol units

    % Ensure elec labels match layout labels
    elec_mm.label(1:128,1) = defaults.lay.label(1:128);
    elec_mm.label{129} = 'Nasion'; % compatibility


    %% Exception: remove wrongly digitized electrodes from the elec structure

    % If any were flagged at all / for this subject
    if ~isempty(exceptions.digitize) && any(strcmp(subj_code, exceptions.digitize(:,1)))

        idx_except_subj = cellfun(@(x)isequal(x,subj_code), exceptions.digitize(:,1)); % row index of the cell for this subject
        electrodes_to_remove = exceptions.digitize(idx_except_subj,2); 
        electrodes_to_remove = electrodes_to_remove{1,1}; % extract cell

        fprintf('\nEXCEPTION - subj %s: removing %d wrongly digitized electrodes\n', subj_code, numel(electrodes_to_remove));

        for i = numel(electrodes_to_remove)
            label_bad_electrode = electrodes_to_remove(i); 
            idx_bad_electrode = strcmpi(elec_mm.label, label_bad_electrode);

            if any(idx_bad_electrode)
                elec_mm.label(idx_bad_electrode)    = [];
                elec_mm.chanpos(idx_bad_electrode,:)= [];
                if isfield(elec,'elecpos') && ~isempty(elec_mm.elecpos)
                    elec_mm.elecpos(idx_bad_electrode,:) = [];
                end
            end
        end

    end


    %% Align electrode structure to the BEM

    cfg             = [];
    cfg.method      = 'fiducial'; %'template';
    cfg.target      = bem_fid; % defined above, same for all subjects
    cfg.elec        = elec_mm;
    cfg.fiducial    = {'Nasion', 'LPA', 'RPA'}; 
    elec_aligned_fiducials = ft_electroderealign(cfg);

    % Plot the aligned MRI fiducials and the digitized electrodes
    % TODO: Understand why for some subjects, the elec_aligned seems tiny compared to the fiducial positions
    figure;
    ft_plot_mesh(bem_fid.elecpos,'vertexcolor','green', 'vertexmarker','o'); % plot fiducials in green
    ft_plot_mesh(elec_aligned_fiducials.chanpos,'vertexcolor','red','vertexmarker','o') % plot the re-aligned electrodes in red
    ft_plot_mesh(defaults.vol.vol.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05); % add the mesh in grey


    %% Interactively align the electrodes to the BEM

    % TODO: Understand if this step is necessary, as it adds variability. The next step aligns the electrodes automatically
    cfg           = [];
    cfg.method    = 'interactive';
    cfg.elec      = elec_aligned_fiducials;
    cfg.headshape = defaults.vol.vol.bnd(1);
    elec_aligned_manual	= ft_electroderealign(cfg);


    %% Project the electrodes to the head surface

    % TODO: Understand if this step is correct, as it seems to remove the individual head shape?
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
    % TODO: can this step be avoided by scaling the gridpoints to mm, or keeping everything in cm?
    vol_cm = ft_convert_units(defaults.vol.vol,'cm');
    elec_ft_cm = ft_convert_units(elec_ft,'cm'); 

    % Define the gridpoints
    % TODO: understand why these exact values
    cfg              = [];
    cfg.grid.xgrid   = -7 : 1 : 7;
    cfg.grid.ygrid   = -10 : 1 : 7;
    cfg.grid.zgrid   = -6 : 1 : 8;
    cfg.headmodel    = vol_cm;
    cfg.elec         = elec_ft_cm;
    grid_sourcemodel = ft_prepare_sourcemodel(cfg);

    % Optional: visualize modeled gridpoints inside the brain
%     figure;
%     ft_plot_mesh(grid.pos(grid_sourcemodel.inside,:))
%     ft_plot_mesh(vol_cm.bnd(1), 'facecolor',[0.2 0.2 0.2], 'facealpha', 0.3, 'edgecolor', [1 1 1], 'edgealpha', 0.05);
%     ft_plot_mesh(vol_cm.bnd(2),'edgecolor','none','facealpha',0.4);
%     ft_plot_mesh(vol_cm.bnd(3),'edgecolor','none','facecolor',[0.4 0.6 0.4],'facealpha',0.6);


    %% Load unimodal preprocessed data

    load([paths_subj.derivative.eeg 'sub-' subj_code filenames.uni.preproc], 'preproc_data');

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
    cfg.elec         = elec_ft_cm;
    cfg.channel      = preproc_data.label;  % explicit, to lock ordering
    grid             = ft_prepare_leadfield(cfg, preproc_data); % TODO: rename this variable to 'leadfield'?


    %% Save subject-specific variables
    save([paths_subj.derivative.eeg 'sub-' subj_code '_elec_ft_cm'], 'elec_ft_cm')
    save([paths_subj.derivative.eeg 'sub-' subj_code '_grid'], 'grid')
    save([paths_subj.derivative.eeg 'sub-' subj_code '_vol'], 'vol_cm') % TODO: confirm that this is the same for all subjects; if so, don't store, but reload from template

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