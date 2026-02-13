function source_reconstruct_multimodal(paths, filenames, defaults, exceptions, foi, voxel_table, subject_codes, subset)
% SOURCE_RECONSTRUCT_MULTIMODAL - Reconstruct multimodal data at the source level
% This loads data from create_subject_headmodels() and extract_unimodal_group_peak_voxels()
% to reconstruct multimodal encoding data at the three source ROIs (auditory left/right and visual).
% Time-series data for all trials at those sources are stored, along with the topoplots of the spatial filters before and
% after manual sign flipping.
%
% Inputs:
%   paths (struct): Study-specific paths, including .fieldtrip.headmodel, .data.derivative
%   filenames (struct): Study-specific filenames, including .elec_aligned, .leadfield, .leasfield_sl, .multi.preproc, .multi.source_ROIs
%   defaults (struct): Default Fieldtrip variables including .lay
%   exceptions (struct): Study-specific exceptions, including .digitize
%   foi (double): The frequency of interest, usually the stimulation frequency
%   voxel_table (table): Output of extract_unimodal_group_peak_voxels()
%   subject_codes (array of str): One string per subject code, for all study subjects
%   subset (array of str): One string per subject code, for a subset of subjects to analyse. If empty, defaults to subject_codes
%
% Outputs (saved to disk):
%    source_ROI* (struct): One struct per ROI; trial-level time series data reconstructed at each identified ROI


%% Create output directories for subject-level plots

% Before sign flip
paths.outputs.multi_before_flip = setup_dir(fullfile(paths.outputs.multi, 'sign-flipping', 'before-flip'), true); % 'true' -> new folder for today's date

% After sign flip
paths.outputs.multi_after_flip = setup_dir(fullfile(paths.outputs.multi, 'sign-flipping', 'after-flip'), true); 


%% Process selected subjects

% Select a subset of subjects if specified
if isempty(subset)
    subjects_to_process = subject_codes;
else
    subjects_to_process = subset;
end

% To catch any errors
subjects_failed = [];


%% Loop through subjects

for s = subjects_to_process

    try

        %% Load data

        % Subject-specific input paths
        subj_code = char(s); % Get subject code as a char for compatibility with filenames
        paths_subj.derivative.eeg = fullfile(paths.data.derivative, ['sub-' subj_code], 'eeg\');

        % Load outputs from source_reconstruct_unimodal()
        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.elec_aligned], 'elec_ft');
        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.leadfield], 'grid');
        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.leadfield_sl], 'grid_sl');

        % Load preprocessed data for multimodal encoding
        preproc_data = load([paths_subj.derivative.eeg 'sub-' subj_code filenames.multi.preproc]); % filenames.multi.preproc must refer to encoding data only!
        fieldname_data = fieldnames(preproc_data);
        preproc_data = preproc_data.(fieldname_data{1}); % handle potentially different names of the stored variable

        % Exception: remove wrongly digitized electrodes from the data structure, if any
        preproc_data = handle_exception_digitize(exceptions, subj_code, preproc_data);

        % Get (remaining) nr of channels
        nr_channels = numel(preproc_data.label);


        %% Bandpass-filter the data in case of a gamma-band stimulation frequency
        % TODO: @Ele, what's your approach for theta? with/without bandpass filter and if so, which bandwidth?

        if foi > 30
            half_bandwith_Hz = 17.5;
            cfg = [];
            cfg.bpfilter = 'yes';
            cfg.bpfreq = [(foi-half_bandwith_Hz) (foi+half_bandwith_Hz)];
            cfg.bpfilttype = 'fir';
            preproc_data_fil = ft_preprocessing(cfg,preproc_data);
        end


        %% Reconstruct data at auditory ROIs
        % TODO (@Danying): Why is the beamformer used differently in unimodal & multimodal auditory?
        % In multimodal only, A) hemispheres are separated before LCMV, and B) bandpass-filtered SCD data are used to create the 
        % beamformer filters before they are applied to unfiltered preproc_data

        % Apply Laplacian transformation to preprocessed multimodal data, with/without bandpass filter
        cfg = [];
        cfg.method = 'finite';
        cfg.elec = ft_convert_units(elec_ft,'mm');
        scd = ft_scalpcurrentdensity(cfg,preproc_data); % for final output
        scd_fil = ft_scalpcurrentdensity(cfg,preproc_data_fil); % to enhance beamformer

        % Beamformer - left hemisphere
        subset_left = defaults.lay.pos(1:nr_channels,1)<=0;
        [source_trials_aud_left, filters_aud_left] = beamformer(scd, scd_fil, elec_ft, grid_sl, defaults.vol.vol, subset_left);

        % Beamformer - right hemisphere
        subset_right = defaults.lay.pos(1:nr_channels,1)>=0;
        [source_trials_aud_right, filters_aud_right] = beamformer(scd, scd_fil, elec_ft, grid_sl, defaults.vol.vol, subset_right);

        % Get reconstructed multimodal time-series data at the left aud ROI voxel
        cfg = [];
        cfg.channel = sum(grid_sl.inside(1:voxel_table.Voxel_Left)); % previously identified group level peak voxel (aud left)
        source_ROI_aud_left = ft_selectdata(cfg, source_trials_aud_left);

        % Get reconstructed multimodal time-series data at the right aud ROI voxel
        cfg = [];
        cfg.channel = sum(grid_sl.inside(1:voxel_table.Voxel_Right)); 
        source_ROI_aud_right = ft_selectdata(cfg, source_trials_aud_right); % previously identified group level peak voxel (aud right)


        %% Reconstruct data at visual ROI

        % Beamformer - both hemispheres together
        [source_trials_vis, filters_vis] = beamformer(preproc_data, preproc_data_fil, elec_ft, grid, defaults.vol.vol, []);
    
        % Get reconstructed multimodal time-series data at the visual ROI voxel
        cfg = [];
        cfg.channel = sum(grid.inside(1:voxel_table.Voxel_Visual)); % TODO (@Viktor): confirm that we don't need to subtract 1 from the voxel number, because the same grid (not the default) was used here and in extract_unimodal_group_peak_voxels()
        source_ROI_vis = ft_selectdata(cfg, source_trials_vis); % previously identified group level peak voxel (aud right)


        %% Plot the spatial filters

        % Create a dummy structure to plot the filters' spatial pattern
        for i = 1:nr_channels
            fil_dummy.label{i,1} = preproc_data.label{i};
        end
        fil_dummy.dimord = 'chan_freq_time';
        fil_dummy.freq = foi;
        fil_dummy.time = 1.5;

        % Aud left
        fil_plot_aud_left = fil_dummy;
        fil_plot_aud_left.powspctrm(subset_left,1) = transpose(filters_aud_left(sum(grid.inside(1:voxel_table.Voxel_Left)),:));
        fil_plot_aud_left.powspctrm(~subset_left,1) = NaN;
        fil_plot_aud_left.powspctrm = smoothdata(fil_plot_aud_left.powspctrm, 'gaussian', 3); % smoothed plot

        % Aud right
        fil_plot_aud_right = fil_dummy;
        fil_plot_aud_right.powspctrm(subset_right,1) = transpose(filters_aud_right(sum(grid.inside(1:voxel_table.Voxel_Right)),:));
        fil_plot_aud_right.powspctrm(~subset_right,1) = NaN;
        fil_plot_aud_right.powspctrm = smoothdata(fil_plot_aud_right.powspctrm, 'gaussian', 3); % smoothed plot

        % Visual
        fil_plot_vis = fil_dummy;
        fil_plot_vis.powspctrm = transpose(filters_vis(sum(grid.inside(1:voxel_table.Voxel_Visual)),:));
        fil_plot_vis.powspctrm = smoothdata(fil_plot_vis.powspctrm, 'gaussian', 3); % smoothed plot

        % Plot configuration (same for all)
        cfg_topo = [];
        cfg_topo.layout = defaults.lay.cfg.layout;
        cfg_topo.parameter = 'powspctrm';
        cfg_topo.colormap = 'jet';
        cfg_topo.marker = 'on';
        cfg_topo.electrodes = 'labels';
        cfg_topo.comment = 'no';
        cfg_topo.colorbar = 'yes';

        % Plot and store
        f = figure(Name='Filters BEFORE flip');
        f.Position = [200 300 1500 700];
    
        ax1 = subplot(1,3,1);
        title('Filters AUD LEFT (original)');
        cfg_topo.figure = ax1;
        ft_topoplotTFR(cfg_topo, fil_plot_aud_left);

        ax2 = subplot(1,3,2);
        title('Filters AUD RIGHT (original)');
        cfg_topo.figure = ax2;
        ft_topoplotTFR(cfg_topo, fil_plot_aud_right);

        ax3 = subplot(1,3,3);
        title('Filters VIS (original)');
        cfg_topo.figure = ax3;
        ft_topoplotTFR(cfg_topo, fil_plot_vis);

        % Save the plot
        saveas(f, [paths.outputs.multi_before_flip '\sub-' subj_code '_filters_before-flip.jpg']); % don't close this; needed for manual sign flip

        % Plot the time series (only relevant for theta)
        if foi < 8.0
            plot_source_time_series(subj_code, foi, source_ROI_aud_left, source_ROI_aud_right, source_ROI_vis, 90, 'before realign');
        end

        %% Manual sign flipping

        % Press ENTER to continue
        input('\n\nPress ENTER to proceed to sign flipping\n')

        % Pop-ups to ask user whether to flip or not
        flp_sign = ones(1,3); 
        choices = cell(1,3);
        sign_prompt = {'Flip sign AUD. LEFT?', 'Flip sign AUD. RIGHT?', 'Flip sign VISUAL?'};
        for i = 1:length(flp_sign)
            choice = questdlg(sign_prompt{i}, 'Decision', 'YES','NO','NO'); % default = "NO" = 1
            choices{i} = choice;
            if strcmp(choice,'YES')
                flp_sign(i) = -1;
            end
        end

        % Apply the new signs to the trial data
        for j = 1:numel(source_ROI_vis.trial)
            source_ROI_aud_left.trial{j} = source_ROI_aud_left.trial{j}*flp_sign(1); 
            source_ROI_aud_right.trial{j} = source_ROI_aud_right.trial{j}*flp_sign(2); 
            source_ROI_vis.trial{j} = source_ROI_vis.trial{j}*flp_sign(3);
        end

        close all; 


        %% Replot after sign flip

        f = figure(Name='Filters AFTER flip');
        f.Position = [200 300 1500 700];
    
        ax1 = subplot(1,3,1);
        title(sprintf('Filters AUD LEFT (flipped - %s)', choices{1,1}));
        cfg_topo.figure = ax1;
        fil_plot_aud_left.powspctrm = fil_plot_aud_left.powspctrm * flp_sign(1);
        ft_topoplotTFR(cfg_topo, fil_plot_aud_left);

        ax2 = subplot(1,3,2);
        title(sprintf('Filters AUD RIGHT (flipped - %s)', choices{1,2}));
        cfg_topo.figure = ax2;
        fil_plot_aud_right.powspctrm = fil_plot_aud_right.powspctrm * flp_sign(2);
        ft_topoplotTFR(cfg_topo, fil_plot_aud_right);

        ax3 = subplot(1,3,3);
        title(sprintf('Filters VIS (flipped - %s)', choices{1,3}));
        cfg_topo.figure = ax3;
        fil_plot_vis.powspctrm = fil_plot_vis.powspctrm * flp_sign(3);
        ft_topoplotTFR(cfg_topo, fil_plot_vis);

        % Save the plot
        saveas(f, [paths.outputs.multi_after_flip '\sub-' subj_code '_filters_after-flip.jpg']); % don't close this; needed for manual sign flip

        % Plot the flipped time series (only relevant for theta)
        if foi < 8.0
            plot_source_time_series(subj_code, foi, source_ROI_aud_left, source_ROI_aud_right, source_ROI_vis, 90, 'after realign');
        end

        % Save the source-level, flipped data for each ROI
        save([paths_subj.derivative.eeg 'sub-' subj_code filenames.multi.source_ROIs], 'source_ROI_aud_left','source_ROI_aud_right', 'source_ROI_vis');
        close(f);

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
