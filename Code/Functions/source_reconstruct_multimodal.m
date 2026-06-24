function source_reconstruct_multimodal(paths, filenames, defaults, exceptions, voxel_table, subjects_to_process)
% SOURCE_RECONSTRUCT_MULTIMODAL - Reconstruct multimodal data at the source level
% This loads data from create_subject_headmodels() and extract_unimodal_group_peak_voxels()
% to reconstruct multimodal encoding data at the three source ROIs (auditory left/right and visual).
% Time-series data for all trials at those sources are stored, along with the topoplots of the spatial filters before and
% after manual sign flipping.
%
% Inputs:
%   paths (struct): Study-specific paths, including .fieldtrip.headmodel, .data.derivative
%   filenames (struct): Study-specific filenames, including .elec_aligned, .leadfield, .leadfield_scd, .multi.preproc, .multi.source_ROIs
%   defaults (struct): Default project parameters including .foi, .lcmv_bandpass_freqs, .lay, .vol, .plot_timecourse_max_foi, .aud_sources (optional)
%   exceptions (struct): Study-specific exceptions, including .digitize
%   voxel_table (table): Output of extract_unimodal_group_peak_voxels()
%   subjects_to_process (array of str): One string per subject code, for all study subjects (subject_codes) or a subset of subjects to analyse
%
% Outputs (saved to disk):
%    source_ROI* (struct): One struct per ROI; trial-level time series data reconstructed at each identified ROI
%    filters_ROIs (mat): Raw unsigned LCMV spatial filters for each ROI, saved before sign flipping,
%                       so that sign flipping can be redone without rerunning the beamformer.

%% Create output directories for subject-level plots

% Before sign flip
paths.outputs.multi_before_flip = setup_dir(fullfile(paths.outputs.multi, 'sign-flipping', 'before-flip'), true); % 'true' -> new folder for today's date

% After sign flip
paths.outputs.multi_after_flip = setup_dir(fullfile(paths.outputs.multi, 'sign-flipping', 'after-flip'), true); 


%% Loop through subjects

% To catch any errors
subjects_failed = [];
fail_report = struct('subj', {}, 'cond', {}, 'identifier', {}, 'message', {}, 'file', {}, 'line', {}, 'name', {});
cond = ""; 

for s = 1:length(subjects_to_process)

    try

        %% Load data

        % Subject-specific input paths
        subj_code = subjects_to_process{s}; % Get subject code as a char for compatibility with filenames
        paths_subj.derivative.eeg = fullfile(paths.data.derivative, subj_code, 'eeg');

        % Define filters_file path
        filters_file = fullfile(paths_subj.derivative.eeg, [subj_code filenames.multi.filters_ROIs]);

        if exist(filters_file, 'file')
            % load previously saved raw filters instead of rerunning beamformer
            fprintf('Loading saved raw beamformer filters for %s\n', subj_code);
            load(filters_file, ...
                'filters_aud_left', 'filters_aud_right', 'filters_vis', ...
                'source_ROI_aud_left', 'source_ROI_aud_right', 'source_ROI_vis', ...
                'subset_left', 'subset_right');

            % Still need elec and preproc_data for plotting
            load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.elec_aligned]), 'elec_ft');
            load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield]), 'leadfield');
            load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield_scd]), 'leadfield_scd');
            preproc_data = load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.multi.preproc]));
            fieldname_data = fieldnames(preproc_data);
            preproc_data = preproc_data.(fieldname_data{1});
            [preproc_data, ~] = handle_exception_digitize(exceptions, subj_code, preproc_data);
            nr_channels = numel(preproc_data.label);

        else
            % Run beamformer
            % Load outputs from source_reconstruct_unimodal()
            load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.elec_aligned]), 'elec_ft');
            load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield]), 'leadfield');
            load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield_scd]), 'leadfield_scd');

            % Load preprocessed data for multimodal encoding
            preproc_data = load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.multi.preproc])); % filenames.multi.preproc must refer to encoding data only!
            fieldname_data = fieldnames(preproc_data);
            preproc_data = preproc_data.(fieldname_data{1}); % handle potentially different names of the stored variable

            % Exception: remove wrongly digitized electrodes from the data structure, if any
            [preproc_data, ~] = handle_exception_digitize(exceptions, subj_code, preproc_data);

            % Get (remaining) nr of channels
            nr_channels = numel(preproc_data.label);


            %% Bandpass-filter the data in case of a gamma-band stimulation frequency

            % If a frequency band is defined, filter the data before beamforming
            if isfield(defaults,'lcmv_bandpass_freqs') && (numel(defaults.lcmv_bandpass_freqs) == 2)
                cfg = [];
                cfg.bpfilter = 'yes';
                cfg.bpfreq = defaults.lcmv_bandpass_freqs;
                cfg.bpfilttype = 'fir';
                preproc_data_fil = ft_preprocessing(cfg, preproc_data);
            else
                preproc_data_fil = preproc_data;
            end

            %% Reconstruct data at auditory ROIs
            % Following the approach by Murzin et al. (2013) - additional bandpass filter and hemisphere separation to reconstruct
            % time-series data

            % Apply Laplacian transformation to preprocessed multimodal data, with/without bandpass filter
            cfg = [];
            cfg.method = 'finite';
            cfg.elec = ft_convert_units(elec_ft,'mm');
            scd = ft_scalpcurrentdensity(cfg,preproc_data); % for final output; Warning about uV and mm can be safely ignored (if in doubt, check the preproc data is in uV)
            scd_fil = ft_scalpcurrentdensity(cfg,preproc_data_fil); % to enhance beamformer

            % Beamformer - left hemisphere
            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'right_only')
                subset_left = defaults.lay.pos(1:nr_channels,1)<=0;
                [source_trials_aud_left, filters_aud_left] = beamformer(scd, scd_fil, elec_ft, leadfield_scd, defaults.vol.vol, subset_left);

                % Get reconstructed multimodal time-series data at the left aud ROI voxel
                cfg = [];
                cfg.channel = sum(leadfield_scd.inside(1:voxel_table.Voxel_Left));
                source_ROI_aud_left = ft_selectdata(cfg, source_trials_aud_left);
            else
                source_ROI_aud_left = []; % placeholder so save() doesn't error
                fprintf('Skipping left auditory source (defaults.aud_sources = right_only)\n');
            end

            % Beamformer - right hemisphere
            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'left_only')
                subset_right = defaults.lay.pos(1:nr_channels,1)>=0;
                [source_trials_aud_right, filters_aud_right] = beamformer(scd, scd_fil, elec_ft, leadfield_scd, defaults.vol.vol, subset_right);

                % Get reconstructed multimodal time-series data at the right aud ROI voxel
                cfg = [];
                cfg.channel = sum(leadfield_scd.inside(1:voxel_table.Voxel_Right));
                source_ROI_aud_right = ft_selectdata(cfg, source_trials_aud_right);
            else
                source_ROI_aud_right = []; % placeholder
                fprintf('Skipping right auditory source (defaults.aud_sources = left_only)\n');
            end

            %% Reconstruct data at visual ROI

            % Beamformer - both hemispheres together
            [source_trials_vis, filters_vis] = beamformer(preproc_data, preproc_data_fil, elec_ft, leadfield, defaults.vol.vol, []);

            % Get reconstructed multimodal time-series data at the visual ROI voxel
            cfg = [];
            cfg.channel = sum(leadfield.inside(1:voxel_table.Voxel_Visual));
            source_ROI_vis = ft_selectdata(cfg, source_trials_vis); % previously identified group level peak voxel (aud right)

            % Save LCMV filters and source ROIs before sign flipping
            % This is done to ensure reproducibility because the LCMV beamformer spatial filters
            % have an arbitrary sign that can differ across runs, even on the same machine
            save(filters_file, ...
                'filters_aud_left', 'filters_aud_right', 'filters_vis', ...
                'source_ROI_aud_left', 'source_ROI_aud_right', 'source_ROI_vis', ...
                'subset_left', 'subset_right');
            fprintf('Saved raw beamformer filters for %s\n', subj_code);
        end

        %% Plot the spatial filters

        % Create a dummy structure to plot the filters' spatial pattern
        fil_dummy = {}; % reset after every iteration to accomodate different labels
        for i = 1:nr_channels
            fil_dummy.label{i,1} = preproc_data.label{i};
        end
        fil_dummy.dimord = 'chan_freq_time';
        fil_dummy.freq = defaults.foi;
        fil_dummy.time = 1.5;

        % Aud left
        if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'right_only')
            fil_plot_aud_left = fil_dummy;
            fil_plot_aud_left.powspctrm(subset_left,1) = transpose(filters_aud_left(sum(leadfield_scd.inside(1:voxel_table.Voxel_Left)),:));
            fil_plot_aud_left.powspctrm(~subset_left,1) = NaN;
            fil_plot_aud_left.powspctrm = smoothdata(fil_plot_aud_left.powspctrm, 'gaussian', 3); % smoothed plot
        end

        % Aud right
        if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'left_only')
            fil_plot_aud_right = fil_dummy;
            fil_plot_aud_right.powspctrm(subset_right,1) = transpose(filters_aud_right(sum(leadfield_scd.inside(1:voxel_table.Voxel_Right)),:));
            fil_plot_aud_right.powspctrm(~subset_right,1) = NaN;
            fil_plot_aud_right.powspctrm = smoothdata(fil_plot_aud_right.powspctrm, 'gaussian', 3);% smoothed plot
        end

        % Visual
        fil_plot_vis = fil_dummy;
        fil_plot_vis.powspctrm = transpose(filters_vis(sum(leadfield.inside(1:voxel_table.Voxel_Visual)),:));
        fil_plot_vis.powspctrm = smoothdata(fil_plot_vis.powspctrm, 'gaussian', 3); % smoothed plot

        % Plot configuration (same for all)
        cfg_topo = [];
        cfg_topo.layout = defaults.lay.cfg.layout;
        cfg_topo.parameter = 'powspctrm';
        cfg_topo.colormap = 'jet';
        cfg_topo.marker = 'labels';
        cfg_topo.comment = 'no';
        cfg_topo.colorbar = 'yes';

        % Plot and store
        if defaults.foi <= defaults.plot_timecourse_max_foi % if theta, we double-check the time series

            f = figure('Name','Filters BEFORE flip','Color','w','Position',[200 100 1500 900]);
            tiledlayout(2,3,'Padding','compact','TileSpacing','compact');

            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'right_only')
                ax1 = nexttile(1);
                title('Filters AUD LEFT (original)');
                cfg_topo.figure = ax1;
                ft_topoplotTFR(cfg_topo, fil_plot_aud_left);
            end

            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'left_only')
                ax2 = nexttile(2);
                title('Filters AUD RIGHT (original)');
                cfg_topo.figure = ax2;
                ft_topoplotTFR(cfg_topo, fil_plot_aud_right);
            end

            ax3 = nexttile(3);
            title('Filters VIS (original)');
            cfg_topo.figure = ax3;
            ft_topoplotTFR(cfg_topo, fil_plot_vis);

            % time series row
            ax4 = nexttile([1 3]); % span bottom row
            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'right_only')
                % right_only: left is empty, pass right twice
                % left_only: right is empty, pass left twice
                % default: pass left
                if isfield(defaults,'aud_sources') && strcmp(defaults.aud_sources,'left_only')
                    plot_source_time_series(subj_code, defaults, ...
                        source_ROI_aud_left, source_ROI_aud_left, source_ROI_vis, ...
                        0, 'before realign', ax4);
                else
                    plot_source_time_series(subj_code, defaults, ...
                        source_ROI_aud_left, source_ROI_aud_right, source_ROI_vis, ...
                        0, 'before realign', ax4);
                end
            else
                plot_source_time_series(subj_code, defaults, ...
                    source_ROI_aud_right, source_ROI_aud_right, source_ROI_vis, ...
                    0, 'before realign', ax4);
            end
        else

            f = figure('Name','Filters BEFORE flip');
            f.Position = [200 300 1500 700];

            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'right_only')
                ax1 = subplot(1,3,1);
                title('Filters AUD LEFT (original)');
                cfg_topo.figure = ax1;
                ft_topoplotTFR(cfg_topo, fil_plot_aud_left);
            end

            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'left_only')
                ax2 = subplot(1,3,2);
                title('Filters AUD RIGHT (original)');
                cfg_topo.figure = ax2;
                ft_topoplotTFR(cfg_topo, fil_plot_aud_right);
            end

            ax3 = subplot(1,3,3);
            title('Filters VIS (original)');
            cfg_topo.figure = ax3;
            ft_topoplotTFR(cfg_topo, fil_plot_vis);

        end

        % Save the plot
        saveas(f, fullfile(paths.outputs.multi_before_flip, [subj_code '_filters_before-flip.jpg'])); % don't close this; needed for manual sign flip

        %% Manual sign flipping
        
        % Pop-ups to ask user whether to flip or not
        if ~isfield(defaults,'aud_sources') || (~strcmp(defaults.aud_sources,'right_only') && ~strcmp(defaults.aud_sources,'left_only'))
            n_sources = 3;
            sign_prompt = {'Flip sign AUD. LEFT?', 'Flip sign AUD. RIGHT?', 'Flip sign VISUAL?'};
        elseif isfield(defaults,'aud_sources') && strcmp(defaults.aud_sources,'right_only')
            n_sources = 2;
            sign_prompt = {'Flip sign AUD. RIGHT?', 'Flip sign VISUAL?'};
        else % left_only
            n_sources = 2;
            sign_prompt = {'Flip sign AUD. LEFT?', 'Flip sign VISUAL?'};
        end

        flp_sign = ones(1,n_sources);
        choices = cell(1,n_sources);
        for i = 1:length(flp_sign)
            choice = questdlg(sign_prompt{i}, 'Decision', 'YES','NO','NO'); % default = "NO" = 1
            choices{i} = choice;
            if strcmp(choice,'YES')
                flp_sign(i) = -1;
            end
        end

        % Apply the new signs to the trial data - ROI sources 
        for j = 1:numel(source_ROI_vis.trial)
            if ~isfield(defaults,'aud_sources') || (~strcmp(defaults.aud_sources,'right_only') && ~strcmp(defaults.aud_sources,'left_only'))
                % Both hemispheres: signs are [left, right, vis]
                source_ROI_aud_left.trial{j}  = source_ROI_aud_left.trial{j}  * flp_sign(1);
                source_ROI_aud_right.trial{j} = source_ROI_aud_right.trial{j} * flp_sign(2);
                source_ROI_vis.trial{j}       = source_ROI_vis.trial{j}       * flp_sign(3);
            elseif isfield(defaults,'aud_sources') && strcmp(defaults.aud_sources,'right_only')
                % right_only: signs are [right, vis]
                source_ROI_aud_right.trial{j} = source_ROI_aud_right.trial{j} * flp_sign(1);
                source_ROI_vis.trial{j}       = source_ROI_vis.trial{j}       * flp_sign(2);
            else
                % left_only: signs are [left, vis]
                source_ROI_aud_left.trial{j} = source_ROI_aud_left.trial{j} * flp_sign(1);
                source_ROI_vis.trial{j}      = source_ROI_vis.trial{j}      * flp_sign(2);
            end
        end

        close all; 


        %% Replot after sign flip
        if defaults.foi <= defaults.plot_timecourse_max_foi

            f = figure('Name','Filters AFTER flip','Color','w','Position',[200 100 1500 900]);
            tiledlayout(2,3,'Padding','compact','TileSpacing','compact');

            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'right_only')
                ax1 = nexttile(1);
                title(sprintf('Filters AUD LEFT (flipped - %s)', choices{1}));
                cfg_topo.figure = ax1;
                fil_plot_aud_left.powspctrm = fil_plot_aud_left.powspctrm * flp_sign(1);
                ft_topoplotTFR(cfg_topo, fil_plot_aud_left);
            end

            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'left_only')
                ax2 = nexttile(2);
                right_idx = 2; % default: both hemispheres, right is index 2
                if isfield(defaults,'aud_sources') && strcmp(defaults.aud_sources,'right_only')
                    right_idx = 1; % right_only: right is index 1
                end
                title(sprintf('Filters AUD RIGHT (flipped - %s)', choices{right_idx}));
                cfg_topo.figure = ax2;
                fil_plot_aud_right.powspctrm = fil_plot_aud_right.powspctrm * flp_sign(right_idx);
                ft_topoplotTFR(cfg_topo, fil_plot_aud_right);
            end

            ax3 = nexttile(3);
            title(sprintf('Filters VIS (flipped - %s)', choices{n_sources}));
            cfg_topo.figure = ax3;
            fil_plot_vis.powspctrm = fil_plot_vis.powspctrm * flp_sign(n_sources);
            ft_topoplotTFR(cfg_topo, fil_plot_vis);

            % bottom row: time series
            ax4 = nexttile([1 3]);
            if ~isfield(defaults,'aud_sources') || (~strcmp(defaults.aud_sources,'right_only') && ~strcmp(defaults.aud_sources,'left_only'))
                plot_source_time_series(subj_code, defaults, ...
                    source_ROI_aud_left, source_ROI_aud_right, source_ROI_vis, ...
                    0, 'after realign', ax4);
            elseif strcmp(defaults.aud_sources,'right_only')
                plot_source_time_series(subj_code, defaults, ...
                    source_ROI_aud_right, source_ROI_aud_right, source_ROI_vis, ...
                    0, 'after realign', ax4);
            else % left_only
                plot_source_time_series(subj_code, defaults, ...
                    source_ROI_aud_left, source_ROI_aud_left, source_ROI_vis, ...
                    0, 'after realign', ax4);
            end

        else % if higher frequencies we are not plotting the time course

            f = figure('Name','Filters AFTER flip');
            f.Position = [200 300 1500 700];

            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'right_only')
                ax1 = subplot(1,3,1);
                title(sprintf('Filters AUD LEFT (flipped - %s)', choices{1}));
                cfg_topo.figure = ax1;
                fil_plot_aud_left.powspctrm = fil_plot_aud_left.powspctrm * flp_sign(1);
                ft_topoplotTFR(cfg_topo, fil_plot_aud_left);
            end

            if ~isfield(defaults,'aud_sources') || ~strcmp(defaults.aud_sources,'left_only')
                ax2 = subplot(1,3,2);
                right_idx = 2;
                if isfield(defaults,'aud_sources') && strcmp(defaults.aud_sources,'right_only')
                    right_idx = 1;
                end
                title(sprintf('Filters AUD RIGHT (flipped - %s)', choices{right_idx}));
                cfg_topo.figure = ax2;
                fil_plot_aud_right.powspctrm = fil_plot_aud_right.powspctrm * flp_sign(right_idx);
                ft_topoplotTFR(cfg_topo, fil_plot_aud_right);
            end

            ax3 = subplot(1,3,3);
            title(sprintf('Filters VIS (flipped - %s)', choices{n_sources}));
            cfg_topo.figure = ax3;
            fil_plot_vis.powspctrm = fil_plot_vis.powspctrm * flp_sign(n_sources);
            ft_topoplotTFR(cfg_topo, fil_plot_vis);

        end

        saveas(f, fullfile(paths.outputs.multi_after_flip, [subj_code '_filters_after-flip.jpg'])); % log flip decisions

        % Save the source-level, flipped data for each ROI
        save(fullfile(paths_subj.derivative.eeg, [subj_code filenames.multi.source_ROIs]), 'source_ROI_aud_left','source_ROI_aud_right', 'source_ROI_vis');
        close(f);

    fprintf('\n✅ %s processed successfully.\n', subj_code)

 catch ME
        subjects_failed = [subjects_failed string(subj_code)];
        fprintf('\n❌ %s failed: %s\n', subj_code, ME.message);

        % best available location info
        file = ""; line = NaN; name = "";
        if ~isempty(ME.stack)
            file = string(ME.stack(1).file);
            line = ME.stack(1).line;
            name = string(ME.stack(1).name);
        end

        % store full report row
        fail_report(end+1) = struct( ...
            'subj',       string(subj_code), ...
            'cond',       string(cond), ...
            'identifier', string(ME.identifier), ...
            'message',    string(ME.message), ...
            'file',       file, ...
            'line',       line, ...
            'name',       name );
    end

end

if ~isempty(subjects_failed)
    fprintf('\n⚠ WARNING: The code failed for the following subjects:\n')
    for k = 1:numel(fail_report)
        r = fail_report(k);
        fprintf('\n %s | cond=%s\n', r.subj, r.cond);
        if strlength(r.identifier) > 0
            fprintf('  error id: %s\n', r.identifier);
        end
        fprintf('  msg: %s\n', r.message);
        if strlength(r.file) > 0
            fprintf('  at: line %d in %s\n', r.line, r.name);
        end
    end
else
    fprintf('\n✅ All selected subjects processed successfully\n')
end

end
