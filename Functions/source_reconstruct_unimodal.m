function source_reconstruct_unimodal(paths, filenames, defaults, exceptions, trialcodes, foi, subject_codes, conditions, subset)
% SOURCE_RECONSTRUCT_UNIMODAL - Reconstruct unimodal data at the source level
% This loads data from create_subject_headmodels() and reconstructs EEG data from all specified unimodal conditions (e.g., visual, auditory)
% at the source level. It stores the source-level time series data and source plots per subject.
%
% Inputs:
%   paths (struct): Study-specific paths, including .fieldtrip.headmodel, .data.derivative
%   filenames (struct): Study-specific filenames, including .digitize, .uni.preproc
%   defaults (struct): Default Fieldtrip variables including .vol, .atlas
%   exceptions (struct): Study-specific exceptions, including .digitize, .conditions
%   trialcodes (struct): Study-specific numeric codes for the unimodal trial conditions, with one fieldname .uni.(cond) per condition
%   foi (double): The frequency of interest, usually the stimulation frequency
%   subject_codes (array of str): One string per subject code, for all study subjects
%   conditions (cell): A cell array containing abbreviated unimodal conditions as characters, if only some conditions are 
%                      to be processed. If empty, defaults to the fieldnames of trialcodes.uni
%   subset (array of str): One string per subject code, for a subset of subjects to analyse. If empty, defaults to subject_codes
%
% Outputs (saved to disk):
%   grid_sl (struct): The leadfield grid from create_subject_headmodels() but Laplacian-transformed
%   (cond)_power_source_norm (struct): Normalized evoked power at source level for a given unimodal condition
%   (cond)_itpc_source_norm (struct): Normalized ITPC at source level for a given unimodal condition


%% Create output directories for subject-level plots

% Auditory
paths.outputs.uni_aud_scd = setup_dir(fullfile(paths.outputs.uni, 'aud', 'SCD'), true); % 'true' -> new folder for today's date
paths.outputs.uni_aud_whole = setup_dir(fullfile(paths.outputs.uni, 'aud', 'whole-brain'), true);
paths.outputs.uni_aud_voxels = setup_dir(fullfile(paths.outputs.uni, 'aud', 'peak-voxels'), true);

% Visual
paths.outputs.uni_vis_whole = setup_dir(fullfile(paths.outputs.uni, 'vis', 'whole-brain'), true);
paths.outputs.uni_vis_voxels = setup_dir(fullfile(paths.outputs.uni, 'vis', 'peak-voxels'), true);


%% Process selected subjects & conditions

% If no conditions were preselected, source-reconstruct all available unimodal conditions
% This saves time (as opposed to rerunning this entire function separately for all conditions), as loading the preproc_data is what takes longest
if isempty(conditions)
    conditions = fieldnames(trialcodes.uni);
end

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

        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.elec_aligned], 'elec_ft');
        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.leadfield], 'grid');
        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.uni.preproc], 'preproc_data');

        % Exception: remove wrongly digitized electrodes from the data structure, if any
        preproc_data = handle_exception_digitize(exceptions, subj_code, preproc_data);


        %% Loop through selected unimodal conditions

        for i = 1:numel(conditions)

            cond = conditions{i,1}; % condition abbreviation as char

            % Handle exception: no data available for a given subject in a given condition
            if any(strcmp(cond, fieldnames(exceptions.conditions.uni))) && ~isempty(exceptions.conditions.uni.(cond))
                if any(strcmp(subj_code, exceptions.conditions.uni.(cond)(:)))
                    fprintf('\nEXCEPTION - subj %s: skipping unimodal %s condition\n', subj_code, cond);
                    continue
                end
            end

            % Select data for the specified condition
            cfg = [];
            if isempty(trialcodes.uni.(cond))
                cfg.trials = 'all'; % Use all trials if no specific code defined
                fprintf('No trial code specified - using all %d trials\n', length(preproc_data.trial));
            elseif isnumeric(preproc_data.trialinfo)
                % If array: use column indexing
                cfg.trials = preproc_data.trialinfo(:,1) == trialcodes.uni.(cond);
                fprintf('Selected %d out of %d trials\n', sum(cfg.trials), length(cfg.trials));
            else
                cfg.trials = find(cell2mat(cellfun(@(x) isequal(x.condition, trialcodes.uni.(cond)), preproc_data.trialinfo, 'UniformOutput', false)));
                fprintf('Selected %d out of %d trials\n', length(cfg.trials), length(preproc_data.trialinfo));
            end
            preproc_data_cond = ft_selectdata(cfg, preproc_data);


            %% Auditory only
    
            if strcmp(cond, 'aud')

                %% Scalp Current Density transformation

                % Check if this step has already done
                scd_file     = fullfile(paths_subj.derivative.eeg, ['sub-' subj_code '_aud_scd.mat']);
                grid_file    = fullfile(paths_subj.derivative.eeg, ['sub-' subj_code filenames.leadfield_sl '.mat']);
                elec_file    = fullfile(paths_subj.derivative.eeg, ['sub-' subj_code '_aud_elec_scd.mat']);

                if exist(scd_file,'file') && exist(grid_file,'file') && exist(elec_file,'file')

                    load(scd_file,  'scd');
                    load(grid_file, 'grid_sl');
                    load(elec_file, 'elec_scd');

                    fprintf('Loaded cached SCD aud files\n');
                else
                    % Compute
                    % Laplacian transformation of the sensor-level EEG data
                    cfg = [];
                    cfg.method = 'finite'; % was finite before, but Murzin uses splline
                    cfg.elec = elec_ft;
                    scd = ft_scalpcurrentdensity(cfg, preproc_data_cond);

                    % Make sure elec fields are consistent
                    scd.elec.elecpos = scd.elec.chanpos; % DO NOT trim scdsound.elec.tra and DO NOT rescale it.

                    % Laplacian transformation of the source leadfields
                    grid_sl = grid;
                    [grid_sl.leadfield, elec_scd] = lf_apply_scd(grid, scd.elec, elec_ft);
                    scd = rmfield(scd, 'elec'); % will be set in beamformer()

                    % Save
                    save(grid_file, 'grid_sl', '-v7.3');
                    save(scd_file,  'scd', '-v7.3');
                    save(elec_file, 'elec_scd', '-v7.3');

                    %% Plot raw vs CSD

%                     % Get raw power and baseline-normalize it
%                     power_raw = compute_power(preproc_data_cond, foi, true, false);
%                     power_raw_norm = normalize_output([], power_raw, foi, 'baseline');
% 
%                     % Get SCD-transformed power and baseline-normalize it
%                     power_scd = compute_power(scd, foi, true, false);
%                     power_scd_norm = normalize_output([], power_scd, foi, 'baseline');
% 
%                     % Compute difference between them
%                     cfg = [];
%                     cfg.operation = 'subtract';
%                     cfg.parameter = 'powspctrm';
%                     power_diff = ft_math(cfg, power_raw_norm, power_scd_norm);
% 
%                     % Topoplots
%                     cfg = [];
%                     cfg.layout    = defaults.lay.cfg.layout;
%                     cfg.parameter = 'powspctrm';
%                     cfg.xlim = [0.5 2.5];
%                     cfg.ylim = [(foi-1) (foi+1)];
%                     cfg.colormap = 'jet';
%                     cfg.colorbar = 'yes';
% 
%                     f = figure;
%                     f.Position = [100 100 1500 700];
% 
%                     ax1 = subplot(1,3,1);
%                     title('Raw norm power');
%                     cfg.figure = ax1;
%                     ft_topoplotTFR(cfg, power_raw_norm);
% 
%                     ax2 = subplot(1,3,2);
%                     title('SCD norm power');
%                     cfg.figure = ax2;
%                     ft_topoplotTFR(cfg, power_scd_norm);
% 
%                     ax3 = subplot(1,3,3);
%                     title('Raw-SCD diff');
%                     cfg.figure = ax3;
%                     ft_topoplotTFR(cfg, power_diff);
% 
%                     % Save the plot and close
%                     saveas(f, fullfile(paths.outputs.uni_aud_scd ,[subj_code '_aud_raw-scd.jpg']));
%                     close(f);

                end

                %%  Select data for the beamformer

                data_for_lcmv = scd; % the scd-transformed data
                elec_for_lcmv = elec_scd; % the matching elec struct
                grid_for_lcmv = grid_sl; % the laplacian-transformed leadfield
    
            else
                data_for_lcmv = preproc_data_cond; % the data without scd-transformation
                elec_for_lcmv = elec_ft; % unmodified elec struct
                grid_for_lcmv = grid; % not LCD-transformed
            end
    
    
            %% Beamformer -> power & ITPC
    
            % Estimate time series at source level using a beamformer
            % Using default vol structure -> it's the same for all subjects, as it accompanies the default MRI;
            % It's in mm, which is already the unit used in the beamformer
            [source_trials, ~] = beamformer(data_for_lcmv, [], elec_for_lcmv, grid_for_lcmv, defaults.vol.vol, []);

            % Compute power at source level (trial-level, avg of time & freq) and normalize it by shuffled data
%             power_source = compute_power(source_trials, foi, true, true);
%             power_source_norm = normalize_output(source_trials, power_source, foi, 'shuffle'); % ep_sound_diff

            % Alternative (WIP): Compute power at source level (trial-level, avg of time & freq) and normalize it by the baseline
            power_source = compute_power(source_trials, foi, true, false);
            power_source_norm = normalize_output([], power_source, foi, 'baseline');

            % Average across time & frequency, if baseline normalization was chosen
            power_source_norm = average_time_freq(power_source_norm, foi);

            % Store normalized power estimated at all sources
            save([paths_subj.derivative.eeg 'sub-' subj_code '_' cond filenames.uni.source_power], 'power_source_norm');
            

            % NOTE: computing the ITPC takes longer than power; comment this part out if irrelevant to your analyses
            % Compute ITPC at source level (trial-level, avg of time & freq) and normalize it by shuffled data
            itpc_source = compute_itpc(source_trials, foi, false);
            itpc_source_norm = normalize_output(source_trials, itpc_source, foi, 'baseline');

            % Average across time & frequency, if baseline normalization was chosen
            itpc_source_norm = average_time_freq(itpc_source_norm, foi);

            % Store normalized ITPC estimated at all sources
            save([paths_subj.derivative.eeg 'sub-' subj_code '_' cond filenames.uni.source_itpc], 'itpc_source_norm');


            %% Plots

            if (strcmp(cond, 'aud')) || (strcmp(cond, 'vis'))

                %% Plot: whole brain - itpc

                % Prepare data for plots
                [~, data_for_mri_plot_itpc] = prepare_source_plots(itpc_source_norm, defaults, grid_for_lcmv);

                % Plot
                plot_peak_voxel(data_for_mri_plot_itpc, defaults);
                saveas(gcf, [paths.outputs.(['uni_' cond '_whole']) '\sub-' subj_code '_' cond '_whole-brain-itpc.jpg']);  
                close(gcf);

                
                %% Plot: whole brain - power

                % Prepare data for plots
                [data_for_voxel_plot, data_for_mri_plot] = prepare_source_plots(power_source_norm, defaults, grid_for_lcmv);

                % Plot
                plot_peak_voxel(data_for_mri_plot, defaults);
                saveas(gcf, [paths.outputs.(['uni_' cond '_whole']) '\sub-' subj_code '_' cond '_whole-brain-power.jpg']);  
                close(gcf);


                %% Plot: peak voxel(s)

                data_to_plot = [];

                % Auditory only: split hemispheres
                if strcmp(cond, 'aud')
                    % left hemisphere only (x <= 0)
                    source_left = data_for_voxel_plot;
                    source_left.powspctrm = nan(size(grid_for_lcmv.pos,1),1,'single');
                    source_left.powspctrm(grid_for_lcmv.inside & grid_for_lcmv.pos(:,1)<=0) = ...
                        power_source_norm.powspctrm(grid_for_lcmv.pos(grid_for_lcmv.inside,1)<=0);
                
                    % right hemisphere only (x >= 0)
                    source_right = data_for_voxel_plot;
                    source_right.powspctrm = nan(size(grid_for_lcmv.pos,1),1,'single');
                    source_right.powspctrm(grid_for_lcmv.inside & grid_for_lcmv.pos(:,1)>=0) = ...
                        power_source_norm.powspctrm(grid_for_lcmv.pos(grid_for_lcmv.inside,1)>=0);

                    data_to_plot.aud_left = source_left;
                    data_to_plot.aud_right = source_right;
                    
                % All other conditions - just one plot
                else
                    data_to_plot.(cond) = data_for_voxel_plot;
                end

                %% Plot
                sources_to_plot = fieldnames(data_to_plot);
                for j = 1:numel(sources_to_plot)

                    name = sources_to_plot{j,1};
                    plot_peak_voxel(data_to_plot.(name), defaults); % plot dominant voxel for this subject and condition

                    % Save the plot and close
                    saveas(gcf, [paths.outputs.(['uni_' cond '_voxels']) '\sub-' subj_code '_' name '_peak-voxel.jpg']);   
                    close(gcf);
                end
            end
        end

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
