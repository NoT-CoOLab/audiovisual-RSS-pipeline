function source_reconstruct_unimodal(paths, filenames, defaults, exceptions, trialcodes, subjects_to_process, conditions)
% SOURCE_RECONSTRUCT_UNIMODAL - Reconstruct unimodal data at the source level
% This loads data from create_subject_headmodels() and reconstructs EEG data from all specified unimodal conditions (e.g., visual, auditory)
% at the source level. It stores the source-level time series data and source plots per subject.
%
% Inputs:
%   paths (struct): Study-specific paths, including .fieldtrip.headmodel, .data.derivative
%   filenames (struct): Study-specific filenames, including .digitize, .uni.preproc
%   defaults (struct): Default project parameters including .vol,  .foi, .foi_band, .toi_band, .lay, .normalize
%   exceptions (struct): Study-specific exceptions, including .digitize, .conditions
%   trialcodes (struct): Study-specific numeric codes for the unimodal trial conditions, with one fieldname .uni.(cond) per condition
%   subjects_to_process (array of str): One string per subject code, for all study subjects (subject_codes) or a subset of subjects to analyse
%   conditions (cell): A cell array containing abbreviated unimodal conditions as characters, if only some conditions are 
%                      to be processed. If empty, defaults to the fieldnames of trialcodes.uni
%
% Outputs (saved to disk):
%   leadfield_scd (struct): The leadfield from create_subject_headmodels() but Laplacian-transformed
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


%% Loop through subjects & conditions

% If no conditions were preselected, source-reconstruct all available unimodal conditions
% This saves time (as opposed to rerunning this entire function separately for all conditions), as loading the preproc_data is what takes longest
if isempty(conditions)
    conditions = fieldnames(trialcodes.uni);
end

% To catch any errors
subjects_failed = [];
fail_report = struct('subj', {}, 'cond', {}, 'identifier', {}, 'message', {}, 'file', {}, 'line', {}, 'name', {});
cond = "";  

for s = 1:length(subjects_to_process)

    try

        %% Load data

        % Subject-specific input paths
        subj_code = subjects_to_process{s}; % Get subject code
        paths_subj.derivative.eeg = fullfile(paths.data.derivative, subj_code, 'eeg');

        % If only ONE unimodal file exists, load it ONCE here
        if ~isstruct(filenames.uni.preproc)
            load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.uni.preproc]), 'preproc_data');
        end

        load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.elec_aligned]), 'elec_ft');
        load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield]), 'leadfield');
%         elec_ft = ft_convert_units(elec_ft, 'mm'); % TEMP
%         load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield]), 'leadfield');
%         temp = load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield]), 'grid');
%         leadfield = temp.grid;
%         leadfield = ft_convert_units(leadfield, 'mm');


        %% Loop through selected unimodal conditions

        for i = 1:numel(conditions)

            cond = conditions{i}; % condition abbreviation as char

            % If there are different files per condition, load the right one here
            if isstruct(filenames.uni.preproc)
                preproc_suffix = filenames.uni.preproc.(cond);
                load(fullfile(paths_subj.derivative.eeg, [subj_code preproc_suffix]), 'preproc_data');
            end

            % Handle exception: no data available for a given subject in a given condition
            if is_exception(exceptions, subj_code, cond)
                fprintf('\nEXCEPTION - %s: skipping unimodal %s condition\n', subj_code, cond);
                continue
            end

            % Exception: remove wrongly digitized electrodes from the data structure, if any
            [preproc_data, ~] = handle_exception_digitize(exceptions, subj_code, preproc_data);

            % Select data for the specified condition
            trial_code = trialcodes.uni.(cond);

            cfg = [];
            if isempty(trial_code) || strcmp(string(trial_code), "all")
                cfg.trials = 'all'; % Use all trials if no specific code defined
                fprintf('No trial code specified - using all %d trials\n', length(preproc_data.trial));
            elseif isnumeric(preproc_data.trialinfo)
                % If array: use column indexing
                cfg.trials = preproc_data.trialinfo(:,1) == trial_code;
                fprintf('Selected %d out of %d trials\n', sum(cfg.trials), length(cfg.trials));
            else
                cfg.trials = find(cell2mat(cellfun(@(x) isequal(x.condition, trial_code), preproc_data.trialinfo, 'UniformOutput', false)));
                fprintf('Selected %d out of %d trials\n', length(cfg.trials), length(preproc_data.trialinfo));
            end
            preproc_data_cond = ft_selectdata(cfg, preproc_data);

            % If a frequency band is defined and the user chooses to, filter the data before beamforming 
            if isfield(defaults,'lcmv_bandpass_freqs') && (numel(defaults.lcmv_bandpass_freqs) == 2) && defaults.filter_uni
                cfg = [];
                cfg.bpfilter = 'yes';
                cfg.bpfreq = defaults.lcmv_bandpass_freqs;
                cfg.bpfilttype = 'fir';
                preproc_data_cond_fil = ft_preprocessing(cfg, preproc_data_cond);
            else
                preproc_data_cond_fil = preproc_data_cond;
            end


            %% Auditory only
    
            if strcmp(cond, 'aud')

                %% Scalp Current Density transformation

                % Check if this step was already done
                scd_file     = fullfile(paths_subj.derivative.eeg, [subj_code '_aud_scd.mat']);
                scd_fil_file     = fullfile(paths_subj.derivative.eeg, [subj_code '_aud_scd_fil.mat']);
                leadfield_file    = fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield_scd '.mat']);
                elec_file    = fullfile(paths_subj.derivative.eeg, [subj_code '_aud_elec_scd.mat']);

%                 if exist(scd_file,'file') && exist(scd_fil_file,'file') && exist(leadfield_file,'file') && exist(elec_file,'file')
% 
%                     load(scd_file,  'scd');
%                     load(scd_fil_file,  'scd_fil');
%                     load(leadfield_file, 'leadfield_scd');
%                     load(elec_file, 'elec_scd');
% 
%                     fprintf('Loaded cached SCD aud files\n');
%                 else
                    % Compute Laplacian transformation of the sensor-level EEG data
                    cfg = [];
                    cfg.method = 'finite'; % was finite before, but Murzin uses splline
                    cfg.elec = ft_convert_units(elec_ft,'mm'); % in mm for the scd function
                    scd = ft_scalpcurrentdensity(cfg, preproc_data_cond);
                    scd_fil = ft_scalpcurrentdensity(cfg, preproc_data_cond_fil);

                    % Make sure elec fields are consistent
                    scd.elec.elecpos = scd.elec.chanpos; % DO NOT trim scdsound.elec.tra and DO NOT rescale it.
                    scd_fil.elec.elecpos = scd_fil.elec.chanpos;

                    % Laplacian transformation of the source leadfields
                    leadfield_scd = leadfield;
                    [leadfield_scd.leadfield, elec_scd] = lf_apply_scd(leadfield, scd.elec, elec_ft);
                    scd = rmfield(scd, 'elec'); % will be set in beamformer()
                    scd_fil = rmfield(scd_fil, 'elec');

                    % Save
                    save(leadfield_file, 'leadfield_scd', '-v7.3');
                    save(scd_file,  'scd', '-v7.3');
                    save(scd_fil_file,  'scd_fil', '-v7.3');
                    save(elec_file, 'elec_scd', '-v7.3');

                    %% Plot raw vs CSD

                    % Get raw power and baseline-normalize it
                    power_raw = compute_power(preproc_data_cond, defaults, true, false);
                    % TODO: "Warning: sampleinfo in the configuration is inconsistent with the actual data"
                    % "Warning: reconstructing sampleinfo by assuming that the trials are consecutive segments of a continuous recording"
                    % Is this an issue?
                    power_raw_norm = normalize_output([], power_raw, defaults, 'baseline');

                    % Get SCD-transformed power and baseline-normalize it
                    power_scd = compute_power(scd, defaults, true, false);
                    power_scd_norm = normalize_output([], power_scd, defaults, 'baseline');

                    % Compute difference between them
                    cfg = [];
                    cfg.operation = 'subtract';
                    cfg.parameter = 'powspctrm';
                    power_diff = ft_math(cfg, power_raw_norm, power_scd_norm);

                    % Topoplots
                    cfg = [];
                    cfg.layout    = defaults.lay.cfg.layout;
                    cfg.parameter = 'powspctrm';
                    cfg.xlim = defaults.toi_band;
                    cfg.ylim = defaults.foi_band;
                    cfg.colormap = 'jet';
                    cfg.colorbar = 'yes';

                    f = figure;
                    f.Position = [100 100 1500 700];

                    ax1 = subplot(1,3,1);
                    title('Raw norm power');
                    cfg.figure = ax1;
                    ft_topoplotTFR(cfg, power_raw_norm);

                    ax2 = subplot(1,3,2);
                    title('SCD norm power');
                    cfg.figure = ax2;
                    ft_topoplotTFR(cfg, power_scd_norm);

                    ax3 = subplot(1,3,3);
                    title('Raw-SCD diff');
                    cfg.figure = ax3;
                    ft_topoplotTFR(cfg, power_diff);

                    % Save the plot and close
                    saveas(f, fullfile(paths.outputs.uni_aud_scd, [subj_code '_aud_raw-scd.jpg']));
                    close(f);

%                 end

                %%  Select data for the beamformer

                data_for_lcmv = scd; % the scd-transformed data
                data_fil_for_lcmv = scd_fil; % the fitlered, scd-transformed data
                elec_for_lcmv = elec_scd; % the matching elec struct
                leadfield_for_lcmv = leadfield_scd; % the laplacian-transformed leadfield
    
            else
                data_for_lcmv = preproc_data_cond; % the data without scd-transformation
                data_fil_for_lcmv = preproc_data_cond_fil; % the filtered data without scd-transformation
                elec_for_lcmv = elec_ft; % unmodified elec struct
                leadfield_for_lcmv = leadfield; % not LCD-transformed
            end

    
            %% Beamformer -> power & ITPC
    
            % Estimate time series at source level using a beamformer
            % (Using default vol structure -> it's the same for all subjects, as it accompanies the default MRI)
            [source_trials, ~] = beamformer(data_for_lcmv, data_fil_for_lcmv, elec_for_lcmv, leadfield_for_lcmv, defaults.vol.vol, []);

            % Compute power at source level 
            if strcmp(defaults.normalize, 'baseline')
                avg_time_freq = false; % don't average over time, to allow for baseline correction
            else % balanced or shuffle
                avg_time_freq = true; % average over time & freq, else the data has too many dimensions
            end
            power_source = compute_power(source_trials, defaults, true, avg_time_freq); 
            % TODO: "Warning: the data does not contain sampleinfo" (although it does?)
            % "Warning: reconstructing sampleinfo by assuming that the trials are consecutive segments of a continuous recording"
            % Is this an issue?

            % Normalize by the method chosen
            power_source_norm = normalize_output(source_trials, power_source, defaults, defaults.normalize);

            % Average over time & freq, if baseline correction was used
            if avg_time_freq == false
                power_source_norm = average_time_freq(power_source_norm, defaults); 
            end

            % Store normalized power estimated at all sources
            save(fullfile(paths_subj.derivative.eeg, [subj_code '_' cond filenames.uni.source_power]), 'power_source_norm');
            

            % NOTE: computing the ITPC takes longer than power; comment this part out if irrelevant to your analyses
            % Compute ITPC at source level 
            if strcmp(defaults.normalize, 'baseline')
                itpc_source = compute_itpc(source_trials, defaults, false); % don't average over time, to allow for baseline correction
            else % balanced or shuffle
                itpc_source = compute_itpc(source_trials, defaults, true); % average over time & freq, else the data has too many dimensions
            end

            % Normalize by the method chosen
            itpc_source_norm = normalize_output(source_trials, itpc_source, defaults, defaults.normalize);

            % Average over time & freq, if baseline correction was used (else, this function has no effect)
            itpc_source_norm = average_time_freq(itpc_source_norm, defaults); 

            % Store normalized ITPC estimated at all sources
            save(fullfile(paths_subj.derivative.eeg, [subj_code '_' cond filenames.uni.source_itpc]), 'itpc_source_norm');

            
            %% Plots

            if (strcmp(cond, 'aud')) || (strcmp(cond, 'vis'))

                %% Plot: whole brain - itpc

                % Prepare data for plots
                [~, data_for_mri_plot_itpc] = prepare_source_plots(itpc_source_norm, defaults, leadfield_for_lcmv);

                % Plot
                plot_peak_voxel(data_for_mri_plot_itpc, defaults);
                saveas(gcf, fullfile(paths.outputs.(['uni_' cond '_whole']), [subj_code '_' cond '_whole-brain-itpc.jpg']));  
                close(gcf);

                
                %% Plot: whole brain - power

                % Prepare data for plots
                [data_for_voxel_plot, data_for_mri_plot] = prepare_source_plots(power_source_norm, defaults, leadfield_for_lcmv);

                % Plot
                plot_peak_voxel(data_for_mri_plot, defaults);
                saveas(gcf, fullfile(paths.outputs.(['uni_' cond '_whole']), [subj_code '_' cond '_whole-brain-power.jpg']));  
                close(gcf);


                %% Plot: peak voxel(s)

                data_to_plot = [];

                % Auditory only: split hemispheres
                if strcmp(cond, 'aud')
                    % left hemisphere only (x <= 0)
                    source_left = data_for_voxel_plot;
                    source_left.powspctrm = nan(size(leadfield_for_lcmv.pos,1),1,'single');
                    source_left.powspctrm(leadfield_for_lcmv.inside & leadfield_for_lcmv.pos(:,1)<=0) = ...
                        power_source_norm.powspctrm(leadfield_for_lcmv.pos(leadfield_for_lcmv.inside,1)<=0);
                
                    % right hemisphere only (x >= 0)
                    source_right = data_for_voxel_plot;
                    source_right.powspctrm = nan(size(leadfield_for_lcmv.pos,1),1,'single');
                    source_right.powspctrm(leadfield_for_lcmv.inside & leadfield_for_lcmv.pos(:,1)>=0) = ...
                        power_source_norm.powspctrm(leadfield_for_lcmv.pos(leadfield_for_lcmv.inside,1)>=0);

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
                    saveas(gcf, fullfile(paths.outputs.(['uni_' cond '_voxels']), [subj_code '_' name '_peak-voxel.jpg']));   
                    close(gcf);
                end
            end
        end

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
