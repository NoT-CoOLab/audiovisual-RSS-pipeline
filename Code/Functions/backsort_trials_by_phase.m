function data_for_stats = backsort_trials_by_phase(paths, filenames, defaults, trialcodes, subject_codes)
% BACKSORT_TRIALS_BY_PHASE - Compute the true phase at the frequency of interest between the time series at the visual ROI
% and auditory ROI for each trial and subject; reassign a phase bin based on this phase and store eeg & beh outputs for 
% statistical analyses; plot group-level results
%
% Inputs:
%   paths (struct): Study-specific paths, including .data.derivative
%   filenames (struct): Study-specific filenames, including .multi.source_ROIs
%   defaults (struct): Default project variables, including .backsort_bandpass_freqs, .backsort_time_window, .seed, .nperm_beh_std, .alpha
%   trialcodes (struct): Study-specific numeric codes for the unimodal trial conditions, with one fieldname .uni.(cond) per condition
%   subject_codes (array of str): One string per subject code, for *all* study subjects
%
% Outputs:
%   data_for_stats (table): Comprehensive table for statistical analyses
%
% Note:
%   Trials are always reassigned into four phase bins (0°, 90°, 180°, 270°).
%   However, the summary plot of subject-wise recall accuracy compares only the
%   study-relevant opposite phase pair, specified in defaults.phase_condition.
%   Use:
%       defaults.phase_condition = '0_180'   for studies where 0° vs 180° is of interest
%       defaults.phase_condition = '90_270'  for studies where 90° vs 270° is of interest

%% Preparations

% Prompt user for analysis choices
[inputBins, fileExtBins] = choose_method_variants("bins");
[inputGS, fileExtGS] = choose_method_variants("GrammSchmidt");
[inputRay, fileExtRay] = choose_method_variants("Rayleigh");
fileExtFull = [fileExtBins fileExtGS fileExtRay]; % a filename extension to be added to stored data/plots, to identify the parameters chosen

% Create output directories, if not yet available
paths.outputs.multi_results = setup_dir(fullfile(paths.outputs.multi, 'trial-sorting', ['outputs' fileExtFull]), true); 
paths.outputs.multi_ind_phases = setup_dir(fullfile(paths.outputs.multi_results, 'individual-phases'), false);

% Initialize variables to store the outputs for all subjects
all_subj_bin_counts = nan(length(subject_codes), 4); % number of trials per subject assigned to each phase bin (for plot)
all_subj_accuracy = nan(length(subject_codes), 5); % accuracy for phase bins per subject (for plot)
all_subj_groups = strings(length(subject_codes), 1); % one group label per subject
data_for_stats = table();   

switch defaults.phase_condition
    case '0_180'
        phaseLabelA = '0°';
        phaseLabelB = '180°';
    case '90_270'
        phaseLabelA = '90°';
        phaseLabelB = '270°';
    otherwise
        error('defaults.phase_condition must be ''0_180'' or ''90_270''.');
end

% Optional group lookup
group_lookup = load_group_info(defaults);
use_groups = ~isempty(group_lookup) && height(group_lookup) > 0;

%% Loop over all subjects

% To catch any errors
subjects_failed = [];
fail_report = struct('subj', {}, 'cond', {}, 'identifier', {}, 'message', {}, 'file', {}, 'line', {}, 'name', {});
cond = ""; 

for s = 1:length(subject_codes)

    try

        %% Load data
        subj_code = subject_codes{s}; 
        paths_subj.derivative.eeg = fullfile(paths.data.derivative, subj_code, 'eeg');
        load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.multi.source_ROIs]), 'source_ROI_aud_left','source_ROI_aud_right', 'source_ROI_vis');
        
        if use_groups
            subj_group = get_subject_group(subj_code, group_lookup);

            if ismissing(subj_group) || strlength(subj_group) == 0
                subj_group = "unknown";
                warning('subj group is missing')
            end

            all_subj_groups(s) = subj_group;
        end

        % Average left and right auditory sources if both are given
        if isfield(defaults,'aud_sources') && strcmp(defaults.aud_sources,'right_only')
            source_ROI_aud = source_ROI_aud_right;
        elseif isfield(defaults,'aud_sources') && strcmp(defaults.aud_sources,'left_only')
            source_ROI_aud = source_ROI_aud_left;
        else
            source_ROI_aud = source_ROI_aud_right;
            for j = 1:numel(source_ROI_aud_right.trial)
                source_ROI_aud.trial{j} = mean([source_ROI_aud_left.trial{j}; source_ROI_aud_right.trial{j}], 1);
            end
        end

        % Bandpass-filter the source level time series data
        cfg = [];
        cfg.bpfilter = 'yes';
        cfg.bpfreq = defaults.backsort_bandpass_freqs; 
        cfg.bpfilttype = 'fir'; 
        source_aud_filt = ft_preprocessing(cfg, source_ROI_aud);
        source_vis_filt = ft_preprocessing(cfg, source_ROI_vis);


        %% Compute true phase difference between visual and auditory sources at trial level
        
        % Optional: Orthogonalize auditory timeseries using Gram Schmidt-correction
        if inputGS == "Yes"
            source_aud_filt.trial = cellfun(@(v,a) orthogonalizeTimeDomain(v(:).', a(:).'), source_vis_filt.trial, source_aud_filt.trial, 'UniformOutput', false);
        end

        % Hilbert-transform the filtered data to angles
        cfg = [];
        cfg.hilbert = 'angle';
        source_aud_angle = ft_preprocessing(cfg, source_aud_filt);
        source_vis_angle = ft_preprocessing(cfg, source_vis_filt);

        % Compute the true phase difference between the visual and auditory sources, with Rayleigh test
        phase_diffs_correct = compute_trial_phase_diff(source_aud_angle, source_vis_angle, defaults, trialcodes, 'correct');
        phase_diffs_incorrect = compute_trial_phase_diff(source_aud_angle, source_vis_angle, defaults, trialcodes, 'incorrect');
        phase_diffs_all_trials = [phase_diffs_correct; phase_diffs_incorrect];
        
        % If you have trial reps, collapse repeated presentations to one averaged pair-level observation
        defaults_subj = defaults; % copy before any subject-specific modifications
        if isfield(defaults,'pair_repetitions') && defaults.pair_repetitions
            [source_ROI_aud, source_ROI_vis, defaults_subj] = average_repetitions_by_pair(source_ROI_aud, source_ROI_vis, defaults_subj);
            % Bandpass-filter the source level time series data
            cfg = [];
            cfg.bpfilter = 'yes';
            cfg.bpfreq = defaults_subj.backsort_bandpass_freqs;
            cfg.bpfilttype = 'fir';
            source_aud_filt = ft_preprocessing(cfg, source_ROI_aud);
            source_vis_filt = ft_preprocessing(cfg, source_ROI_vis);
        end

        % Optional: reject trials that don't pass the Rayleigh test (no significant phase preference)
        % keep only significant trials (FDR-corrected) 
        if inputRay == "Yes"
            phase_diffs_all_trials(:,6) = mafdr(phase_diffs_all_trials(:,5), 'BHFDR', true); % this requires the bioinformatics toolbox
            phase_diffs_all_trials = phase_diffs_all_trials(phase_diffs_all_trials(:,6) < defaults_subj.alpha, :);
        else
            phase_diffs_all_trials(:,6) = missing;
        end


        %% Assign each trial to one of four phase bins

        % Sort the matrix by phase difference values
        phase_diffs_all_trials_sorted = sortrows(phase_diffs_all_trials,1); 

        % Equal-sized bins: as in Wang et al. (2023), each phase bin has the same amount of trials
        if inputBins == "Equal"
            [idx1, idx2, idx3, idx4, phases] = bin_phases_equal(phase_diffs_all_trials_sorted(:,1)); 
        % Fixed bins: force limits on the unit circle -> more accurate reassignment, with the caveat of unequal trial numbers per bin
        elseif inputBins == "Fixed"
            [idx1, idx2, idx3, idx4, phases] = bin_phases_fixed(phase_diffs_all_trials_sorted(:,1));
        end
       
        % Collect per-subject counts for each phase bin, for group plot
        all_subj_bin_counts(s, :) = [numel(idx1) numel(idx2) numel(idx3) numel(idx4)];

        % Add a column to the sorted phase diffs matrix with the reassigned phase bin
        phase_diffs_all_trials_sorted(idx1, 7) = 0;
        phase_diffs_all_trials_sorted(idx2, 7) = 90;
        phase_diffs_all_trials_sorted(idx3, 7) = 180;
        phase_diffs_all_trials_sorted(idx4, 7) = 270;
      
        % Plot the distribution of trials per phase bin for this subject
        f = figure();
        subplot(2,2,1)
        rose(phases(idx1))
        title(sprintf('Bin 1 (n = %d)', numel(idx1)))
        subplot(2,2,2)
        rose(phases(idx2))
        title(sprintf('Bin 2 (n = %d)', numel(idx2)))
        subplot(2,2,3)
        rose(phases(idx3))
        title(sprintf('Bin 3 (n = %d)', numel(idx3)))
        subplot(2,2,4)
        rose(phases(idx4))
        title(sprintf('Bin 4 (n = %d)', numel(idx4)))
        % Store & close
        saveas(f, fullfile(paths.outputs.multi_ind_phases, [subj_code '_phases.jpg']));        
        close(f)


        %% Compute trial-level power to add to output table

        % Get normalized evoked power at the visual & auditory ROIs per trial 
        if strcmp(defaults_subj.normalize, 'baseline')
            avg_time_freq = false;  % don't average over time, to allow for baseline correction
        else % balanced or shuffle
            avg_time_freq = true; % average over time & freq, else the data has too many dimensions
        end
        power_vis = compute_power(source_ROI_vis, defaults_subj, false, avg_time_freq);
        power_aud = compute_power(source_ROI_aud, defaults_subj, false, avg_time_freq);

        % Normalize by the method chosen
        power_vis_norm = normalize_output(source_ROI_vis, power_vis, defaults_subj, defaults_subj.normalize);
        power_aud_norm = normalize_output(source_ROI_aud, power_aud, defaults_subj, defaults_subj.normalize);

        % Average across time & frequency, if baseline normalization was chosen
        if avg_time_freq == false
            power_vis_norm = average_time_freq(power_vis_norm, defaults_subj);
            power_aud_norm = average_time_freq(power_aud_norm, defaults_subj);
        end

        % Match trial numbers to power values (in case of any missing trials)
        nr_trials = length(power_vis_norm.trialinfo); % total number of sorted trials
        power_sources_norm = NaN(nr_trials, 3);
        for j = 1:length(power_sources_norm)
            if iscell(power_vis_norm.trialinfo)
                power_sources_norm(j,1) = power_vis_norm.trialinfo{j,1}.trialnum;  % original trial number
            else
                power_sources_norm(j,1) = power_vis_norm.trialinfo(j, defaults_subj.pair_trialinfo);
            end
            power_sources_norm(j,2) = power_vis_norm.powspctrm(j); % power at the visual source for this trial
            power_sources_norm(j,3) = power_aud_norm.powspctrm(j); % power at the auditory source for this trial
        end
    
        % Match values to reordered trial numbers in the output array
        % (accounts for any missing trials in either array)
        for j = 1:length(phase_diffs_all_trials_sorted)
            trial_num = phase_diffs_all_trials_sorted(j,3);
            match = (power_sources_norm(:,1) == trial_num);
            if any(match)
                idx = find(match, 1);
                phase_diffs_all_trials_sorted(j,8) = power_sources_norm(idx,2);
                phase_diffs_all_trials_sorted(j,9) = power_sources_norm(idx,3);
            else 
                phase_diffs_all_trials_sorted(j,8) = NaN;
                phase_diffs_all_trials_sorted(j,9) = NaN;
            end
        end


        %% Compute permuted standard deviation of recall accuracy
        assert(nr_trials == size(phase_diffs_all_trials_sorted, 1), ...
            'Mismatch between power trial count and phase diff trial count for %s', subj_code);

        % Calculate standard deviation of the 4 phase bins, with trials in shuffled order
        nperm = defaults_subj.nperm_beh_std;
        std_all = zeros(nperm,1);
        rng(defaults_subj.seed); % use a seed for replicability, and same random order for all subjects
        for j = 1:nperm
            newbin = randsample(1:nr_trials, nr_trials); 
            newidx1 = idx1;
            newidx2 = idx2;
            newidx3 = idx3;
            newidx4 = idx4;
            bin_means = [
            mean(phase_diffs_all_trials_sorted(newbin(newidx1),2), 'omitnan')
            mean(phase_diffs_all_trials_sorted(newbin(newidx2),2), 'omitnan')
            mean(phase_diffs_all_trials_sorted(newbin(newidx3),2), 'omitnan')
            mean(phase_diffs_all_trials_sorted(newbin(newidx4),2), 'omitnan')
            ];
            bin_means = bin_means(~isnan(bin_means)); % remove empty bins
            if numel(bin_means) > 1
                std_all(j,1) = std(bin_means);
            else
                std_all(j,1) = NaN;
            end
        end
        avg_std = mean(std_all);

        % Store values for group plot
        % Choose which opposite phase pair to highlight for this study
        switch defaults_subj.phase_condition
            case '0_180'
                idxA = idx1;
                idxB = idx3;
                phaseLabelA = '0°';
                phaseLabelB = '180°';

            case '90_270'
                idxA = idx2;
                idxB = idx4;
                phaseLabelA = '90°';
                phaseLabelB = '270°';

            otherwise
                error('defaults.phase_condition must be ''0_180'' or ''90_270''.');
        end

        % Store values for group plot
        all_subj_accuracy(s,1) = mean(phase_diffs_all_trials_sorted(idxA,2), 'omitnan'); % average recall accuracy
        all_subj_accuracy(s,2) = mean(phase_diffs_all_trials_sorted(idxB,2), 'omitnan');
        all_subj_accuracy(s,3) = avg_std; % permuted standard deviation

        overall_mean_acc = mean(phase_diffs_all_trials_sorted(:,2), 'omitnan');
        all_subj_accuracy(s,4) = (all_subj_accuracy(s,1) - overall_mean_acc) / avg_std;  % Normalized accuracy for bin: Subtract mean memory performance across all trials and divide by mean STD of this subject
        all_subj_accuracy(s,5) = (all_subj_accuracy(s,2) - overall_mean_acc) / avg_std;  % Normalized accuracy


        %% Output table per subject, added to group table
        
        if isempty(group_lookup) || height(group_lookup) == 0

            table_subj = table( ...
                repmat(string(subj_code), nr_trials, 1), ... % subject code as a string to allow for non-numeric codes (e.g., "EXP01"); char not appropriate for 2-digit codes
                phase_diffs_all_trials_sorted(:,3), ...   % trialnum
                phase_diffs_all_trials_sorted(:,2), ...   % remembered (1/0)
                (phase_diffs_all_trials_sorted(:,2) - mean(phase_diffs_all_trials_sorted(:,2)))./avg_std, ... % normalized accuracy
                phase_diffs_all_trials_sorted(:,1), ...   % phase (rad)
                phase_diffs_all_trials_sorted(:,7), ... % reassigned phase bin
                phase_diffs_all_trials_sorted(:,4), ...   % r
                phase_diffs_all_trials_sorted(:,5), ...   % p
                phase_diffs_all_trials_sorted(:,6), ...   % corrected p
                phase_diffs_all_trials_sorted(:,8), ... % evoked power at the visual ROI
                phase_diffs_all_trials_sorted(:,9), ... % evoked power at the merged auditory ROI
                'VariableNames', {'subj','trialnum','remembered','remembered_norm','phase_rad','mean_phase_bin_deg','r','p','p_corr','power_vis','power_aud'} ...
                );
        else
            table_subj = table( ...
                repmat(string(subj_code), nr_trials, 1), ...
                repmat(subj_group, nr_trials, 1), ...
                phase_diffs_all_trials_sorted(:,3), ...
                phase_diffs_all_trials_sorted(:,2), ...
                (phase_diffs_all_trials_sorted(:,2) - mean(phase_diffs_all_trials_sorted(:,2)))./avg_std, ...
                phase_diffs_all_trials_sorted(:,1), ...
                phase_diffs_all_trials_sorted(:,7), ...
                phase_diffs_all_trials_sorted(:,4), ...
                phase_diffs_all_trials_sorted(:,5), ...
                phase_diffs_all_trials_sorted(:,6), ...
                phase_diffs_all_trials_sorted(:,8), ...
                phase_diffs_all_trials_sorted(:,9), ...
                'VariableNames', {'subj','group','trialnum','remembered','remembered_norm','phase_rad','mean_phase_bin_deg','r','p','p_corr','power_vis','power_aud'} ...
                );
        end
    
        % Append to group table (not preallocated due to differing numbers of trials)
        data_for_stats = [data_for_stats; table_subj]; 


        %% Compute ERPs per reassigned phase bin, for grand average plots & phase tests

        % Time of interest
        cfg = [];
        cfg.latency = defaults_subj.trial_buffered;
        source_aud_filt = ft_selectdata(cfg, source_aud_filt);
        source_vis_filt = ft_selectdata(cfg, source_vis_filt);
        
        % Bin 0
        [ERP_source.aud_0{s,1}, ERP_source.vis_0{s,1}] = compute_ERP_source_bin(phase_diffs_all_trials_sorted, idx1, source_aud_filt, source_vis_filt, defaults_subj);
        % Bin 90
        [ERP_source.aud_90{s,1}, ERP_source.vis_90{s,1}] = compute_ERP_source_bin(phase_diffs_all_trials_sorted, idx2, source_aud_filt, source_vis_filt, defaults_subj);
        % Bin 180
        [ERP_source.aud_180{s,1}, ERP_source.vis_180{s,1}] = compute_ERP_source_bin(phase_diffs_all_trials_sorted, idx3, source_aud_filt, source_vis_filt, defaults_subj);
        % Bin 270
        [ERP_source.aud_270{s,1}, ERP_source.vis_270{s,1}] = compute_ERP_source_bin(phase_diffs_all_trials_sorted, idx4, source_aud_filt, source_vis_filt, defaults_subj);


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

% Store the table with all data for all subjects, to be used in the analysis notebook
writetable(data_for_stats, fullfile(paths.outputs.multi_results, ['data-for-stats' fileExtFull '.csv']))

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


%% Calculate Grand Average ERPs

conditions = fieldnames(ERP_source);
for i=1:numel(conditions)
    cond = conditions{i};

    % Clear from empty data (not handled by ft_timelockgrandaverage())
    ERP_source.(cond) = ERP_source.(cond)(~cellfun(@isempty, ERP_source.(cond)));

    % Grand-average ERPs by ROI / bin
    if ~isempty(ERP_source.(conditions{i}))
        ERPs_GA.(cond) = ft_timelockgrandaverage([], ERP_source.(cond){:});
    else 
        ERPs_GA.(cond) = [];
        fprintf('\n⚠ WARNING: No ERPs to create a grand average for bin %s\n', cond)
    end
end


%% Get phase differences between auditory and visual sources at each offset

% Overwrite the grand average ERPs by the z-score normalized ones for the plots, and get V-A phase diff for plot
[ERPs_GA.vis_0, ERPs_GA.aud_0, phase_diff_0] = compute_group_phase_diff(ERPs_GA, '0', defaults);
[ERPs_GA.vis_90, ERPs_GA.aud_90, phase_diff_90] = compute_group_phase_diff(ERPs_GA, '90', defaults);
[ERPs_GA.vis_180, ERPs_GA.aud_180, phase_diff_180] = compute_group_phase_diff(ERPs_GA, '180', defaults);
[ERPs_GA.vis_270, ERPs_GA.aud_270, phase_diff_270] = compute_group_phase_diff(ERPs_GA, '270', defaults);

%% Plot: 0º and 90º bins

% Define consistent aesthetics
colors.vis = [0.8 0.4 0]; % orange
colors.aud = [0 0.45 0.7]; % blue
colors.zoom = [0.8 0.8 0.8];
colors.hist = [0.8 0.6 0.7];
limits.fullERP.x = [0.5 2.5];
limits.fullERP.y = [-6.5 6.5];
limits.zoom.x_start = 1;
limits.zoom.x_end = 1.2;
limits.zoom.y_start = -6.5;
limits.zoom.y_end = 6.5;
time_axis = ERP_source.vis_90{1,1}.time;

% Open a full-screen figure
fbin12=figure;
fbin12.Units='normalized';
fbin12.OuterPosition=[0 0 1 1]; 

% Bin 0, time series ERP, full trial
subplot(3,6,1:3);
plot(time_axis, ERPs_GA.vis_0,'LineWidth',1,'Color', colors.vis), xlim(limits.fullERP.x), ylim(limits.fullERP.y), title('Phase bin 0º');
hold on;
plot(time_axis, ERPs_GA.aud_0,'LineWidth',1,'Color', colors.aud), xlim(limits.fullERP.x), ylim(limits.fullERP.y)
ylabel('Normalised Amplitude');
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';
fill([limits.zoom.x_start limits.zoom.x_start limits.zoom.x_end limits.zoom.x_end], ...
    [limits.zoom.y_start limits.zoom.y_end limits.zoom.y_end limits.zoom.y_start], ...
    colors.zoom,'FaceAlpha',.4,'EdgeAlpha',0)

% Bin 0, time series ERP, zoom-in
subplot(3,6,7:9);
plot(time_axis, ERPs_GA.vis_0,'LineWidth',2,'Color', colors.vis), xlim([limits.zoom.x_start limits.zoom.x_end]), ylim([limits.zoom.y_start limits.zoom.y_end])
hold on;
plot(time_axis, ERPs_GA.aud_0,'LineWidth',2,'Color', colors.aud), xlim([limits.zoom.x_start limits.zoom.x_end]), ylim([limits.zoom.y_start limits.zoom.y_end])
xlabel('Time (s)')
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';

% Bin 90, time series ERP, full trial
subplot(3,6,4:6);
plot(time_axis, ERPs_GA.vis_90,'LineWidth',1,'Color', colors.vis), xlim(limits.fullERP.x), ylim(limits.fullERP.y), title('Phase bin 90º');
hold on;
plot(time_axis, ERPs_GA.aud_90,'LineWidth',1,'Color', colors.aud), xlim(limits.fullERP.x), ylim(limits.fullERP.y)
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';
fill([limits.zoom.x_start limits.zoom.x_start limits.zoom.x_end limits.zoom.x_end], ...
    [limits.zoom.y_start limits.zoom.y_end limits.zoom.y_end limits.zoom.y_start], ...
    colors.zoom,'FaceAlpha',.4,'EdgeAlpha',0)

% Bin 90, time series ERP, zoom-in
subplot(3,6,10:12);
plot(time_axis, ERPs_GA.vis_90,'LineWidth',2,'Color', colors.vis), xlim([limits.zoom.x_start limits.zoom.x_end]), ylim([limits.zoom.y_start limits.zoom.y_end])
hold on;
plot(time_axis, ERPs_GA.aud_90,'LineWidth',2,'Color', colors.aud), xlim([limits.zoom.x_start limits.zoom.x_end]), ylim([limits.zoom.y_start limits.zoom.y_end])
xlabel('Time (s)')
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';

% Circular histograms 
subplot(3,6,14);
circ_plot(phase_diff_0','hist',[],30,false,true,'linewidth',4,'color',colors.hist)
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';

subplot(3,6,17);
circ_plot(phase_diff_90','hist',[],30,false,true,'linewidth',4,'color',colors.hist)
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';

% Save
saveas(gcf, fullfile(paths.outputs.multi_results, ['phase-distribution-bins12' fileExtFull '.jpg']));
exportgraphics(gcf, fullfile(paths.outputs.multi_results, ['phase-distribution-bins12' fileExtFull '.tiff']),'Resolution',300)


%% PLOT 180 and 270

% Open a full-screen figure
fbin34=figure;
fbin34.Units='normalized';
fbin34.OuterPosition=[0 0 1 1]; 

% Bin 180, time series ERP, full trial
subplot(3,6,1:3);
plot(time_axis, ERPs_GA.vis_180,'LineWidth',1,'Color', colors.vis), xlim(limits.fullERP.x), ylim(limits.fullERP.y), title('Phase bin 180º');
hold on;
plot(time_axis, ERPs_GA.aud_180,'LineWidth',1,'Color', colors.aud), xlim(limits.fullERP.x), ylim(limits.fullERP.y)
ylabel('Normalised Amplitude')
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';
fill([limits.zoom.x_start limits.zoom.x_start limits.zoom.x_end limits.zoom.x_end], ...
    [limits.zoom.y_start limits.zoom.y_end limits.zoom.y_end limits.zoom.y_start], ...
    colors.zoom,'FaceAlpha',.4,'EdgeAlpha',0)

% Bin 180, time series ERP, zoom-in
subplot(3,6,7:9);
plot(time_axis, ERPs_GA.vis_180,'LineWidth',2,'Color', colors.vis), xlim([limits.zoom.x_start limits.zoom.x_end]), ylim([limits.zoom.y_start limits.zoom.y_end])
hold on;
plot(time_axis, ERPs_GA.aud_180,'LineWidth',2,'Color', colors.aud), xlim([limits.zoom.x_start limits.zoom.x_end]), ylim([limits.zoom.y_start limits.zoom.y_end])
xlabel('Time (s)')
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';

% Bin 270, time series ERP, full trial
subplot(3,6,4:6);
plot(time_axis, ERPs_GA.vis_270,'LineWidth',1,'Color', colors.vis), xlim(limits.fullERP.x), ylim(limits.fullERP.y), title('Phase bin 270º');
hold on;
plot(time_axis, ERPs_GA.aud_270,'LineWidth',1,'Color', colors.aud), xlim(limits.fullERP.x), ylim(limits.fullERP.y)
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';
fill([limits.zoom.x_start limits.zoom.x_start limits.zoom.x_end limits.zoom.x_end], ...
    [limits.zoom.y_start limits.zoom.y_end limits.zoom.y_end limits.zoom.y_start], ...
    colors.zoom,'FaceAlpha',.4,'EdgeAlpha',0)

% Bin 270, time series ERP, zoom-in
subplot(3,6,10:12);
plot(time_axis, ERPs_GA.vis_270,'LineWidth',2,'Color', colors.vis), xlim([limits.zoom.x_start limits.zoom.x_end]), ylim([limits.zoom.y_start limits.zoom.y_end])
hold on;
plot(time_axis, ERPs_GA.aud_270,'LineWidth',2,'Color', colors.aud), xlim([limits.zoom.x_start limits.zoom.x_end]), ylim([limits.zoom.y_start limits.zoom.y_end])
xlabel('Time (s)')
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';

% % Circular histograms 
subplot(3,6,14);
circ_plot(phase_diff_180','hist',[],30,false,true,'linewidth',4,'color',colors.hist)
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';

subplot(3,6,17);
circ_plot(phase_diff_270','hist',[],30,false,true,'linewidth',4,'color',colors.hist)
ax = gca; ax.FontSize = 16; ax.FontName = 'Arial';

% Save
saveas(gcf, fullfile(paths.outputs.multi_results, ['phase-distribution-bins34' fileExtFull '.jpg']));
exportgraphics(gcf, fullfile(paths.outputs.multi_results, ['phase-distribution-bins34' fileExtFull '.tiff']),'Resolution',300)


%% Plot: per-subject counts per bin (0°, 90°, 180°, 270°)

% Keep only rows actually filled (in case some subjects were skipped)
valid_rows = all(~isnan(all_subj_bin_counts), 2);
counts = all_subj_bin_counts(valid_rows, :);

% X positions for bins
x = 1:4;

figure('Name','Bin counts per subject by group');

if ~use_groups
    % Light grey subject traces with transparency
    for r = 1:size(counts,1)
        try
            plot(x, counts(r,:), '-', 'LineWidth', 1, 'Color', [0.5 0.5 0.5 0.25]);
        catch
            p = plot(x, counts(r,:), '-', 'LineWidth', 1, 'Color', [0.7 0.7 0.7]);
            p.Color(4) = 0.25;
        end
        hold on;
    end

    % Mean and SEM (NaN-robust)
    mean_counts = mean(counts, 1, 'omitnan');
    sem_counts  = std(counts, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(counts), 1));

    % --- SEM error bars (no caps)
    errorbar(x, mean_counts, sem_counts, 'LineStyle','none', ...
        'LineWidth', 1.8, 'Color', [0 0 0], 'CapSize', 0);

    % Mean line (on top)
    plot(x, mean_counts, '-o', 'LineWidth', 2.5, ...
        'Color', [0 0 0], 'MarkerFaceColor', [0 0 0]);

    % Aesthetics
    xlim([0.8 4.2]);
    ylim([min(min(all_subj_bin_counts))-1 max(max(all_subj_bin_counts))+1]);
    xticks(1:4);
    xticklabels({'0°','90°','180°','270°'});
    xlabel('Realigned phase bin');
    ylabel('Number of trials kept per phase bin');
%     title('Trials per phase bin (per subject traces + mean ± SEM)');
    set(gca, 'FontSize', 14, 'FontName', 'Arial');
    box off; grid off;
else
    % plot groups
    plot_groups = all_subj_groups(valid_rows);
    unique_groups = unique(plot_groups);
    unique_groups = unique_groups(~ismissing(unique_groups));
    nGroups = numel(unique_groups);

    for g = 1:nGroups
        subplot(1, nGroups, g); hold on;

        this_group = unique_groups(g);
        grp_idx = plot_groups == this_group;
        grp_counts = counts(grp_idx, :);
        nSubj = size(grp_counts, 1);

        for r = 1:size(grp_counts,1)
            try
                plot(x, grp_counts(r,:), '-', 'LineWidth', 1, 'Color', [0.5 0.5 0.5 0.25]);
            catch
                p = plot(x, grp_counts(r,:), '-', 'LineWidth', 1, 'Color', [0.7 0.7 0.7]);
                p.Color(4) = 0.25;
            end
        end

        mean_counts = mean(grp_counts, 1, 'omitnan');
        sem_counts  = std(grp_counts, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(grp_counts), 1));

        errorbar(x, mean_counts, sem_counts, 'LineStyle','none', ...
            'LineWidth', 1.8, 'Color', [0.85 0.1 0.1], 'CapSize', 0);

        plot(x, mean_counts, '-o', 'LineWidth', 2.5, ...
            'Color', [0.85 0.1 0.1], 'MarkerFaceColor', [0.85 0.1 0.1]);

        xlim([0.8 4.2]);
        ylim([min(counts(:))-1 max(counts(:))+1]);
        xticks(1:4);
        xticklabels({'0°','90°','180°','270°'});
        xlabel('Phase bin');
        ylabel('Number of trials kept');
        title(sprintf('%s (n = %d)', char(this_group), nSubj));
        set(gca, 'FontSize', 14, 'FontName', 'Arial');
        box off; grid off;
    end
end

% Store
saveas(gcf, fullfile(paths.outputs.multi_results, ['trials-per-bin' fileExtFull '.jpg']));
exportgraphics(gcf, fullfile(paths.outputs.multi_results, ['trials-per-bin' fileExtFull '.tiff']),'Resolution',300)


%% Plot: subject-wise recall accuracy 

data = all_subj_accuracy(:,1:2); % raw recall accuracy for selected phase pair. Use columns 4:5 for normalized recall accuracy
valid_rows = all(~isnan(data), 2);
data = data(valid_rows, :);
nSubj = size(data,1);

if ~use_groups
    % --- plot each subject's line ---
    for s = 1:nSubj
        plot([1 2], data(s,:), '-o', ...
            'Color', [0.75 0.75 0.75], ...
            'MarkerFaceColor', [0.75 0.75 0.75], ...
            'LineWidth', 1);
        hold on;
    end

    % --- overlay mean ± SEM ---
    meanVals = mean(data, 'omitnan');
    steVals  = std(data, 'omitnan') ./ sqrt(nSubj);

    errorbar(1:2, meanVals, steVals, '-o', ...
        'Color', [0 0 0], ...
        'MarkerFaceColor', [0 0 0], ...
        'LineWidth', 2.5);

    % --- aesthetics ---
    xlim([0.8 2.2]);
    xticks([1 2]);
    xticklabels({phaseLabelA, phaseLabelB});
    xlabel('Realigned phase bin');
    ylabel('Average recall accuracy');
    set(gca, 'FontSize', 14, 'FontName', 'Arial');
    box off;

else
    plot_groups = all_subj_groups(valid_rows);
    unique_groups = unique(plot_groups);
    unique_groups = unique_groups(~ismissing(unique_groups));
    nGroups = numel(unique_groups);

    figure('Name','SubjectwiseRecall by group');

    for g = 1:nGroups
        subplot(1, nGroups, g); hold on;

        this_group = unique_groups(g);
        grp_idx = plot_groups == this_group;
        grp_data = data(grp_idx, :);
        nSubj = size(grp_data,1);

        for s = 1:nSubj
            plot([1 2], grp_data(s,:), '-o', ...
                'Color', [0.75 0.75 0.75], ...
                'MarkerFaceColor', [0.75 0.75 0.75], ...
                'LineWidth', 1);
        end

        meanVals = mean(grp_data, 'omitnan');
        steVals  = std(grp_data, 'omitnan') ./ sqrt(nSubj);

        errorbar(1:2, meanVals, steVals, '-o', ...
            'Color', [0.8 0.4 0], ...
            'MarkerFaceColor', [0.8 0.4 0], ...
            'LineWidth', 2.5);

        xlim([0.8 2.2]);
        xticks([1 2]);
        xticklabels({phaseLabelA, phaseLabelB});
        xlabel('Realigned phase bin');
        ylabel('Average recall accuracy');
        title(sprintf('%s (n = %d)\n%s = %.2f, %s = %.2f', ...
            char(this_group), nSubj, phaseLabelA, meanVals(1), phaseLabelB, meanVals(2)));
        set(gca, 'FontSize', 14, 'FontName', 'Arial');
        box off;
    end
end

% Store
saveas(gcf, fullfile(paths.outputs.multi_results, ['realigned-trial-accuracy-' defaults_subj.phase_condition fileExtFull '.jpg']));
exportgraphics(gcf, fullfile(paths.outputs.multi_results, ['realigned-trial-accuracy-' defaults_subj.phase_condition fileExtFull '.tiff']),'Resolution',300)


end