function output = compute_trial_phase_diff(source_aud_angle, source_vis_angle, defaults, trialcodes, response)
% COMPUTE_TRIAL_PHASE_DIFF - Compute the true phase difference between a visual and an auditory source for a subset of trials
%
% Inputs:
%   source_aud_angle (struct): Fieldtrip data structure with trial data as Hilbert angle time series (output of
%                               ft_preprocessing() with cfg.hilbert = 'angle') -> auditory averaged ROI
%   source_vis_angle (struct): The equivalent for the visual ROI
%   defaults (struct): Default project variables, including .trial_buffered
%   trialcodes (struct): Study-specific numeric codes for the trial conditions, with the fields .beh.correct and
%                        .beh.incorrect each containing one integer (usually 1 and 0)
%   response (ch): 'correct' or 'incorrect'
%
% Outputs:
%   output (double): A matrix containing trial-level data. Columns: mean vis-aud phase difference | response code | trial
%   nr | circular r value | rayleigh p-value


% Select trials for correct or incorrect responses only, as indicated
cfg = [];
if iscell(source_aud_angle.trialinfo)
    cfg.trials = find(cell2mat(cellfun(@(x) x.sme == trialcodes.beh.(response) , source_aud_angle.trialinfo, 'UniformOutput', false)));
else
    cfg.trials = find(source_aud_angle.trialinfo(:,defaults.beh_trialinfo) == trialcodes.beh.(response));
end
cfg.latency = defaults.trial_buffered;
source_aud_angle_subset = ft_selectdata(cfg,source_aud_angle);
source_vis_angle_subset = ft_selectdata(cfg,source_vis_angle);
if iscell(source_aud_angle.trialinfo)
    trial_nrs = cell2mat(cellfun(@(x) x.trialnum , source_aud_angle_subset.trialinfo, 'UniformOutput', false)); % The number assigned to each trial
else
    trial_nrs = source_aud_angle_subset.trialinfo(:,defaults.pair_trialinfo); % The number assigned to each trial
end

% Get angle data
aud_angles = source_aud_angle_subset.trial;
vis_angles = source_vis_angle_subset.trial;

% Preallocate output cells 
nr_of_trials = numel(trial_nrs); % The total amount of trials with correct or incorrect responses
aud_unwrapped = cell(1, nr_of_trials);
vis_unwrapped = cell(1, nr_of_trials);
phase_diffs = cell(1, nr_of_trials);

% Select trial timepoints of interest 
time_vec = source_vis_angle_subset.time{1};
t0 = find(time_vec >= defaults.backsort_time_window(1), 1, 'first'); % from...
t1 = find(time_vec >= defaults.backsort_time_window(2), 1, 'first'); % ...to 

fprintf('Trial time axis: %.2f to %.2f s\n', time_vec(1), time_vec(end));
fprintf('t0 = %d → from... %.4f s\n', t0, time_vec(t0));
fprintf('t1 = %d → to... %.4f s\n', t1, time_vec(t1));

for t = 1:nr_of_trials
    % Unwrap phase angles - necessary to compute the mean phase angles per trial
    aud_unwrapped{1,t} = unwrap(aud_angles{1,t});
    vis_unwrapped{1,t} = unwrap(vis_angles{1,t});
    
    % Calculate phase difference of the visual minus auditory source (unwrapped angles) at each trial timepoint between 
    % defaults.backsort_time_window(1) and defaults.backsort_time_window(2) s post stimulus onset, in radians (needed for circ_r)
    phase_diffs{1,t} = vis_unwrapped{1,t}(t0:t1) - aud_unwrapped{1,t}(t0:t1); 
end

if isfield(defaults, 'pair_repetitions') && defaults.pair_repetitions
    pair_ids  = unique(trial_nrs);
    nr_of_output = numel(pair_ids);
    mean_phase_diffs = zeros(nr_of_output, 1);
    circular_r = zeros(nr_of_output, 1);
    rayleigh_p = zeros(nr_of_output, 1);

    for t = 1:numel(pair_ids)
        current_pair = pair_ids(t);
        idx = trial_nrs == current_pair;

        % Concatenate all timepoints from all repetitions of this pair
        all_timepoints = horzcat(phase_diffs{idx'});

        % Average to one phase difference value per trial
        mean_phase_diffs(t,1) = circ_mean(all_timepoints,[],2); % mean direction of the time points over t1 and t0 s
        mean_phase_diffs(t,1) = mod(mean_phase_diffs(t,1)+pi, 2*pi)-pi; % mod -pi to pi

        % Circular concentration and Rayleigh p-value per trial
        circular_r(t,1) = circ_r(all_timepoints'); % mean resultant vector length for circular data
        rayleigh_p(t,1) = circ_rtest(all_timepoints); % Rayleigh test for non-uniformity of circular data - H0: the population is uniformly distributed around the circle
    end
    trial_nrs = pair_ids;
else
    nr_of_output = nr_of_trials;
    mean_phase_diffs = zeros(nr_of_output, 1);
    circular_r = zeros(nr_of_output, 1);
    rayleigh_p = zeros(nr_of_output, 1);

    for t = 1:nr_of_trials
        % Average to one phase difference value per trial
        mean_phase_diffs(t,1) = circ_mean(phase_diffs{1,t},[],2); % mean direction of the time points over the selected window
        mean_phase_diffs(t,1) = mod(mean_phase_diffs(t,1)+pi, 2*pi)-pi; % mod -pi to pi

        % Circular concentration and Rayleigh p-value per trial
        circular_r(t,1) = mean(circ_r(phase_diffs{1,t}')); % mean resultant vector length for circular data
        rayleigh_p(t,1) = circ_rtest(phase_diffs{1,t}'); % Rayleigh test for non-uniformity of circular data - H0: the population is uniformly distributed around the circle
    end
end

output = [mean_phase_diffs  repmat(trialcodes.beh.(response), nr_of_output, 1)  trial_nrs  circular_r  rayleigh_p];

end