function output_norm = normalize_output(data_trials, power_or_itpc, foi, normalize)
% NORMALIZE_OUTPUT - Normalize ITPC or power values for better comparison across subjects
%
% Inputs:
%   data_trials (struct): Fieldtrip data structure with data for multiple trials
%   power_or_itpc (struct): Output of either compute_power() or compute_itpc()
%   foi (double): Frequency of interest, usually the stimulation frequency 
%   normalize (ch): Either 'baseline' for baseline normalization or 'shuffle' for a permuted randomized normalization
%
% Outputs:
%   output_norm (struct): Same structure as power_or_itpc but with normalized itpc or power values

% Check if the input is a power or ITPC struct
if isfield(power_or_itpc, 'powspctrm')
    output_type = 'powspctrm';
    output_true = power_or_itpc.powspctrm; % for shuffle normalization
elseif isfield(power_or_itpc, 'itpc')
    output_type = 'itpc';
    output_true = power_or_itpc.itpc; % for shuffle normalization
end

    
%% Option 1: normalize by shuffled data
% This is the only valid option for data averaged across timepoints (one value per trial)

if strcmp(normalize, 'shuffle')


    %% Configure parameters

    % Check if output was computed at trial or ERP level 
    if isfield(power_or_itpc, 'trialinfo') && (length(power_or_itpc.trialinfo) >1) % trial level
        avg_trials = false; 
    else 
        avg_trials = true; % always the case for ITPC
    end

    % Check if output was averaged across time and frequency
    if strcmp(power_or_itpc.cfg.avgovertime, 'yes') && strcmp(power_or_itpc.cfg.avgoverfreq, 'yes') % one value per source
        avg_time_freq = true;
    else
        avg_time_freq = false;
    end


    %% Permutation
    % This minimizes output variability due to the randomly shuffled data used to normalize

    % Define randomisation method
    seed = 0; % this ensures replicability; the choice of seed should not matter given enough permutations
    n_permutations = 10; % TODO: update this value after systematic testing
    rng(seed);
    output_permutations = NaN(length(power_or_itpc.label), n_permutations);

    for i = 1:n_permutations
        % Shuffle the data
        shuffled_data_i = shuffle_data(data_trials, foi);
    
        % Compute power or itpc for the shuffled data akin to the non-shuffled data
        if strcmp(output_type, 'powspctrm')
            output_shuffled_i = compute_power(shuffled_data_i, foi, avg_trials, avg_time_freq); 
            output_shuffled_i = output_shuffled_i.powspctrm;
        elseif strcmp(output_type, 'itpc')
            output_shuffled_i = compute_itpc(shuffled_data_i, foi, avg_time_freq);
            output_shuffled_i = output_shuffled_i.itpc;
        end
    
        % Normalize true output by shuffled output and store
        output_permutations(:,i) =  (output_true - output_shuffled_i) ./ output_shuffled_i;
    end

    % Average across permutations
    output_norm = power_or_itpc; % the output structure
    output_norm.(output_type) = mean(output_permutations, 2); % mean across columns; use 'omitnan' if needed


%% Option 2: baseline normalization

elseif strcmp(normalize, 'baseline') 
    cfg = [];
    cfg.baseline     = [-1 0];  
    cfg.baselinetype = 'relchange'; % relative change from baseline: data - baseline ./ baseline         

    % Check if the baseline exists
    if min(power_or_itpc.time) > -1
        fprintf('WARNING: There is no valid baseline; power could not be normalized!')
        output_norm = [];
    else
        % Normalize by the baseline
        output_norm = ft_freqbaseline(cfg, power_or_itpc);
    end

end
end