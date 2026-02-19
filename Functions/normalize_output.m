function [perms_mat, output_norm] = normalize_output(data_trials, power_or_itpc, defaults, normalize)
% NORMALIZE_OUTPUT - Normalize ITPC or power values for better comparison across subjects
% This handles input data regardless of whether they have been averaged by time / freq / trial / channel or not
%
% Inputs:
%   data_trials (struct): Fieldtrip data structure with data for multiple trials
%   power_or_itpc (struct): Output of either compute_power() or compute_itpc()
%   defaults (struct): Default project variables, including .foi, .seed, .baseline
%   normalize (ch): 'baseline' for baseline normalization; 'shuffle' for a permuted randomized normalization; 'balanced' for a deterministic balanced jitter across trials
%
% Outputs:
%   output_norm (struct): Same structure as power_or_itpc but with normalized itpc or power values


% Check if the input is a power or ITPC struct
output_type = check_if_power_or_itpc(power_or_itpc);
    
%% Option 1: normalize by shuffled data
% This is the only valid option for data averaged across timepoints (one value per trial)

if strcmp(normalize, 'shuffle')


    %% Configure parameters

    % % Check if output was computed at trial or ERP level (both valid)
    % if isfield(power_or_itpc, 'trialinfo') && (length(power_or_itpc.trialinfo) >1) % trial level
    %     avg_trials = false; 
    % else 
    %     avg_trials = true; % always the case for ITPC
    % end

    % Check if values have been averaged across time and frequency
    if (length(power_or_itpc.time) > 1) || (length(power_or_itpc.freq) > 1) 
        avg_time_freq = false;
    else
        avg_time_freq = true;
    end


    %% Permutation
    % This minimizes output variability due to the randomly shuffled data used to normalize

    % Define randomisation method
    rng(defaults.seed); % this ensures replicability and same random order for all subjects; the choice of seed should not matter given enough permutations
    n_permutations = defaults.n_perm_shuffle; % TODO: update this value (defaults struct) after systematic testing
    output_permutations = cell(1,n_permutations); % a cell to handle inputs of varying dimensions

    % TEMP: return permutation matrix
    perms_mat = zeros(length(data_trials.label),n_permutations);

    % Get the true powerspectrum and check if the dimensions are handled
    output_true = power_or_itpc.(output_type); % the real value(s) to be normalized
    if ndims(output_true) > 2 % neither a 2D array nor a scalar
        fprintf("\n⚠ A powspctrm/itpc with more than 2 dimensions is not yet handled by the normalize_output() function! ⚠\n")
        output_norm = [];
        return
    end

    for i = 1:n_permutations
        % Shuffle the data
        shuffled_data_i = shuffle_data(data_trials, defaults.foi);
    
        % Compute power or itpc for the shuffled data akin to the non-shuffled data
        if output_type == "powspctrm"
            output_shuffled_struct = compute_power(shuffled_data_i, defaults, true, avg_time_freq); % always averaged across trials to mitigate noise 
            output_shuffled_i = output_shuffled_struct.powspctrm;
        elseif output_type == "itpc"
            output_shuffled_struct = compute_itpc(shuffled_data_i, defaults, avg_time_freq); % always averaged across trials by definition
            output_shuffled_i = output_shuffled_struct.itpc;
        end
    
        % Normalize true output by shuffled output and store
        output_permutations{i} = (output_true - output_shuffled_i) ./ output_shuffled_i; % A./B divides each element of A by B (if an integer) or the corresponding element of B (if an array of the same size)
        % TEMP: store outputs in a matrix
        perms_mat(:,i) = (output_true - output_shuffled_i) ./ output_shuffled_i;
    end

    % Prepare for averaging - this handles inputs that have or have not been averaged across time, freq, channels, trials...
    output_dims = ndims(output_permutations{1}); % the dimensions of one cell element
    output_permutations_matrix = cat(output_dims+1, output_permutations{:}); % one extra dimension, as we're concatenating all cells
    
    % Average across permutations and store in a structure equivalent to the input structure
    output_norm = power_or_itpc; % the output structure
    output_norm.(output_type) = mean(output_permutations_matrix, output_dims+1); % mean across the extra dimension


%% Option 2: baseline normalization

elseif strcmp(normalize, 'baseline') 
    cfg = [];
    cfg.baseline     = defaults.baseline;
    cfg.baselinetype = 'relchange'; % relative change from baseline: data - baseline ./ baseline     
    cfg.parameter =  convertStringsToChars(output_type);

    % Check if the baseline exists
    if min(power_or_itpc.time) > defaults.baseline(1)
        fprintf('WARNING: The input data starts at %d, but the defined baseline period starts at %d. \nOutput could not be normalized!', min(power_or_itpc.time), defaults.baseline(1))
        output_norm = [];
    else
        % Normalize by the baseline
        output_norm = ft_freqbaseline(cfg, power_or_itpc);
    end

%% Option 3: Balanced control (jitter-based)
% same pattern of random permutations but using deterministic balanced
% jitter regimes

elseif strcmp(normalize, 'balanced')
    
    % Check if the input is a power or ITPC struct
    output_type = check_if_power_or_itpc(power_or_itpc);
    
    % Check if values have been averaged across time and frequency
    if (length(power_or_itpc.time) > 1) || (length(power_or_itpc.freq) > 1)
        avg_time_freq = false;
    else
        avg_time_freq = true;
    end
    
    % Get the true powerspectrum and check if the dimensions are handled
    output_true = power_or_itpc.(output_type); % the real value(s) to be normalized
    if ndims(output_true) > 2
        fprintf("\n⚠ A powspctrm/itpc with more than 2 dimensions is not yet handled by normalize_output() ⚠\n")
        output_norm = [];
        return
    end

    fs = data_trials.fsample;
    t_cycle = 1/defaults.foi;  half_t = t_cycle/2;

    n_bins = 10; % bins 
    n_iterations = n_bins; % regimes

    % symmetric bin centers in seconds
    edges_s   = linspace(-half_t, +half_t, n_bins+1);
    centers_s = (edges_s(1:end-1) + edges_s(2:end))/2;
    bin_shift_samp = round(centers_s * fs);     % 1 x n_bins

    n_trials = numel(data_trials.trial);
    
    % create latin square
    bins = zeros(n_trials, n_iterations);
    for iter = 1:n_iterations
        bins(:,iter) = mod((0:n_trials-1) + (iter-1), n_bins) + 1;
    end

    output_jittered = cell(1, n_iterations);

    for iter = 1:n_iterations

        % Convert to per-trial shifts
        shifts_iter = bin_shift_samp(bins(:,iter));

        % Apply jitter to samples
        jittered_data = apply_circshift_trials(data_trials, shifts_iter);

        % Compute power or itpc for the shifted data
        if output_type == "powspctrm"
            output_jittered_struct = compute_power(jittered_data, defaults, true, avg_time_freq);
            output_jittered_temp  = output_jittered_struct.powspctrm;
        elseif output_type == "itpc"
            output_jittered_struct = compute_itpc(jittered_data, defaults, avg_time_freq);
            output_jittered_temp  = output_jittered_struct.itpc;
        end

        % Normalize true output by shuffled output and store
        output_jittered{iter} = (output_true - output_jittered_temp) ./ output_jittered_temp; % A./B divides each element of A by B (if an integer) or the corresponding element of B (if an array of the same size)

    end
    
    % Average control across iterations
    output_dims = ndims(output_jittered{1});
    jittered_matrix = cat(output_dims+1,  output_jittered{:});
    control_std  = std(jittered_matrix, 0, output_dims+1);

    % Contrast (maybe we should use dB for power for stability?)
    % Average across permutations and store in a structure equivalent to the input structure
    output_norm = power_or_itpc; % the output structure
    output_norm.(output_type) = mean(jittered_matrix, output_dims+1); % mean across the extra dimension
end
end
