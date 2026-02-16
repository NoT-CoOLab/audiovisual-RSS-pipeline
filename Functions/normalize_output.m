function output_norm = normalize_output(data_trials, power_or_itpc, foi, normalize)
% NORMALIZE_OUTPUT - Normalize ITPC or power values for better comparison across subjects
% This handles input data regardless of whether they have been averaged by time / freq / trial / channel or not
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
output_type = check_if_power_or_itpc(power_or_itpc);
    
%% Option 1: normalize by shuffled data
% This is the only valid option for data averaged across timepoints (one value per trial)

if strcmp(normalize, 'shuffle')


    %% Configure parameters

    % Check if output was computed at trial or ERP level (both valid)
%     if isfield(power_or_itpc, 'trialinfo') && (length(power_or_itpc.trialinfo) >1) % trial level
%         avg_trials = false; 
%     else 
%         avg_trials = true; % always the case for ITPC
%     end

    % Check if values have been averaged across time and frequency
    if (length(power_or_itpc.time) > 1) || (length(power_or_itpc.freq) > 1) 
        avg_time_freq = false;
    else
        avg_time_freq = true;
    end


    %% Permutation
    % This minimizes output variability due to the randomly shuffled data used to normalize

    % Define randomisation method
    seed = 0; rng(seed); % this ensures replicability and same random order for all subjects; the choice of seed should not matter given enough permutations
    n_permutations = 10; % TODO: update this value after systematic testing
    output_permutations = cell(1,n_permutations); % a cell to handle inputs of varying dimensions

    % Get the true powerspectrum and check if the dimensions are handled
    output_true = power_or_itpc.(output_type); % the real value(s) to be normalized
    if ndims(output_true) > 2 % neither a 2D array nor a scalar
        fprintf("\n⚠ A powspctrm/itpc with more than 2 dimensions is not yet handled by the normalize_output() function! ⚠\n")
        output_norm = [];
        return
    end

    for i = 1:n_permutations
        % Shuffle the data
        shuffled_data_i = shuffle_data(data_trials, foi);
    
        % Compute power or itpc for the shuffled data akin to the non-shuffled data
        if output_type == "powspctrm"
            output_shuffled_struct = compute_power(shuffled_data_i, foi, true, avg_time_freq); % always averaged across trials to mitigate noise 
            output_shuffled_i = output_shuffled_struct.powspctrm;
        elseif output_type == "itpc"
            output_shuffled_struct = compute_itpc(shuffled_data_i, foi, avg_time_freq); % always averaged across trials by definition
            output_shuffled_i = output_shuffled_struct.itpc;
        end
    
        % Normalize true output by shuffled output and store
        output_permutations{i} = (output_true - output_shuffled_i) ./ output_shuffled_i; % A./B divides each element of A by B (if an integer) or the corresponding element of B (if an array of the same size)
    end

    % Prepare for averaging - this handles inputs that have or have not been averaged across time, freq, channels, trials...
    output_dims = ndims(output_permutations{1}); % the dimensions of one cell element
    output_permutations_matrix = cat(output_dims+1, output_permutations{:}); % one extra dimension, as we're concatenating all cells
    
    % Average across permutations and store in a structure equivalent to the input structure
    output_norm = power_or_itpc; % the output structure
    output_norm.(output_type) = mean(output_permutations_matrix, output_dims+1); % mean across the extra dimension


%% Option 2: baseline normalization

elseif strcmp(normalize, 'baseline') 
    t0 = -1.75;
    t1 = -0.25;
    cfg = [];
    cfg.baseline     = [t0 t1];  
    cfg.baselinetype = 'relchange'; % relative change from baseline: data - baseline ./ baseline     
    cfg.parameter = output_type;

    % Check if the baseline exists
    if min(power_or_itpc.time) > t0
        fprintf('WARNING: There is no valid baseline; power could not be normalized!')
        output_norm = [];
    else
        % Normalize by the baseline
        output_norm = ft_freqbaseline(cfg, power_or_itpc);
    end

end
end