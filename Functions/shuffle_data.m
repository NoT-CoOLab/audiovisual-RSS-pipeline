function shuffled_data = shuffle_data(data, foi)
% SHUFFLE_DATA - Shuffle trial orders and randomly shift data by 0/90/180/270º 
% Input Arguments:
% - foi (double) -
%   Frequency of interest, the same as the frequency of stimulation.
% - data (struct) -
%   Time series EEG data.  
% Output Arguments:
% - shuffled_data (struct) - 
%   The trial data in shuffled order and randomly shifted forward by 0/90/180/270º

    trial_rand_order = randperm(numel(data.trial)); % this function refers to a seed or 'shuffle' rng if available
    bin_length = floor(numel(data.trial)./4);
    offset_samples = floor(data.fsample / foi / 4);
    
    % 0
    cfg = [];
    cfg.offset = 0;
    cfg.trials = trial_rand_order(1:bin_length);
    bin_0 = ft_redefinetrial(cfg,data);
    
    % 90
    cfg = [];
    cfg.offset = offset_samples;
    cfg.trials = trial_rand_order(bin_length+1:bin_length*2);
    bin_90 = ft_redefinetrial(cfg,data);
    
    % 180
    cfg = [];
    cfg.offset = offset_samples*2;
    cfg.trials = trial_rand_order(bin_length*2+1:bin_length*3);
    bin_180 = ft_redefinetrial(cfg,data);
    
    % 270
    cfg = [];
    cfg.offset = offset_samples*3;
    cfg.trials = trial_rand_order(bin_length*3+1:end);
    bin_270 = ft_redefinetrial(cfg,data);
    
    % append
    cfg = [];
    shuffled_data = ft_appenddata(cfg,bin_0,bin_90,bin_180,bin_270);    

end