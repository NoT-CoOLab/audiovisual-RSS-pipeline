function power = compute_power(data, foi, avg_trials, avg_time_freq)
% COMPUTE_POWER - Compute the evoked power (wavelets / multitaper)
% 
% Inputs:
%   data (struct): Sensor or source data for multiple trials
%   foi (double): Frequency of interest, usually the stimulation frequency 
%   avg_trials (bool): Decision whether to return one value averaged across trials (evoked power) or one per trial
%   avg_time_freq (bool): Decision whether to average across times & frequencies of interest (one value per trial or average) 
% 
% Outputs:
%   power (struct): Power values per sensor/source


%% Compute evoked power for the broader frequency and time range

% If the evoked power should be computed for the ERP, timelock the data first
if avg_trials==true
    cfg = [];
    cfg.latency = [-1 4];
    data = ft_timelockanalysis(cfg, data);
end

% Define times and frequencies of interest
cfg = [];
cfg.output = 'pow';
cfg.toi = -1:0.05:4;
cfg.foi = (foi-1):0.5:(foi+1);

if avg_trials==false
    cfg.keeptrials = 'yes';
end

if foi < 8.0 % for theta: morlet wavelets
    cfg.method = 'wavelet';
    cfg.width = 7;
    cfg.precision = 'single';  
else % for gamma: multitaper
    cfg.method = 'mtmconvol';
    window = 1.0;
    cfg.t_ftimwin = window * ones(size(cfg.foi)); % 1 s windows
    cfg.tapsmofrq = 1; % TODO: check why only one taper
    cfg.taper = 'dpss';
    cfg.pad = 'maxperlen';  % default
    cfg.precision = 'single'; % save memory
end

power = ft_freqanalysis(cfg, data);


%% Get a single value across time and frequency if desired

if avg_time_freq==true
    % Average across time & frequency
    cfg = [];
    cfg.latency     = [0.75 2.75]; % note: this precludes suubsequent baseline normalisation!
    cfg.avgovertime = 'yes';
    cfg.frequency   = [(foi-0.5) (foi+0.5)];
    cfg.avgoverfreq = 'yes';
    if avg_trials==false
        cfg.keeptrials = 'yes';
    end
    power = ft_selectdata(cfg,power);
end

end
