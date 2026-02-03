function evoked_power = compute_power(data, foi, avg_trials, avg_time_freq)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here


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
    cfg.precison = 'single';  
else % for gamma: multitaper
    cfg.method = 'mtmconvol';
    window = 1.0;
    cfg.t_ftimwin = window * ones(size(cfg.foi)); % 1 s windows
    cfg.tapsmofrq = 1; % TODO: check why only one taper
    cfg.taper = 'dpss';
    cfg.pad = 'maxperlen';  % default
    cfg.precison = 'single'; % save memory
end

evoked_power = ft_freqanalysis(cfg, data);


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
    evoked_power = ft_selectdata(cfg,evoked_power);
end

end
