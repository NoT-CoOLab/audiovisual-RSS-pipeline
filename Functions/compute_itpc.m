function itpc = compute_itpc(data, foi, avg_time_freq)
% COMPUTE_ITPC - Compute the inter-trial phase coherence (Fourier)
% 
% Inputs:
%   data (struct): Sensor or source data for multiple trials
%   foi (double): Frequency of interest, usually the stimulation frequency 
%   avg_time_freq (bool): Decision whether to average across times & frequencies of interest (one value per trial) 
% 
% Outputs:
%   itpc (struct): ITPC values per sensor/source

% Fourier coefficients for the full trial length & freq range
cfg=[];
cfg.output='fourier';
cfg.toi= -1:0.05:4; %in seconds
cfg.foi= (foi-1):0.5:(foi+1);

if foi < 8.0 % for theta: morlet wavelets
    cfg.method = 'wavelet';
    cfg.width = 7;
else % for gamma: multitaper
    cfg.method='mtmconvol';
    window = 1.0;
    cfg.t_ftimwin = window * ones(size(cfg.foi)); % 1 s windows
    cfg.tapsmofrq = 1; % TODO: check why only one taper
    cfg.taper = 'dpss';
end

freq = ft_freqanalysis(cfg,data);
    
% Compute ITPC from Fourier
itpc = [];
itpc.label     = freq.label;
itpc.freq      = freq.freq;
itpc.time      = freq.time;
itpc.dimord    = 'chan_freq_time';
tfdata=freq.fourierspctrm;
phase_angle=tfdata./abs(tfdata);
itpc.itpc=squeeze(abs(mean(phase_angle,1))); % TODO: check why mean and not sum


%% Get a single value across time and frequency if desired

if avg_time_freq==true
    % Average across time & frequency
    cfg = [];
    cfg.latency     = [0.75 2.75];
    cfg.avgovertime = 'yes';
    cfg.frequency   = [(foi-0.5) (foi+0.5)];
    cfg.avgoverfreq = 'yes';
    itpc = ft_selectdata(cfg,itpc);
end

end
