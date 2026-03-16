function itpc = compute_itpc(data, defaults, avg_time_freq)
% COMPUTE_ITPC - Compute the inter-trial phase coherence (Fourier)
% 
% Inputs:
%   data (struct): Sensor or source data for multiple trials
%   defaults (struct): Default project variables, including .foi_steps_pow_itpc, .foi_band, .toi_band
%   avg_time_freq (bool): Decision whether to average across times & frequencies of interest (one value per trial) 
% 
% Outputs:
%   itpc (struct): ITPC values per sensor/source

% Fourier coefficients for the full trial length & freq range
cfg=[];
cfg.output='fourier';
cfg.toi= defaults.toi_steps_pow_itpc;
cfg.foi= defaults.foi_steps_pow_itpc;

if defaults.foi < 8.0 % for theta: morlet wavelets
    cfg.method = 'wavelet';
    cfg.width = 5;
else % for gamma: multitaper
    cfg.method='mtmconvol';
    window = 1.0;
    cfg.t_ftimwin = window * ones(size(cfg.foi)); % 1 s windows
    cfg.tapsmofrq = 1; % Multitaper usually smooths across frequency bands, but here, we only care about a narrow frequency-band; the Fieldtrip warning can be safely ignored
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
itpc.itpc=squeeze(abs(mean(phase_angle,1))); 

% Force into correct dimord, if ITPC was computed for only one channel/source
if (ndims(itpc.itpc) < 3) && (length(itpc.label) == 1)
    itpc.itpc = reshape(itpc.itpc, 1, size(itpc.itpc,1), size(itpc.itpc,2)); % reshape to 3D chan_freq_time for ft_freqgrandaverage()
end

%% Get a single value across time and frequency if desired

if avg_time_freq==true
    itpc = average_time_freq(itpc, defaults);
end

end
