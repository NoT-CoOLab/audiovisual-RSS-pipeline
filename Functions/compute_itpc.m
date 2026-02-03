function itpc = compute_itpc(data, foi, avg_time_freq)
% GET_ITPC - Compute the inter-trial phase coherence (fourier), normalized
% by the randomized data
% Input Arguments:
% - foi (double) -
%   Frequency of interest, the same as the frequency of stimulation.
% - source_visg (struct) -
%   Source-reconstructed time series data for the visual voxel.  
% - source_rand (struct) -
%   Output of shuffle_data().  
% Output Arguments:
% - output_s_itpc (double) - 
%   The inter-trial phase coherence averaged across the time and the
%   frequencies of interest; then normalized by the randomized data.

% Fourier coefficients for the full trial length & freq range
cfg=[];
cfg.output='fourier';
cfg.method='mtmconvol';
cfg.toi= -1:0.05:4; %in seconds
cfg.foi= (foi-1):0.5:(foi+1);
window = 1.0;
cfg.t_ftimwin = window * ones(size(cfg.foi)); % 1 s windows
cfg.tapsmofrq = 1; % TODO: check why only one taper
cfg.taper = 'dpss';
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