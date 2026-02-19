function data_avg = average_time_freq(data, defaults)
% AVERAGE_TIME_FREQ - Takes a data structure with multiple timepoints and frequencies (e.g., due to baseline correction) 
% and averages it across timepoints and frequencies of interest 
%
% Inputs:
%   data (struct): Fieldtrip data structure for evoked power or itpc
%   defaults (struct): Default project variables, including .foi_band, .toi_band
%
% Outputs:
%   data_avg (struct): The same Fieldtrip data structure, but averaged across time and frequency

if (length(data.time) > 1) || (length(data.freq) > 1) % check if this operation has already been performed
    
    cfg = [];
    cfg.latency     = defaults.toi_band; 
    cfg.avgovertime = 'yes';
    cfg.frequency   = defaults.foi_band;
    cfg.avgoverfreq = 'yes';

    data_avg = ft_selectdata(cfg,data);
else
    fprintf('\nData were already averaged across time and/or frequency; returning the same data structure \n')
    data_avg = data;
end

end
