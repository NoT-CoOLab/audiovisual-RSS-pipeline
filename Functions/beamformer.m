function [source_trials, filters_lcmv] = beamformer(sensor_data, sensor_data_fil, elec, grid, vol, ch_subset)
% BEAMFORMER - Applies an LCMV beamformer to sensor-level data and returns source-level data
%
% Inputs:
%   sensor_data (struct): Fieldtrip data structure
%   sensor_data_fil (struct): The sensor_data but bandpass-filtered, to create the filters; can be empty if only sensor_data is to be used
%   elec (struct): Fieldtrip electrode structure; output of create_subject_headmodels()
%   grid (struct): Subject's leadfield; output of create_subject_headmodels()
%   vol (struct): Fieldtrip default BEM model
%   ch_subset (logical): Of shape [nr_channels x 1], 1 if the channel is included in the subset, and 0 if not. Can be empty
%                        if all channels should be processed
%
% Outputs:
%   source_trials (struct): Time-series data for each trial and source
%   filters_lcmv (double): The spatial filters from the LCMV beamformer; one row per gridpoint inside the brain x one col per
%                          channel (in ch_subset, if indicated)


% Unify units for beamforming
commmon_unit = 'mm';
elec = ft_convert_units(elec, commmon_unit);
grid = ft_convert_units(grid, commmon_unit);
vol  = ft_convert_units(vol, commmon_unit);

% Timelock the data (filtered or not) while computing the covariance
cfg = [];
cfg.covariance = 'yes';
cfg.covariancewindow = 'all';
if isempty(sensor_data_fil)
    ERP = ft_timelockanalysis(cfg, sensor_data);
else
    ERP = ft_timelockanalysis(cfg, sensor_data_fil);
end

% Enforce same electrode structure
ERP.elec = elec;

% Apply LCMV beamformer
cfg                   = []; 
cfg.method            = 'lcmv';
cfg.sourcemodel       = grid;
cfg.headmodel         = vol;
cfg.elec              = elec; 
if ~isempty(ch_subset)
    cfg.channel = find(ch_subset); % restrict to channel subset if indicated
end
cfg.lcmv.keepfilter   = 'yes';
cfg.lcmv.fixedori     = 'yes';
cfg.lcmv.lambda       = '5%'; 
source_ERP      = ft_sourceanalysis(cfg, ERP);

% Extract filters
filters_lcmv = cell2mat(source_ERP.avg.filter(source_ERP.inside)); 

% Recover trial-level information
source_trials = sensor_data; % copy sensor-level structure
source_trials = rmfield(source_trials, {'trial','label','cfg'}); % remove outdated fields

% Create labels for each virtual electrode (source) and assign to the new struct
for c = 1 : sum(grid.inside) 
    label{c,1} = ['S' num2str(c)]; 
end
source_trials.label = label;

% For every trial, using the LCMV filters, get one estimated time series per gridpoint in the brain (sources)
for j = 1:numel(sensor_data.trial)  
    if isempty(ch_subset)
        source_trials.trial{j} = single(filters_lcmv * sensor_data.trial{j}); 
    else
        source_trials.trial{j} = single(filters_lcmv * sensor_data.trial{j}(ch_subset,:));
    end
end

end