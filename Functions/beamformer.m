function source_trials = beamformer(sensor_data, elec, grid, vol)
% BEAMFORMER - Applies an LCMV beamformer to sensor-level data and returns source-level data
%
% Inputs:
%   sensor_data (struct): Fieldtrip data structure
%   elec (struct): Fieldtrip electrode structure; output of create_subject_headmodels()
%   grid (struct): Subject leadfield; output of create_subject_headmodels()
%   vol (struct): Fieldtrip default BEM model
%
% Outputs:
%   source_trials (struct): Time-series data for each trial and source


% Unify units for beamforming, just to be sure
commmon_unit = 'mm';
elec = ft_convert_units(elec, commmon_unit);
grid = ft_convert_units(grid, commmon_unit);
vol  = ft_convert_units(vol, commmon_unit);

% Timelock the data while computing the covariance
cfg = [];
cfg.covariance = 'yes';
cfg.covariancewindow = 'all';
ERP = ft_timelockanalysis(cfg, sensor_data);

% Enforce same electrode structure
ERP.elec = elec;

% Apply LCMV beamformer
cfg                   = []; 
cfg.method            = 'lcmv';
cfg.grid              = grid;
cfg.headmodel         = vol;
cfg.elec              = elec; 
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
    source_trials.trial{j} = single(filters_lcmv * sensor_data.trial{j}); 
end

end