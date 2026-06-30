function plot_peak_voxel(source_data, defaults)
% PLOT_PEAK_VOXEL - Plot source-level data from one subject or subject average and highlight the peak voxel (highest value)
%
% Inputs:
%   source_data (struct): Fieldtrip data structure at source level
%   defaults (struct): Default Fieldtrip variables including .atlas

% Check if the input is a power or ITPC struct
output_type = check_if_power_or_itpc(source_data);

% Plot
cfg = [];
cfg.method        = 'ortho';
cfg.funparameter  = char(output_type);
cfg.funcolorlim   = 'maxabs';
cfg.funcolormap   = 'cool';
cfg.maskparameter = char(output_type);
cfg.opacitylim    = 'zeromax';
cfg.atlas = defaults.atlas;
cfg.atlas.coordsys = 'mni';
cfg.crosshair     = 'no';
cfg.axis          = 'off';

ft_sourceplot(cfg, source_data);

end