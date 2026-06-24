function [data_for_voxel_plot, data_for_mri_plot] = prepare_source_plots(source_data, defaults, grid)
% PREPARE_SOURCE_PLOTS - Format source data structures for compatibility with plot_peak_voxel()
%
% Inputs:
%   source_data (struct): Output of beamformer() + compute_power() or compute_itpc() [+ optional: normalize_output()]
%   defaults (struct): Default Fieldtrip variables including .vol, .atlas
%   grid (struct): Output of create_subject_headmodels()
%
% Outputs:
%   data_for_voxel_plot (struct): The source_data formatted for the plot displaying the peak voxel number
%   data_for_mri_plot (struct): The data_for_voxel_plot interpolated to the default MRI


% Check if the input is a power or ITPC struct
output_type = check_if_power_or_itpc(source_data);

% Source data ready to plot the peak voxel
data_for_voxel_plot = [];
data_for_voxel_plot.cfg = [];
data_for_voxel_plot.coordsys = 'mni';  
data_for_voxel_plot.pos = grid.pos;
data_for_voxel_plot.dim = grid.dim; 
data_for_voxel_plot.inside = grid.inside;

output = nan(size(grid.pos,1),1,'single');
output(grid.inside) = single(source_data.(output_type)(:)); % only values inside the brain
data_for_voxel_plot.(output_type) = output;

% Source data interpolated to MRI
cfg = [];
cfg.parameter = char(output_type);
data_for_mri_plot = ft_sourceinterpolate(cfg, data_for_voxel_plot, defaults.mri.mri);

end