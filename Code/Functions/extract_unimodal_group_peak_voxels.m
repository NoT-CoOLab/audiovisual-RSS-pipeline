function voxel_table = extract_unimodal_group_peak_voxels(paths, filenames, defaults, exceptions, subject_codes)
% EXTRACT_UNIMODAL_GROUP_PEAK_VOXELS - Grand-average the source-reconstructed unimodal data and plot the peak voxels
% Note this requires the files saved during source_reconstruct_unimodal() for *all* subjects
%
% Inputs: 
%   paths (struct): Study-specific paths, including .data, .outputs
%   filenames (struct): Study-specific filenames, including .leadfield, .uni
%   defaults (struct): Default project parameters including .atlas, .mri
%   exceptions (struct): Study-specific exceptions, including .conditions 
%   subject_codes (array of str): One string per subject code, for all study subjects
%
% Outputs:
%   voxel_table (table): One peak voxel for unimodal visual / unimodal auditory left / unimodal auditory right

% Preallocate empty cell arrays
[group_power_source_aud, group_power_source_vis, group_itpc_source_aud, group_itpc_source_vis] = deal(cell(numel(subject_codes),1));

for s = 1:length(subject_codes)

    %% Load data

    subj_code = subject_codes{s};
    paths_subj.derivative.eeg = fullfile(paths.data.derivative, subj_code, 'eeg');

    % Load the first participant's leadfield as an example, needed for the group plots
    % They should all contain the same .inside and .pos; using this instead of the Fieldtrip default handles exceptions, e.g.
    % points marked as 'outside' for all participants but not in the default
    if s == 1
        load(fullfile(paths_subj.derivative.eeg, [subj_code filenames.leadfield]), 'leadfield');
    end

    % Load auditory if not an exception
    if ~is_exception(exceptions, subj_code, 'aud')
        % Auditory - power
        load(fullfile(paths_subj.derivative.eeg, [subj_code '_aud' filenames.uni.source_power]), 'power_source_norm');
        group_power_source_aud{s} = power_source_norm;
        
        % Auditory - itpc
        load(fullfile(paths_subj.derivative.eeg, [subj_code '_aud' filenames.uni.source_itpc]), 'itpc_source_norm');
        group_itpc_source_aud{s} = itpc_source_norm;
    else
        fprintf('Skipping %s aud (exception)\n', subj_code);
    end

    % Load visual if not an exception
    if ~is_exception(exceptions, subj_code, 'vis')
        % Visual - power
        load(fullfile(paths_subj.derivative.eeg, [subj_code '_vis' filenames.uni.source_power]), 'power_source_norm');
        group_power_source_vis{s} = power_source_norm;
        
        % Visual - itpc
        load(fullfile(paths_subj.derivative.eeg, [subj_code '_vis' filenames.uni.source_itpc]), 'itpc_source_norm');
        group_itpc_source_vis{s} = itpc_source_norm;
    else
        fprintf('Skipping %s vis (exception)\n', subj_code);
    end
end


%% Plots: Power

% Remove empty fields due to exceptions from group structure (Necessary for ft_freqgrandaverage)
group_power_source_aud(cellfun(@isempty,group_power_source_aud))=[];
group_power_source_vis(cellfun(@isempty,group_power_source_vis))=[];

% Grand average
cfg = [];
cfg.parameter = 'powspctrm';
GA_source_power_vis = ft_freqgrandaverage(cfg,group_power_source_vis{:}); % 1 power value per gridpoint, averaged across trials (previous script) & subjects (now)
GA_source_power_aud = ft_freqgrandaverage(cfg,group_power_source_aud{:});

% Prepare data structures for plots
[data_for_voxel_plot_power_vis, data_for_mri_plot_power_vis] = prepare_source_plots(GA_source_power_vis, defaults, leadfield);
[data_for_voxel_plot_power_aud, data_for_mri_plot_power_aud] = prepare_source_plots(GA_source_power_aud, defaults, leadfield);

% Plot: Group peak activity on MRI, unimodal visual
figure('Name','Unimodal Visual Power Group MRI','NumberTitle','off');
plot_peak_voxel(data_for_mri_plot_power_vis, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'vis', 'uni-vis_power_group-mri.jpg')); 
exportgraphics(gcf,fullfile(paths.outputs.uni, 'vis', 'uni-vis_power_group-mri.tiff'),'Resolution',300)

% Plot: Group peak voxel, unimodal visual
figure('Name','Unimodal Visual Power Group Peak Voxel','NumberTitle','off');
plot_peak_voxel(data_for_voxel_plot_power_vis, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'vis', 'uni-vis_group-peak-voxel.jpg'));   

% Plot: Group peak activity on MRI, unimodal auditory
figure('Name','Unimodal Auditory Power Group MRI','NumberTitle','off');
plot_peak_voxel(data_for_mri_plot_power_aud, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'aud', 'uni-aud_power_group-mri.jpg')); 
exportgraphics(gcf,fullfile(paths.outputs.uni, 'aud', 'uni-aud_power_group-mri.tiff'),'Resolution',300)

% Plot: Group peak voxel, auditory left hemisphere
data_for_voxel_plot_power_aud_left = data_for_voxel_plot_power_aud;
data_for_voxel_plot_power_aud_left.powspctrm                    = nan(size(leadfield.pos,1),1);  
data_for_voxel_plot_power_aud_left.powspctrm(data_for_voxel_plot_power_aud.inside & data_for_voxel_plot_power_aud.pos(:,1)<=0) = ...
    GA_source_power_aud.powspctrm(leadfield.pos(leadfield.inside)<=0);
figure('Name','Unimodal Auditory Power Group Peak Voxel Left','NumberTitle','off');
plot_peak_voxel(data_for_voxel_plot_power_aud_left, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'aud',  'uni-aud-left_group-peak-voxel.jpg'));

% Plot: Group peak voxel, auditory right hemisphere
data_for_voxel_plot_power_aud_right = data_for_voxel_plot_power_aud;
data_for_voxel_plot_power_aud_right.powspctrm                    = nan(size(leadfield.pos,1),1);  
data_for_voxel_plot_power_aud_right.powspctrm(data_for_voxel_plot_power_aud.inside & data_for_voxel_plot_power_aud.pos(:,1)>=0) = ...
    GA_source_power_aud.powspctrm(leadfield.pos(leadfield.inside)>=0);
figure('Name','Unimodal Auditory Power Group Peak Voxel Right','NumberTitle','off');
plot_peak_voxel(data_for_voxel_plot_power_aud_right, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'aud', 'uni-aud-right_group-peak-voxel.jpg'));


%% Save group-average lead voxels as csv

user_input.vis = input('Enter voxel index for VISUAL: ');
user_input.audL = input('Enter voxel index for AUDITORY LEFT: ');
user_input.audR = input('Enter voxel index for AUDITORY RIGHT: ');

voxel_table = table(user_input.vis, user_input.audL, user_input.audR, ...
        'VariableNames', {'Voxel_Visual', 'Voxel_Left', 'Voxel_Right'});
writetable(voxel_table, fullfile(paths.outputs.uni, 'unimodal_peak_voxels_group.csv'));
save(fullfile(paths.outputs.uni, 'unimodal_peak_voxels_group.mat'), 'voxel_table');


%% Plots: ITPC

% Exclude exceptions from group structure (Necessary for ft_freqgrandaverage)
group_itpc_source_aud(cellfun(@isempty,group_itpc_source_aud))=[];
group_itpc_source_vis(cellfun(@isempty,group_itpc_source_vis))=[];

% ITPC
cfg = [];
cfg.parameter = 'itpc';
GA_source_itpc_vis = ft_freqgrandaverage(cfg,group_itpc_source_vis{:});
GA_source_itpc_aud = ft_freqgrandaverage(cfg,group_itpc_source_aud{:});

% Prepare data structures for plots
[data_for_voxel_plot_itpc_vis, data_for_mri_plot_itpc_vis] = prepare_source_plots(GA_source_itpc_vis, defaults, leadfield);
[data_for_voxel_plot_itpc_aud, data_for_mri_plot_itpc_aud] = prepare_source_plots(GA_source_itpc_aud, defaults, leadfield);

% Plot: Group peak activity on MRI, unimodal visual
figure('Name','Unimodal Visual ITPC Group MRI','NumberTitle','off');
plot_peak_voxel(data_for_mri_plot_itpc_vis, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'vis', 'uni-vis_itpc_group-mri.jpg')); 

% Plot: Group peak voxel, unimodal visual
figure('Name','Unimodal Visual ITPC Group Peak Voxel','NumberTitle','off');
plot_peak_voxel(data_for_voxel_plot_itpc_vis, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'vis', 'uni-vis_group-peak-voxel-itpc.jpg'));  

% Plot: Group peak activity on MRI, unimodal auditory
figure('Name','Unimodal Auditory ITPC Group MRI','NumberTitle','off');
plot_peak_voxel(data_for_mri_plot_itpc_aud, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'aud', 'uni-aud_itpc_group-mri.jpg')); 

% Plot: Group peak voxel, auditory left hemisphere
data_for_voxel_plot_itpc_aud_left = data_for_voxel_plot_itpc_aud;
data_for_voxel_plot_itpc_aud_left.itpc                    = nan(size(leadfield.pos,1),1);  
data_for_voxel_plot_itpc_aud_left.itpc(data_for_voxel_plot_itpc_aud.inside & data_for_voxel_plot_itpc_aud.pos(:,1)<=0) = ...
    GA_source_itpc_aud.itpc(leadfield.pos(leadfield.inside)<=0);
figure('Name','Unimodal Auditory ITPC Group Peak Voxel Left','NumberTitle','off');
plot_peak_voxel(data_for_voxel_plot_itpc_aud_left, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'aud',  'uni-aud-left_group-peak-voxel-itpc.jpg'));

% Plot: Group peak voxel, auditory right hemisphere
data_for_voxel_plot_itpc_aud_right = data_for_voxel_plot_itpc_aud;
data_for_voxel_plot_itpc_aud_right.itpc                    = nan(size(leadfield.pos,1),1);  
data_for_voxel_plot_itpc_aud_right.itpc(data_for_voxel_plot_itpc_aud.inside & data_for_voxel_plot_itpc_aud.pos(:,1)>=0) = ...
    GA_source_itpc_aud.itpc(leadfield.pos(leadfield.inside)>=0);
figure('Name','Unimodal Auditory ITPC Group Peak Voxel Right','NumberTitle','off');
plot_peak_voxel(data_for_voxel_plot_itpc_aud_right, defaults);
saveas(gcf, fullfile(paths.outputs.uni, 'aud', 'uni-aud-right_group-peak-voxel-itpc.jpg'));

% Close all open figures
close all;


%% Plots: Time series
if defaults.foi <= defaults.plot_timecourse_max_foi % if low frequency, we double-check the time series
    plot_unimodal_group_timeseries(paths, filenames, defaults, exceptions, subject_codes, voxel_table);
end

end
