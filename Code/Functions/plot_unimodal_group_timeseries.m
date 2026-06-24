function plot_unimodal_group_timeseries(paths, filenames, defaults, exceptions, subject_codes, voxel_table)
% PLOT_UNIMODAL_GROUP_TIMESERIES - Extract and plot unimodal source time series at group peak voxels
% Called after extract_unimodal_group_peak_voxels() once peak voxels are identified.
% Plots the time series at the aud left, aud right and vis peak voxels for each subject
% and as a grand average, to sanity-check phase relationships across conditions.
%
% Inputs:
%   paths (struct): Study-specific paths, including .data.derivative, .outputs.uni
%   filenames (struct): Study-specific filenames, including .leadfield, .leadfield_scd
%   defaults (struct): Default project parameters, including .backsort_bandpass_freqs
%   exceptions (struct): Study-specific exceptions, including .conditions
%   subject_codes (array of str): One string per subject code
%   voxel_table (table): Output of extract_unimodal_group_peak_voxels(), with fields
%                        .Voxel_Visual, .Voxel_Left, .Voxel_Right
%
% Outputs (saved to disk):
%   (subj_code)_unimodal_peak_voxel_timeseries.jpg : per-subject time series plot
%   GA_unimodal_peak_voxel_timeseries.jpg          : grand average time series plot

%% Check frequency of interest
if defaults.foi >= defaults.plot_timecourse_max_foi
    fprintf('Skipping unimodal time series plots — only meaningful for low frequencies (foi=%.1f Hz)\n', defaults.foi);
    return
end

%% Setup output directory
paths.outputs.uni_timeseries = setup_dir(fullfile(paths.outputs.uni, 'time-series'), true);


%% Loop through subjects

ga_ts_audL = cell(numel(subject_codes), 1);
ga_ts_audR = cell(numel(subject_codes), 1);
ga_ts_vis  = cell(numel(subject_codes), 1);

for s = 1:numel(subject_codes)

    subj_code = subject_codes{s};
    deriv_eeg = fullfile(paths.data.derivative, subj_code, 'eeg');

    %% Auditory peak voxels (SCD beamformer output)

    if ~is_exception(exceptions, subj_code, 'aud')
        aud_trials_file = fullfile(deriv_eeg, [subj_code filenames.uni.aud_source_timeseries]);

        if exist(aud_trials_file, 'file')
            load(aud_trials_file, 'source_trials');
            load(fullfile(deriv_eeg, [subj_code filenames.leadfield_scd]), 'leadfield_scd');

            cfg = [];
            cfg.channel = sum(leadfield_scd.inside(1:voxel_table.Voxel_Left));
            ga_ts_audL{s} = ft_selectdata(cfg, source_trials);

            cfg.channel = sum(leadfield_scd.inside(1:voxel_table.Voxel_Right));
            ga_ts_audR{s} = ft_selectdata(cfg, source_trials);
        else
            fprintf('No source_trials file found for %s aud — skipping\n', subj_code);
        end
    else
        fprintf('Skipping %s aud (exception)\n', subj_code);
    end


    %% Visual peak voxel (regular beamformer output)

    if ~is_exception(exceptions, subj_code, 'vis')
        vis_trials_file = fullfile(deriv_eeg, [subj_code filenames.uni.vis_source_timeseries]);

        if exist(vis_trials_file, 'file')
            load(vis_trials_file, 'source_trials');
            load(fullfile(deriv_eeg, [subj_code filenames.leadfield]), 'leadfield');

            cfg = [];
            cfg.channel = sum(leadfield.inside(1:voxel_table.Voxel_Visual));
            ga_ts_vis{s} = ft_selectdata(cfg, source_trials);
        else
            fprintf('No source_trials file found for %s vis — skipping\n', subj_code);
        end
    else
        fprintf('Skipping %s vis (exception)\n', subj_code);
    end


    %% Individual-level plot

    if ~isempty(ga_ts_audL{s}) && ~isempty(ga_ts_audR{s})
        figure('Color','w','Position',[100 100 900 500]);
        plot_source_time_series(subj_code, defaults, ...
            ga_ts_audL{s}, ga_ts_audR{s}, ga_ts_vis{s}, ...
            'unimodal', 'unimodal', gca);
        saveas(gcf, fullfile(paths.outputs.uni_timeseries, [subj_code '_unimodal_peak_voxel_timeseries.jpg']));
        close(gcf);
        fprintf('✅ %s plotted successfully\n', subj_code);
    else
        fprintf('⚠ %s skipped (missing aud data)\n', subj_code);
    end

end


%% Grand average plot

source_ROI_aud_left_GA  = pool_trials(ga_ts_audL);
source_ROI_aud_right_GA = pool_trials(ga_ts_audR);
source_ROI_vis_GA       = pool_trials(ga_ts_vis);

if ~isempty(source_ROI_aud_left_GA) && ~isempty(source_ROI_aud_right_GA)
    figure('Color','w','Position',[100 100 900 500]);
    plot_source_time_series('GA', defaults, ...
        source_ROI_aud_left_GA, source_ROI_aud_right_GA, source_ROI_vis_GA, ...
        'unimodal', 'unimodal grand average', gca);
    saveas(gcf, fullfile(paths.outputs.uni_timeseries, 'GA_unimodal_peak_voxel_timeseries.jpg'));
    close(gcf);
    fprintf('\nGrand average plotted successfully\n');
else
    fprintf('\n⚠ Grand average skipped (insufficient data)\n');
end

end


%% Local helper
function ga = pool_trials(cell_of_structs)
    % Concatenate trials across subjects into one struct for GA time series plotting
    cell_of_structs(cellfun(@isempty, cell_of_structs)) = [];
    if isempty(cell_of_structs), ga = []; return; end
    ga = cell_of_structs{1};
    for s = 2:numel(cell_of_structs)
        ga.trial = [ga.trial, cell_of_structs{s}.trial];
        ga.time  = [ga.time,  cell_of_structs{s}.time];
    end
    
    if isfield(ga, 'trialinfo')
        ga = rmfield(ga, 'trialinfo');
    end
end