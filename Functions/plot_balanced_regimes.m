function plot_balanced_regimes(norm_struct, defaults, grid, fieldname, toShow)
% Plot selected balanced regime maps + mean side-by-side using existing plotting funcs.
%
% norm_struct: output of normalize_output(...,'balanced') (power or itpc)
% fieldname: 'powspctrm' or 'itpc'
% toShow: vector of regimes to show (optional)

    if nargin < 4 || isempty(fieldname)
        if isfield(norm_struct,'powspctrm'), fieldname = 'powspctrm';
        elseif isfield(norm_struct,'itpc'),  fieldname = 'itpc';
        else, error('No powspctrm/itpc field found.');
        end
    end

    if ~isfield(norm_struct,'balanced') || ~isfield(norm_struct.balanced,'maps')
        error('No balanced.maps found in struct.');
    end

    maps = norm_struct.balanced.maps;
    R = numel(maps);

    if nargin < 5 || isempty(toShow)
        toShow = unique([1, round(R/2), R]);
    end

    figure('Color','w');
    tiledlayout(1, numel(toShow)+1, 'Padding','compact', 'TileSpacing','compact');

    for i = 1:numel(toShow)
        r = toShow(i);

        tmp = norm_struct;
        tmp.(fieldname) = maps{r};

        nexttile;
        [~, mri_plot] = prepare_source_plots(tmp, defaults, grid);
        plot_peak_voxel(mri_plot, defaults);
        title(sprintf('Regime %d', r));
    end

    nexttile;
    [~, mri_plot_mean] = prepare_source_plots(norm_struct, defaults, grid);
    plot_peak_voxel(mri_plot_mean, defaults);
    title('Mean across regimes');
end
