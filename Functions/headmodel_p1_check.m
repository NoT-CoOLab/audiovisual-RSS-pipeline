function headmodel_p1_check(paths, subj_code, preproc_data, defaults, elec_ft, grid, vol_cm)
% Quick P1 sanity check after electrode alignment.
%
% This helper is meant as a *sanity check* after the manual electrodes realignment.
% It will:
%   1) Compute an ERP with baseline correction
%   2) Compute and save an ERP averaged over posterior channels
%   3) Compute and save a P1 topography in a specified time window
%   4) Fit a 1-dipole model in that window and save a dipole+head+electrodes plot

    p1win = [0.08 0.13]; % define a window for p1
    
    cfg = [];
    cfg.keeptrials = 'no';
    cfg.preproc.demean         = 'yes';
    cfg.preproc.baselinewindow = [-0.2 0];
    tl_ERP = ft_timelockanalysis(cfg, preproc_data);
    
    cfg = [];
    cfg.channel = tl_ERP.label(startsWith(string(tl_ERP.label), "A")); % select posterior channels
    tl_roi = ft_selectdata(cfg, tl_ERP);
    
    t = tl_roi.time;
    y = mean(tl_roi.avg, 1);   % average across ROI channels
    
    fig = figure;
    plot(t, y, 'LineWidth', 1.5);
    xline(0, '--');
    xline(0.08, ':'); xline(0.13, ':');
    xlabel('Time (s)');
    ylabel('Amplitude');
    yl = ylim;
    text(mean(p1win), yl(2), sprintf('P1: %.0f–%.0f ms', p1win(1)*1000, p1win(2)*1000), ...
        'VerticalAlignment','top','HorizontalAlignment','center');
    
    title(sprintf('%s Posterior ERP (A-chans)', subj_code));
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code '_ERP_Achans.png']));
    close(fig);

    cfg = [];
    cfg.xlim = p1win;
    cfg.layout = defaults.lay;
    cfg.parameter = 'avg';
    cfg.colorbar = 'yes';
    fig = figure; ft_topoplotER(cfg, tl_ERP);
    title(sprintf('%s P1 topography (80-130 ms)', subj_code));
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code  '_P1_topography.png']))
    close(fig);
    
    % Dipole fitting around P1
    cfg = [];
    cfg.latency = p1win;
    tl_p1 = ft_selectdata(cfg, tl_ERP);
    
    cfg = [];
    cfg.numdipoles = 1;
    cfg.gridsearch = 'yes';
    cfg.sourcemodel = grid;
    cfg.headmodel  = vol_cm;
    cfg.elec       = elec_ft;
    cfg.channel    = grid.label;
    dip = ft_dipolefitting(cfg, tl_p1);
    
    % plot dipole + electrodes + head surface
    try
        fig = figure;
        ft_plot_vol(vol_cm, 'facecolor', 'none'); hold on;
        ft_plot_sens(elec_ft, 'style', 'k.');
        ft_plot_dipole(dip.dip.pos, dip.dip.mom, 'color', 'r');
        view([0 0 1]); camlight;
        title(sprintf('%s P1 dipole fit', subj_code));
    catch
        fig = figure; hold on;
        ft_plot_mesh(vol_cm.bnd(1), 'facecolor', 'none');
        ft_plot_sens(elec_ft, 'style', 'k.');
        ft_plot_dipole(dip.dip.pos, dip.dip.mom, 'color', 'r');
        view([0 0 1]); camlight;
        title(sprintf('%s P1 dipole fit', subj_code));
    end
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code '_P1_dipolefit.png']));
    close(fig);