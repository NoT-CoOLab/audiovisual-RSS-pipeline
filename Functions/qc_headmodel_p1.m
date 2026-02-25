    function qc_headmodel_p1(paths, subj_code, preproc_data, defaults, elec_ft, grid, grid_sourcemodel, vol_cm)
    % Quick P1 sanity check after electrode alignment.
    %
    % This helper is meant as a *sanity check* after the manual electrodes realignment.
    % It will:
    %   1) Compute an ERP with baseline correction
    %   2) Compute and save an ERP averaged over posterior channels
    %   3) Compute and save a P1 topography in a specified time window
    %   4) Do an LCMV beamformer source reconstruction in that window and
    %   save a plot (script adapted from Sebastian Michelmann)
    
    p1_win = [0.09 0.11]; % define a window for p1
    control_win  =  [-0.11 -0.09]; % control time slice for P1-vs-pre comparison
    bsl_win = [-0.1 -0.05]; % baseline window

    cfg = [];
    cfg.keeptrials = 'no';
    cfg.preproc.demean         = 'yes';
    cfg.preproc.baselinewindow = bsl_win;
    tl_ERP = ft_timelockanalysis(cfg, preproc_data);
    
    cfg = [];
    cfg.channel = tl_ERP.label(startsWith(string(tl_ERP.label), "A")); % select posterior channels
    tl_roi = ft_selectdata(cfg, tl_ERP);
    
    t = tl_roi.time;
    y = mean(tl_roi.avg, 1);   % average across ROI channels
    
    % Plot: Sensor-lvl avg of A-channels' time series (more posterior; too many channels?)
    fig = figure;
    plot(t, y, 'LineWidth', 1.5);
    xline(0, '--');
    xline(p1_win(1), ':'); xline(p1_win(2), ':');
    xlabel('Time (s)');
    ylabel('Amplitude');
    yl = ylim;
    xlim([-0.5 0.5]);
    text(mean(p1_win), yl(2), sprintf('P1: %.0f–%.0f ms', p1_win(1)*1000, p1_win(2)*1000), ...
        'VerticalAlignment','top','HorizontalAlignment','center');
    
    title(sprintf('%s Posterior ERP (A-chans)', subj_code));
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code '_ERP_Achans.png']));
    close(fig);
    
    % Plot: topography of avg time series (all sensors), in P1 window
    cfg = [];
    cfg.xlim = p1_win;
    cfg.layout = defaults.lay;
    cfg.parameter = 'avg';
    cfg.colorbar = 'yes';
    fig = figure; ft_topoplotER(cfg, tl_ERP);
    title(sprintf('%s P1 topography (%.0f–%.0f ms)', subj_code, p1_win(1)*1000, p1_win(2)*1000));
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code  '_P1_topography.png']))
    close(fig);
    
    %% LCMV source reconstruction around P1 (sanity check)
    leadfield = grid; % I find it confusing otherwise

    cfg = [];
    cfg.latency = [-0.2 0.2];
    dat = ft_selectdata(cfg, preproc_data);
    
    % timelock with covariance (needs keeptrials='yes')
    cfg = [];
    cfg.baselinewindow = bsl_win;
    cfg.demean = 'yes';
    dat = ft_preprocessing(cfg, dat);

    cfg                  = [];
    cfg.keeptrials = 'yes';
    cfg.covariance       = 'yes';
    cfg.covariancewindow = 'all';
    cfg.vartrllength     = 2;
    tl_cov             = ft_timelockanalysis(cfg, dat);

    % LCMV beamformer
    % NOTE: here, using cm!
    cfg = [];
    cfg.method              = 'lcmv';
    cfg.grid                = leadfield; % leadfield created from create_subject_headmodels
    cfg.headmodel           = vol_cm;
    cfg.elec                = elec_ft;
    cfg.channel             = tl_cov.label;
    cfg.lcmv.keepfilter     = 'yes';
    cfg.lcmv.fixedori       = 'yes';
    source_avg = ft_sourceanalysis(cfg, tl_cov);
    
    % Apply filters to single trials to get virtual channels (source time series)
    filtermat = cell2mat(source_avg.avg.filter);  % [nSources x nChans]
    
    source = [];
    source.sampleinfo = dat.sampleinfo;
    source.time       = dat.time;
    source.fsample    = dat.fsample;
    
    % label the virtual channels
    nInside = sum(source_avg.inside);
    label = cell(nInside,1);
    for c = 1:nInside
        label{c} = sprintf('S%d', c);
    end
    source.label = label;
    
    % project each trial to source space
    source.trial = cell(size(dat.trial));
    for j = 1:numel(dat.trial)
        source.trial{1,j} = filtermat * dat.trial{1,j};
    end
    
    % baseline correct source trials
    cfg = [];
    cfg.demean         = 'yes';
    cfg.baselinewindow = bsl_win;
    source = ft_preprocessing(cfg, source);
    
    % check source ERP
    cfg = [];
    cfg.keeptrials = 'no';
    sourcetl = ft_timelockanalysis(cfg, source);

    fig = figure;
    plot(sourcetl.time, mean(sourcetl.avg, 1), 'LineWidth', 1.5); % mean across sources
    xline(0,'--');
    xlabel('Time (s)'); ylabel('Amplitude');
    title(sprintf('%s Source ERP (LCMV virtual channels)', subj_code));
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code '_LCMV_sourceERP.png']));
    close(fig);

    % Quick P1 vs baseline t-stat map at source level
    % Build a simple P1 contrast map: mean amplitude in P1 window vs mean in baseline window,
    % then t-test across trials, storing t-stats in splot.p1
    cfg = [];
    cfg.latency = p1_win;
    src_p1 = ft_selectdata(cfg, source);

    cfg = [];
    cfg.latency = control_win; % control time slice for P1-vs-pre comparison.
    src_pre = ft_selectdata(cfg, source);

    X1 = zeros(nInside, numel(src_p1.trial));
    X0 = zeros(nInside, numel(src_pre.trial));
    for j = 1:numel(src_p1.trial)
        X1(:,j) = mean(src_p1.trial{j}, 2); % mean over time in P1 window
        X0(:,j) = mean(src_pre.trial{j}, 2); % mean over time in baseline window
    end

    [~,~,~,stat] = ttest(X1', X0');  % (trials x sources)
    tmap = stat.tstat(:);            % [nInside x 1]

    splot = source_avg;
    % ensure we have a vector to fill (same length as inside/outside mask)
    if isfield(source_avg, 'avg') && isfield(source_avg.avg, 'pow')
        splot.p1 = nan(size(source_avg.avg.pow));
    else
        % fallback: create vector sized like inside mask
        splot.p1 = nan(size(source_avg.inside));
    end
    splot.p1(source_avg.inside) = tmap;

    % Plot and save
    cfg = [];
    cfg.method       = 'ortho';  % 'slice' also works; 'ortho' is quick QC
    cfg.funparameter = 'p1';
    cfg.funcolorlim  = 'maxabs';
    cfg.opacitymap   = 'rampup';

    fig = figure;
    ft_sourceplot(cfg, splot);
    title(sprintf('%s P1 LCMV t-map (%.0f–%.0f ms vs baseline)', subj_code, p1_win(1)*1000, p1_win(2)*1000));
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code '_P1_LCMV_tmap.png']));
    close(fig);

    % interpolate onto MRI 
    mri_cm = ft_convert_units(defaults.mri.mri, 'cm');

    cfg = [];
    cfg.parameter = 'p1';
    sourceint = ft_sourceinterpolate(cfg, splot, mri_cm);

    cfg = [];
    cfg.method       = 'slice';
    cfg.funparameter = 'p1';
    cfg.funcolormap  = 'jet';
    cfg.funcolorlim  = 'maxabs';

    fig = figure;
    ft_sourceplot(cfg, sourceint);
    title(sprintf('%s LCMV P1 t-map (interp)', subj_code));
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code '_P1_LCMV_slice.png']));
    close(fig);

    
    %% Alternative method: Dipole fitting around P1
    cfg = [];
    cfg.latency = p1_win;
    tl_p1 = ft_selectdata(cfg, tl_ERP);

    cfg = [];
    cfg.numdipoles = 1;
    cfg.gridsearch = 'yes';
    cfg.sourcemodel = grid_sourcemodel;
    cfg.headmodel  = vol_cm;
    cfg.elec       = elec_ft;
    cfg.channel    = tl_p1.label;
    dip = ft_dipolefitting(cfg, tl_p1);

    % plot dipole + electrodes + head surface
    fig = figure; hold on;
    try
        ft_plot_vol(vol_cm, 'facecolor', 'none'); hold on;
        ft_plot_sens(elec_ft, 'style', 'k.');
        ft_plot_dipole(dip.dip.pos, dip.dip.mom, 'color', 'r');
        view([0 0 1]); camlight;
        title(sprintf('%s P1 dipole fit', subj_code));
    catch
        ft_plot_mesh(vol_cm.bnd(1), 'facecolor', 'none');
        ft_plot_sens(elec_ft, 'style', 'k.');
        ft_plot_dipole(dip.dip.pos, dip.dip.mom, 'color', 'r');
        view([0 0 1]); camlight;
        title(sprintf('%s P1 dipole fit', subj_code));
    end
    saveas(fig, fullfile(paths.outputs.headmodel, [subj_code '_P1_dipolefit.png']));
    close(fig);