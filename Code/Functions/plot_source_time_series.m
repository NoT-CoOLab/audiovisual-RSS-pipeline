function plot_source_time_series(subj_code, defaults, source_ROI_aud_left, source_ROI_aud_right, source_ROI_vis, phaseVal, stateTxt, ax)
% SANITY_PLOT_SOURCES_PHASE
% Plot average time courses for a chosen phase from the aud left, aud right, and vis ROI sources.
% Call once before and one after sign flipping. 
%
% Inputs
%   subj_code  : numeric or char subject id (for title only)
%   defaults (struct): Default project variables, including .backsort_bandpass_freqs
%   source_*   : FieldTrip-like data structs (trial/time fields)
%   phaseVal   : numeric phase to select (e.g., 90 or 270)
%   stateTxt   : 'before' / 'after' (or any label)

if nargin < 8 || isempty(ax)
    fh = figure('Color','w','Position',[320 240 600 420]);
    ax = gca;
else
    fh = ancestor(ax,'figure');
end

axes(ax); cla(ax); hold(ax,'on');

if isempty(stateTxt), stateTxt = ''; end
if isnumeric(subj_code), s = sprintf('%02d',subj_code); else, s = char(subj_code); end
hasVis = ~isempty(source_ROI_vis);

% define phaseLabel 
if isnumeric(phaseVal), phaseLabel = sprintf('phase %g', phaseVal); else phaseLabel = phaseVal; end % use the string as-is in the title

unimodal = ischar(phaseVal) || isstring(phaseVal);
unimodal = unimodal && strcmpi(string(phaseVal), "unimodal");

% -------- select trials by phase (fallback to ALL with a warning) --------
if unimodal
    sel_alg = true(1, numel(source_ROI_aud_left.trial));
    sel_arg = true(1, numel(source_ROI_aud_right.trial));
    if hasVis, sel_vis = true(1, numel(source_ROI_vis.trial)); end
else
    if isfield(defaults,'phase_trialinfo') && ~isempty(defaults.phase_trialinfo)
        phaseField = defaults.phase_trialinfo;
    else
        phaseField = [];
    end
    sel_alg = select_by_phase(source_ROI_aud_left, phaseVal, phaseField);
    sel_arg = select_by_phase(source_ROI_aud_right, phaseVal, phaseField);
    if hasVis, sel_vis = select_by_phase(source_ROI_vis, phaseVal, phaseField); end
end

% Filter data with fieldtrip
% Use a dedicated narrow filter for visualisation if defined, otherwise fall back to the analysis filter
if isfield(defaults, 'plot_bandpass_freqs')
    bpRange = defaults.plot_bandpass_freqs;
else
    bpRange = defaults.backsort_bandpass_freqs;
end
% cfg = [];
% cfg.bpfilter   = 'yes';
% cfg.bpfreq     = [bpRange(1)  bpRange(2)];
% cfg.bpfilttype = 'fir';
% source_ROI_aud_left = ft_preprocessing(cfg, source_ROI_aud_left);
% source_ROI_aud_right = ft_preprocessing(cfg, source_ROI_aud_right);
% if hasVis
%   source_ROI_vis = ft_preprocessing(cfg, source_ROI_vis);
% end


% -------- averages (first VE row if multiple) --------
[t,  alg_avg] = mean_ts(source_ROI_aud_left, sel_alg);
[~,  arg_avg] = mean_ts(source_ROI_aud_right, sel_arg);
vis_avg = [];

% Account for 90 degree lag
% fs = 1/mean(diff(source_ROI_vis.time{1}));
% shift_samples = round((6.25e-3) * fs);   % 6.25 ms forward
% for k = 1:numel(source_ROI_vis.trial)
%     x = source_ROI_vis.trial{k}(1,:);  % assuming 1 virtual electrode row
%     source_ROI_vis.trial{k}(1,:) = circshift(x, shift_samples);  % forward shift
% end

% Then calulcate average
if hasVis, [~, vis_avg] = mean_ts(source_ROI_vis, sel_vis); end

% % -------- band-pass around FOI (for correlations) --------
fs = 1/mean(diff(t));
[b,a] = butter(4, bpRange/(fs/2), 'bandpass');
alg_bp = filtfilt(b,a,alg_avg);
arg_bp = filtfilt(b,a,arg_avg);
if hasVis, vis_bp = filtfilt(b,a,vis_avg); end


% Pearson correlations on band-passed averages (whole trace)
r_AL_AR  = corr(alg_bp(:), arg_bp(:), 'rows','complete');
r_AL_VIS = NaN; r_AR_VIS = NaN;
if hasVis
    r_AL_VIS = corr(alg_bp(:), vis_bp(:), 'rows','complete');
    r_AR_VIS = corr(arg_bp(:), vis_bp(:), 'rows','complete');
end

% Print quick summary
if hasVis
    fprintf('%s | phase %s | %s | BP [%g %g] Hz | r(AL,AR)=%.2f  r(AL,VIS)=%.2f  r(AR,VIS)=%.2f\n', ...
        s, phaseLabel, stateTxt, bpRange(1), bpRange(2), r_AL_AR, r_AL_VIS, r_AR_VIS);
else
    fprintf('%s | phase %s | %s | BP [%g %g] Hz | r(AL,AR)=%.2f\n', ...
        s, phaseLabel, stateTxt, bpRange(1), bpRange(2), r_AL_AR);
end

% --- scaled copies only for plotting (does not change data) ---
alg_plot = alg_bp / max(eps, std(alg_bp,'omitnan'));
arg_plot = arg_bp / max(eps, std(arg_bp,'omitnan'));
if hasVis
    vis_plot = vis_bp / max(eps, std(vis_bp,'omitnan'));
end

% -------- y-lims --------
Y = [alg_plot(:); arg_plot(:)];
if hasVis, Y = [Y; vis_plot(:)]; end
ymax = max(1e-6, max(abs(Y)));
usedYLim = [-1.1*ymax 1.1*ymax];

% -------- plot --------
plot(t, alg_plot , 'b', 'LineWidth',1.2);
plot(t, arg_plot , 'r', 'LineWidth',1.2);
leg = {'source aud left','source aud right'};
if hasVis
    plot(t, vis_plot, 'Color',[0.93 0.69 0.13], 'LineWidth',1.2);
    leg{end+1} = 'source vis';
end
title(sprintf('%s phase %s — %s', s, phaseLabel, stateTxt));
xlabel('time (s)'); ylabel('voltage'); ylim(usedYLim); box on;
legend(leg,'Location','northeast');



% Calculate phase

fs = 1 / mean(diff(t));   % sampling rate

% --- Hilbert transform to get instantaneous phase ---
alg_phase = angle(hilbert(alg_avg));
arg_phase = angle(hilbert(arg_avg));

if hasVis
    vis_phase = angle(hilbert(vis_avg));

    % --- Phase difference in degrees (wrapped between -180 and 180) ---
    phaseDiff_vis_AL = rad2deg(wrapToPi(vis_phase - alg_phase));
    phaseDiff_vis_AR = rad2deg(wrapToPi(vis_phase - arg_phase));

    % --- Optional: compute circular mean phase difference over time ---
    meanDiff_vis_AL = rad2deg(angle(mean(exp(1i * deg2rad(phaseDiff_vis_AL)))));
    meanDiff_vis_AR = rad2deg(angle(mean(exp(1i * deg2rad(phaseDiff_vis_AR)))));

    fprintf('Mean phase difference (VIS–AL): %.1f°\n', meanDiff_vis_AL);
    fprintf('Mean phase difference (VIS–AR): %.1f°\n', meanDiff_vis_AR);
end
end

% ================= helpers =================
function sel = select_by_phase(src, phaseVal, phaseField, phaseLabel)
% Return a logical vector selecting trials with a given phase value
%
% The function tries to identify the phase column in trialinfo, which can be stored
% in several formats depending on the pipeline. If no matching trials are found, it falls back
% to selecting all trials with a warning.
%
% Inputs:
%   src        : FieldTrip data struct with .trial and .trialinfo fields
%   phaseVal   : numeric phase value to match (e.g., 0, 90, 180, 270)
%   phaseField : column index (if trialinfo is numeric) or field name (if struct/table)
%                to look up the phase value. Can be empty if the field name should be
%                auto-detected from common candidates.
%   phaseLabel : label for phaseVal
%
% Outputs:
%   sel        : 1 x nTrials logical vector, true for trials matching phaseVal
%
nT  = numel(src.trial);
sel = true(1, nT);
if ~isfield(src,'trialinfo') || isempty(src.trialinfo), return; end
ti = src.trialinfo;

% Decide which field/column to use if not provided
fld  = '';
cand = {'phase','phase_offset','phaseOffset','phaseDiff'};
vals = [];

% Expect cell array of structs (one struct per trial)
if iscell(ti) && ~isempty(ti) && isstruct(ti{1})
    if isempty(fld)
        for k = 1:numel(cand)
            if isfield(ti{1}, cand{k}), fld = cand{k}; break; end
        end
    end
    if ~isempty(fld) && isfield(ti{1}, fld)
        try
            v = cellfun(@(x) x.(fld), ti);
            if isnumeric(v), vals = v(:)'; end
        catch
        end
    end
% If trialinfo is a numeric matrix (trials x columns or columns x trials)
% phaseField must be a column index in this case
elseif isnumeric(ti) && ~isvector(ti)
    if nargin >= 3 && ~isempty(phaseField) && isnumeric(phaseField) && isscalar(phaseField)
        col = phaseField;
        if size(ti,1) == nT && col <= size(ti,2)
            vals = ti(:,col)';
        elseif size(ti,2) == nT && col <= size(ti,1)
            vals = ti(col,:);
        end
    end
% if it is a vector
elseif isnumeric(ti) && isvector(ti)
    vals = ti(:)';
% if it is a table
elseif istable(ti)
    if isempty(fld)
        for k = 1:numel(cand)
            if any(strcmp(ti.Properties.VariableNames, cand{k})), fld = cand{k}; break; end
        end
    end
    if ~isempty(fld) && any(strcmp(ti.Properties.VariableNames, fld))
        v = ti.(fld);
        if isnumeric(v), vals = v(:)'; end
    end
end

% Match trials to the requested phase value
if ~isempty(vals)
    m = min(numel(vals), nT);
    sel = true(1, nT);
    sel(1:m) = (vals(1:m) == phaseVal);
    % If no trials match, fall back to all trials with a warning
    if ~any(sel)
        warning('No trials match %s; using ALL trials.', phaseLabel);
        sel = true(1, nT);
    end
end
end

function [t, avg] = mean_ts(src, sel)
% Average first VE row across selected trials.
nT = numel(src.trial);
if nargin < 2 || isempty(sel), sel = true(1,nT); end
idx = find(sel); if isempty(idx), idx = 1:nT; end
t = src.time{idx(1)};
nS = numel(t);
X = zeros(numel(idx), nS);
for k = 1:numel(idx)
    tr = src.trial{idx(k)};
    if size(tr,1) > 1, tr = tr(1,:); end
    X(k,:) = double(tr);
end
avg = mean(X,1,'omitnan');
end
