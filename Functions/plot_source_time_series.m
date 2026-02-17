function plot_source_time_series(subj_code, defaults, source_ROI_aud_left, source_ROI_aud_right, source_ROI_vis, phaseVal, stateTxt)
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

if isempty(stateTxt), stateTxt = ''; end
if isnumeric(subj_code), s = sprintf('%02d',subj_code); else, s = char(subj_code); end
hasVis = ~isempty(source_ROI_vis);

% -------- select trials by phase (fallback to ALL with a warning) --------
sel_alg = select_by_phase(source_ROI_aud_left, phaseVal, '');
sel_arg = select_by_phase(source_ROI_aud_right, phaseVal, '');
if hasVis, sel_vis = select_by_phase(source_ROI_vis, phaseVal, ''); end


% Filter data with fieldtrip
bpRange = defaults.backsort_bandpass_freqs; 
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
    fprintf('sub-%s | phase %g | %s | BP [%g %g] Hz | r(AL,AR)=%.2f  r(AL,VIS)=%.2f  r(AR,VIS)=%.2f\n', ...
        s, phaseVal, stateTxt, bpRange(1), bpRange(2), r_AL_AR, r_AL_VIS, r_AR_VIS);
else
    fprintf('sub-%s | phase %g | %s | BP [%g %g] Hz | r(AL,AR)=%.2f\n', ...
        s, phaseVal, stateTxt, bpRange(1), bpRange(2), r_AL_AR);
end

% -------- y-lims --------
Y = [alg_avg(:); arg_avg(:)];
if hasVis, Y = [Y; vis_avg(:)]; end
ymax = max(1e-6, max(abs(Y)));
usedYLim = [-1.05*ymax, 1.05*ymax];

% -------- plot --------
fh = figure('Color','w','Position',[320 240 600 420]); hold on;
plot(t, alg_bp , 'b', 'LineWidth',1.2);
plot(t, arg_bp , 'r', 'LineWidth',1.2);
leg = {'source aud left','source aud right'};
if hasVis
    plot(t, vis_bp, 'Color',[0.93 0.69 0.13], 'LineWidth',1.2);
    leg{end+1} = 'source vis';
end
title(sprintf('sub-%s phase %g — %s', s, phaseVal, stateTxt));
xlabel('time (s)'); ylabel('voltage'); ylim(usedYLim); box on;
legend(leg,'Location','northeast');



% Calculate phase

fs = 1 / mean(diff(t));   % sampling rate

% --- Hilbert transform to get instantaneous phase ---
alg_phase = angle(hilbert(alg_avg));
arg_phase = angle(hilbert(arg_avg));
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

% ================= helpers =================
function sel = select_by_phase(src, phaseVal, phaseField)
% Return logical vector for trials with given phase.
nT = numel(src.trial);
sel = true(1,nT);  % fallback = all
if ~isfield(src,'trialinfo') || isempty(src.trialinfo), return; end
ti = src.trialinfo;

% Expect cell array of structs (as in your pipeline)
if iscell(ti) && ~isempty(ti) && isstruct(ti{1})
    fld = char(phaseField);
    if isempty(fld)
        cand = {'phase','phase_offset','phaseOffset','phaseDiff'};
        for k = 1:numel(cand)
            if isfield(ti{1}, cand{k}), fld = cand{k}; break; end
        end
    end
    if ~isempty(fld) && isfield(ti{1}, fld)
        try
            vals = cellfun(@(x) x.(fld), ti, 'UniformOutput', true);
            if isnumeric(vals)
                sel = (vals == phaseVal);
                if ~any(sel)
                    warning('No trials match phase=%g (field "%s"); using ALL trials.', phaseVal, fld);
                    sel = true(1,nT);
                end
            end
        catch
            % keep ALL
        end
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
