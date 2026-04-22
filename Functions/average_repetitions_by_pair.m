function [source_aud_avg, source_vis_avg, defaults] = average_repetitions_by_pair(source_aud, source_vis, defaults)
%
% Collapse repeated encoding trials into one averaged trial per pair.
%
% Inputs:
%   source_aud, source_vis : FieldTrip-like trial data structs
%   defaults.pair_trialinfo : column in trialinfo containing pair_id
%   defaults.phase_trialinfo : column in trialinfo containing phase offset
%   defaults.beh_trialinfo  : column in trialinfo containing hit / memory label
%
% Outputs:
%   source_aud_avg, source_vis_avg : same format, but one trial per pair

pair_col  = defaults.pair_trialinfo;
phase_col = defaults.phase_trialinfo;
beh_col   = defaults.beh_trialinfo;

ti = source_aud.trialinfo;
pair_ids = unique(ti(:,pair_col));

subj_id = ti(1,2);

% Flag if fewer than 32 pairs survived
if numel(pair_ids) < 32

    warning('Subject %d has only %d surviving pairs found after collapsing repetitions (< 32)', ...
        subj_id, numel(pair_ids));
end

% initialize outputs from templates
source_aud_avg = source_aud;
source_vis_avg = source_vis;

source_aud_avg.trial = {};
source_aud_avg.time = {};
source_vis_avg.trial = {};
source_vis_avg.time = {};

new_trialinfo = [];

for k = 1:numel(pair_ids)

    this_pair = pair_ids(k);
    idx = find(ti(:,pair_col) == this_pair);

    % Catch mismatches before averaging
    subset = ti(idx, [pair_col phase_col beh_col]);
    
    if any(any(diff(subset,1,1)))
        disp(subset)
        error('Mismatch in pair_id, phase_offset, or accuracy for pair %d', this_pair);
    end

    % collect auditory repetitions
    reps_aud = [];
    for j = 1:numel(idx)
        tr = source_aud.trial{idx(j)};
        if size(tr,1) > 1
            tr = tr(1,:);
        end
        reps_aud(j,:) = double(tr);
    end

    % collect visual repetitions
    reps_vis = [];
    for j = 1:numel(idx)
        tr = source_vis.trial{idx(j)};
        if size(tr,1) > 1
            tr = tr(1,:);
        end
        reps_vis(j,:) = double(tr);
    end

    % average surviving repetitions
    aud_avg = mean(reps_aud, 1, 'omitnan');
    vis_avg = mean(reps_vis, 1, 'omitnan');

    source_aud_avg.trial{end+1,1} = aud_avg;
    source_aud_avg.time{end+1,1}  = source_aud.time{idx(1)};

    source_vis_avg.trial{end+1,1} = vis_avg;
    source_vis_avg.time{end+1,1}  = source_vis.time{idx(1)};

    % Create new trialinfo:
    % [trigger subject pair_id phase_offset accuracy n_reps]
    trialinfo_row = [ ...
        ti(idx(1),1), ...        % trigger number
        ti(idx(1),2), ...        % subject
        this_pair, ...           % pair id
        ti(idx(1),phase_col), ...% phase offset
        ti(idx(1),beh_col), ...  % accuracy
        numel(idx) ...           % number of surviving repetitions
        ];

    new_trialinfo = [new_trialinfo; trialinfo_row];
end

% Update defaults
defaults.pair_trialinfo  = 3;
defaults.phase_trialinfo = 4;
defaults.beh_trialinfo   = 5;

source_aud_avg.trialinfo = new_trialinfo;
source_vis_avg.trialinfo = new_trialinfo;

% Remove sampleinfo as it is no longer valid after averaging across repetitions
% (prevents FieldTrip from propagating inconsistent sample indices and triggering warnings)
if isfield(source_aud_avg, 'sampleinfo')
    source_aud_avg = rmfield(source_aud_avg, 'sampleinfo');
end
if isfield(source_vis_avg, 'sampleinfo')
    source_vis_avg = rmfield(source_vis_avg, 'sampleinfo');
end

end