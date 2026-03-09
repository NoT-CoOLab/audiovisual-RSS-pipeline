function [ERP_aud, ERP_vis] = compute_ERP_source_bin(phase_diffs_all_trials_sorted, idx, source_aud_filt, source_vis_filt, defaults)
% COMPUTE_ERP_SOURCE_BIN - Helper function for backsort_trials_by_phase(). Compute the ERP for one subject, 
% auditory and visual ROIs, after bandpass filtering, for one realigned bin. 
%
% Inputs:
%   phase_diffs_all_trials_sorted (double) | source_aud_filt (struct) | source_vis_filt (struct): See
%   backsort_trials_by_phase()
%   idx (double): One of idx1, idx2, idx3, idx4
%
% Outputs:
%   ERP_aud (struct): Fieldtrip ERP structure, for the auditory ROI, chosen bin
%   ERP_vis (struct): Fieldtrip ERP structure, for the visual ROI, chosen bin

    if ~isempty(idx)
        cfg = [];
        if iscell(source_aud_filt.trialinfo)
            cfg.trials = cell2mat(cellfun(@(x) ismember(x.trialnum, phase_diffs_all_trials_sorted(idx,3)), source_aud_filt.trialinfo, 'UniformOutput', false));
        else % if trialinfo is a numeric array
            cfg.trials = find(ismember(source_aud_filt.trialinfo(:,defaults.trialnum_trialinfo), phase_diffs_all_trials_sorted(idx,3)));
        end
        source_aud_bin = ft_selectdata(cfg, source_aud_filt);
        source_vis_bin = ft_selectdata(cfg, source_vis_filt); 

        ERP_aud  = ft_timelockanalysis([], source_aud_bin);
        ERP_aud.label{1,1}  = 'Source';
        ERP_vis  = ft_timelockanalysis([], source_vis_bin);
        ERP_vis.label{1,1}  = 'Source';
    else % all empty
        [ERP_aud, ERP_vis] = deal([]);
    end
end