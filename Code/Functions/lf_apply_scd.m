function [scd_leadfields, elec_scd] = lf_apply_scd(grid, elec_scd_in, elec_orig)
%LF_APPLY_SCD  Transform leadfields into SCD space and return cleaned electrodes.
%
%   [scd_leadfields, elec_scd] = lf_apply_scd(grid, elec_scd_in, elec_orig)
%
%   grid        = output from ft_prepare_leadfield (with grid.leadfield)
%   elec_scd_in = electrode struct returned by ft_scalpcurrentdensity
%   elec_orig   = original electrode struct used to compute the leadfields
%
%   Returns:
%     scd_leadfields : cell array with SCD-transformed leadfields
%     elec_scd       : cleaned electrode struct (self-consistent with labels, chanpos, tra)

    % --- Align labels ---
    labels_LF  = elec_orig.label(:);   % leadfield channel labels
    labels_SCD = elec_scd_in.label(:); % SCD channel labels (includes polynomial basis)

    % Intersect: keep only true EEG channels
    [commonLabels, iSCD, iLF] = intersect(labels_SCD, labels_LF, 'stable');

    if numel(commonLabels) ~= numel(labels_LF)
        warning('Not all leadfield channels found in SCD montage, using common subset (%d/%d).', ...
                numel(commonLabels), numel(labels_LF));
    end

    % --- Build trimmed montage ---
    T = elec_scd_in.tra(iSCD, :);   % rows = selected SCD channels
    T = T(:, iLF);                  % reorder cols to match leadfield order

    % --- Clean electrode struct ---
    elec_scd = elec_scd_in;         % copy
    elec_scd.label   = commonLabels;
    elec_scd.tra     = T;

    % Match chanpos/chanori to labels
    [~, idxOrig] = ismember(commonLabels, elec_orig.label);
    elec_scd.chanpos = elec_orig.chanpos(idxOrig, :);
    if isfield(elec_orig, 'chanori')
        elec_scd.chanori = elec_orig.chanori(idxOrig, :);
    end
    elec_scd.unit = elec_orig.unit;

    % Sanity check
    nChan = numel(elec_scd.label);
    assert(size(elec_scd.tra,1)   == nChan, 'Row mismatch in tra');
    assert(size(elec_scd.chanpos,1) == nChan, 'Row mismatch in chanpos');

    % --- Transform leadfields ---
    scd_leadfields = grid.leadfield;
    idxInside = find(grid.inside);

    for k = 1:numel(idxInside)
        v = idxInside(k);
        L = grid.leadfield{v};        % [nChan × nOri]
        scd_leadfields{v} = T * L;    % transformed leadfield
        scd_leadfields{v} = 0.33 * -1 * scd_leadfields{v}; % As in Wang et al. 2023: 0.33 S/m is the default conductivity constant in the brain
    end
end
