function [idx1, idx2, idx3, idx4, phases] = bin_phases_equal(phase_diffs_all_trials_sorted)
% BIN_PHASES_EQUAL
% Split the *sorted* trials into 4 equal-sized bins by count.
% Returns indices w.r.t. the rows of phase_diffs_all_trials_sorted (1..size(phase_diffs_all_trials_sorted,1)).
%
% Inputs
%   phase_diffs_all_trials_sorted : NxK matrix/table already sorted by column 1 (phase in radians)
%
% Outputs
%   idx1..idx4 : column vectors of linear indices into the INPUT vector, corresponding to the assigned bins
%   phases : phases wrapped to [-pi, pi]


    % ensure column
    phases_rad = phase_diffs_all_trials_sorted(:,1);

    % wrap to [-pi, pi]
    phases = mod(phases_rad + pi, 2*pi) - pi;

    % Handle both numeric arrays and tables
    if istable(phase_diffs_all_trials_sorted)
        phase_col = phase_diffs_all_trials_sorted{:,1};
    else
        phase_col = phase_diffs_all_trials_sorted(:,1);
    end
    phase_col = phase_col(:);

    % Valid (non-NaN) rows only
    valid_mask = ~isnan(phase_col);
    valid_idx  = find(valid_mask);          % mapping back to phase_diffs_all_trials_sorted rows
    n          = numel(valid_idx);

    if n == 0
        idx1 = []; idx2 = []; idx3 = []; idx4 = [];
        return
    end

    % Determine bin sizes as equal as possible
    q = floor(n/4);
    r = mod(n,4);                      % remainder to distribute
    bin_sizes = q * ones(1,4);
    bin_sizes(1:r) = bin_sizes(1:r) + 1;  % give one extra to the first r bins

    % Convert sizes to index ranges within the valid subset
    cuts = [0, cumsum(bin_sizes)];
    % Build bins (indices back to phase_diffs_all_trials_sorted)
    idx1 = valid_idx( (cuts(1)+1) : cuts(2) );
    idx2 = valid_idx( (cuts(2)+1) : cuts(3) );
    idx3 = valid_idx( (cuts(3)+1) : cuts(4) );
    idx4 = valid_idx( (cuts(4)+1) : cuts(5) );

    % Ensure column vectors
    idx1 = idx1(:); idx2 = idx2(:); idx3 = idx3(:); idx4 = idx4(:);
end
