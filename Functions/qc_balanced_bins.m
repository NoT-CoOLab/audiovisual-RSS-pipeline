function qc = qc_balanced_bins(bins, binShiftSamp)
% QC_BALANCED_BINS Quality checks for balanced bin assignment across regimes.
%
% Inputs:
%   bins         [Ntr x R] integers in 1..B (trial -> bin per regime)
%   binShiftSamp [1 x B] sample shifts for each bin
%
% Output struct qc contains flags and summaries.

    qc = struct();

    [Ntr, R] = size(bins);
    B = numel(binShiftSamp);

    % ---- Basic validity ----
    qc.in_range = all(bins(:) >= 1 & bins(:) <= B);
    qc.any_nan  = any(isnan(bins(:)));

    % ---- Check: each trial hits each bin equally often across regimes ----
    % counts_per_trial(t,b) = how many times trial t assigned to bin b across regimes
    counts_per_trial = zeros(Ntr, B);
    for b = 1:B
        counts_per_trial(:,b) = sum(bins == b, 2);
    end
    qc.counts_per_trial = counts_per_trial;

    % If R==B and Latin-square cyclic, should be exactly 1 everywhere
    qc.trial_bin_min = min(counts_per_trial, [], 'all');
    qc.trial_bin_max = max(counts_per_trial, [], 'all');
    qc.each_trial_balanced = (qc.trial_bin_min == qc.trial_bin_max);

    % Stronger: if R==B, expect exactly 1
    qc.each_trial_exactly_once = (R == B) && all(counts_per_trial(:) == 1);

    % ---- Check: each bin has equal total assignments across all regimes ----
    total_per_bin = accumarray(bins(:), 1, [B 1]);
    qc.total_per_bin = total_per_bin;
    qc.total_per_bin_equal = (min(total_per_bin) == max(total_per_bin));
    qc.total_expected = Ntr * R / B;  % should be integer if R multiple of B
    qc.total_matches_expected = all(total_per_bin == qc.total_expected);

    % ---- Check: per-regime bin counts differ by at most 1 ----
    per_regime_counts = zeros(R, B);
    for r = 1:R
        per_regime_counts(r,:) = accumarray(bins(:,r), 1, [B 1])';
    end
    qc.per_regime_counts = per_regime_counts;
    qc.per_regime_min = min(per_regime_counts, [], 2);
    qc.per_regime_max = max(per_regime_counts, [], 2);
    qc.per_regime_spread = qc.per_regime_max - qc.per_regime_min;  % should be 0 or 1
    qc.per_regime_balanced = all(qc.per_regime_spread <= 1);

    % ---- Check shifts ----
    qc.any_zero_shift_bin = any(binShiftSamp == 0);
    qc.binShiftSamp = binShiftSamp(:)';

end
