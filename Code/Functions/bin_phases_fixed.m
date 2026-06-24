function [idx1, idx2, idx3, idx4, phases] = bin_phases_fixed(phase_diffs_all_trials_sorted)
% BIN_PHASES_FIXED
% Wraps phases to [-pi, pi] and bins into 4 fixed 90° bins:
%   idx1:  -45° ..  +45°     (0° bin)
%   idx2:  +45° .. +135°     (90° bin)
%   idx3: +135° .. -135°     (180° bin; wrap-around)
%   idx4: -135° ..  -45°     (270° bin)
%
% Inputs
%   phase_diffs_all_trials_sorted : NxK matrix/table (phase in radians) - prior sorting by phase is optional but facilitates
%                                   comparison to bin_phases_equal()
%
% Outputs
%   idx1..idx4 : column vectors of linear indices into the INPUT vector, corresponding to the assigned bins
%   phases : phases wrapped to [-pi, pi]

    % ensure column
    phases_rad = phase_diffs_all_trials_sorted(:,1);

    % wrap to [-pi, pi]
    phases = mod(phases_rad + pi, 2*pi) - pi;

    % fixed edges in radians
    e1 = -3*pi/4;  % -135°
    e2 = -pi/4;    %  -45°
    e3 =  pi/4;    %  +45°
    e4 =  3*pi/4;  % +135°

    % indices (left-closed, right-open; wrap bin uses OR)
    idx1 = find(phases >= e2 & phases <  e3);          % -45 .. +45
    idx2 = find(phases >= e3 & phases <  e4);          % +45 .. +135
    idx3 = find(phases >= e4 | phases < -e4);          % +135 .. -135 (wrap)
    idx4 = find(phases >= e1 & phases <  e2);          % -135 .. -45
end