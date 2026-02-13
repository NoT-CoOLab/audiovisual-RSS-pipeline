function data_out = apply_circshift_trials(data_in, shifts_samp)
% Circularly shift each trial in a FieldTrip-like data structure.
%
% This function implements a per-trial sample shift along the time dimension,
% which is useful for creating phase/time-jitter control conditions (e.g., for
% steady-state/ASSR evoked responses).
%
% Inputs:
%   data_in      - FieldTrip raw-like struct with fields:
%                 .trial {1xNtr} each [nChan x nTime]
%                 .time  {1xNtr} each [1 x nTime]
%                 .fsample (recommended)
%   shifts_samp  - [Ntr x 1] integer shifts in samples. Positive shifts move
%                 data forward in time (to the right). Negative shifts move
%                 data backward (to the left).
%
% Outputs:
%   data_out     - Same as data_in, but each trial matrix is circularly shifted.
%
% Example:
%   shifts = randi([-50 50], numel(data_in.trial), 1);
%   data_jit = apply_circshift_trials(data_in, shifts);

    data_out = data_in;
    for k = 1:numel(data_in.trial)
        data_out.trial{k} = circshift(data_in.trial{k}, [0 shifts_samp(k)]);
    end
end
