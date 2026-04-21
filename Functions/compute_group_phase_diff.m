function [grand_avg_vis_norm, grand_avg_aud_norm, unwrapped_phase_diff] = compute_group_phase_diff(ERPs_GA, phase, defaults)
% COMPUTE_GROUP_PHASE_DIFF - Helper function for backsort_trials_by_phase(). 
% Compute the unwrapped phase difference between the grand-average time series of visual and auditory sources; 
% return the normalized time series for the plot as well
%
% Inputs:
%   ERPs_GA (struct): See backsort_trials_by_phase()
%   phase (ch): '0', '90', '180', or '270'
%   defaults (struct): Default project variables, including .backsort_time_window (time window in s 
%                      post stimulus onset for phase difference estimation, e.g. [0.5 2.5])
%
% Outputs:
%   grand_avg_vis_norm (double): Grand average time series ERP for the visual source, z-score normalized
%   grand_avg_aud_norm (double): Grand average time series ERP for the auditory source, z-score normalized
%   unwrapped_phase_diff (double): Unwrapped phase difference betweem the visual and auditory grand average ERPs


% Extract grand-average time series data for both sources
grand_avg_vis = ERPs_GA.(['vis_' phase]).avg(1,:);
grand_avg_aud = ERPs_GA.(['aud_' phase]).avg(1,:);

% Normalise for plotting
grand_avg_vis_norm = (grand_avg_vis-mean(grand_avg_vis))/std(grand_avg_vis);
grand_avg_aud_norm = (grand_avg_aud-mean(grand_avg_aud))/std(grand_avg_aud);

% Hilbert transform to angles
angles_vis = hilbert(grand_avg_vis);
angles_aud = hilbert(grand_avg_aud);

% Instantaneous phase
instantaneous_vis = angle(angles_vis);
instantaneous_aud = angle(angles_aud);

% Instantaneous phase - unwrapped
unwrapped_vis = unwrap(instantaneous_vis);
unwrapped_aud = unwrap(instantaneous_aud);

% Select trial timepoints of interest
time_vec = ERPs_GA.(['vis_' phase]).time;
t0 = find(time_vec >= defaults.backsort_time_window(1), 1, 'first'); % from...
t1 = find(time_vec >= defaults.backsort_time_window(2), 1, 'first'); % ...to 

% Unwrapped phase difference between visual and auditory
% Note: That V-A is correct for a visual cue group was confirmed through a simulation
unwrapped_phase_diff = unwrapped_vis(t0:t1) - unwrapped_aud(t0:t1); % between 0.5–2.5 s for gamma and between 1-2 s for theta

% Rayleigh test: Does the group-average phase difference between visual and auditory follow the expected direction?
expected.dir0 = 0;
expected.dir90 = pi/2;
expected.dir180 = pi;
expected.dir270 = pi*3/2;

rayleigh_p = circ_vtest(unwrapped_phase_diff, expected.(['dir' phase]));
fprintf("\nResults of the Rayleigh test for V-A phase %s: p=%d\n", phase, rayleigh_p)

end