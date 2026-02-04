function output_type = check_if_power_or_itpc(data)
% CHECK_IF_POWER_OR_ITPC - Helper function to check a data structure and return if it contains power or itpc data
%
% Inputs:
%   data (struct): Fieldtrip data structure, sensor or source level
%
% Outputs:
%   output_type (ch): 'powspctrm' for evoked power; 'itpc' for inter-trial phase coherence

if isfield(data, 'powspctrm')
    output_type = 'powspctrm';
elseif isfield(data, 'itpc')
    output_type = 'itpc';
end

end