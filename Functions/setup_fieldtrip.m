function ft_dir = setup_fieldtrip()
% SETUP_FIELDTRIP - Adds FieldTrip to the MATLAB path and configures defaults.
% The function searches recursively in the user profile (Windows/macOS/Linux)
% for a folder named like "fieldtrip-202*" (e.g., fieldtrip-20241025).
% It picks the newest version (alphabetically last) and initializes it.
%
% Outputs:
%   ft_dir (ch): the path to the initialized FieldTrip directory

    % Detect base directory (Windows vs Linux/Mac)
    base_dir = getenv('USERPROFILE'); % Windows
    if isempty(base_dir)
        base_dir = getenv('HOME');    % macOS/Linux
    end

    % Search recursively for FieldTrip folder
    d = dir(fullfile(base_dir, '**', 'fieldtrip-202*')); 
    d = d([d.isdir]); % keep only directories

    if ~isempty(d)
        % Pick the newest version (alphabetically last, since names encode date)
        [~, idx] = sort({d.name});
        ft_dir = fullfile(d(idx(end)).folder, d(idx(end)).name);

        % Add FieldTrip base directory
        addpath(ft_dir);

        % Initialize FieldTrip defaults (sets up subpaths)
        ft_defaults;

        % Re-add functions path
        addpath(fullfile('\\analyse7\project0417\code_GitHub\GammaAV\Code\Analysis\Functions'))
        %% ADD: This is still hardcoded and needs editing

        fprintf('✅ FieldTrip initialized from: %s\n', ft_dir);
    else
        warning('⚠️ No FieldTrip directory found under %s (searched recursively)', base_dir);
        ft_dir = '';
    end

end
