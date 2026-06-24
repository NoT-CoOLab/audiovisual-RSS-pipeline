function group_lookup = load_group_info(defaults)
% LOAD_GROUP_INFO Load subject group information from participants file.
%
% Returns an empty table if group-based analyses are disabled.

group_lookup = table();

% Stop immediately if grouping is not requested
if ~isfield(defaults, 'groups') || ...
   ~isfield(defaults.groups, 'use_groups') || ...
   ~defaults.groups.use_groups
    return
end

% Check required settings
if ~isfield(defaults, 'participants_file')
    error('defaults.participants_file is missing, but defaults.groups.use_groups is true.');
end

if ~isfield(defaults.groups, 'group_column')
    error('defaults.groups.group_column is missing, but defaults.groups.use_groups is true.');
end

% Check file exists
if ~exist(defaults.participants_file, 'file')
    error('Participants file not found: %s', defaults.participants_file);
end

% Read file depending on extension
[~,~,ext] = fileparts(defaults.participants_file);

switch lower(ext)
    case '.tsv'
        participants_tbl = readtable(defaults.participants_file, ...
            'FileType', 'text', ...
            'Delimiter', '\t');
    case '.csv'
        participants_tbl = readtable(defaults.participants_file);
    otherwise
        error('Unsupported participants file extension: %s', ext);
end

% Check required columns
if ~ismember('participant_id', participants_tbl.Properties.VariableNames)
    error('Participants file must contain a column named "participant_id".');
end

if ~ismember(defaults.groups.group_column, participants_tbl.Properties.VariableNames)
    error('Participants file must contain the group column "%s".', defaults.groups.group_column);
end

% Keep only the relevant columns
group_lookup = participants_tbl(:, {'participant_id', defaults.groups.group_column});
group_lookup.Properties.VariableNames = {'participant_id', 'group'};

% Convert to string for robust matching
group_lookup.participant_id = string(group_lookup.participant_id);
group_lookup.group = string(group_lookup.group);
end