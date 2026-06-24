function subj_group = get_subject_group(subj_code, group_lookup)
% GET_SUBJECT_GROUP Return the group label for one subject.
%
% Returns missing if no group lookup is available or if the subject
% is not found in the metadata file.

subj_group = string(missing);

% No groups loaded -> return missing
if isempty(group_lookup) || height(group_lookup) == 0
    return
end

% Match subject
match_idx = find(group_lookup.participant_id == subj_code, 1);

if ~isempty(match_idx)
    subj_group = group_lookup.group(match_idx);
else
    warning('Subject %s was not found in participants file.', subj_code);
end
end