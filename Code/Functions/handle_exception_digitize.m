function [cleaned, electrodes_to_remove] = handle_exception_digitize(exceptions, subj_code, data_or_elec)
% HANDLE_EXCEPTIONS_DIGITIZE - Handle cases where electrodes were incorrectly digitized and marked as such in
% 'exceptions.digitize'
%
% Inputs:
%   exceptions (struct): Study-specific exceptions, including .digitize 
%   subj_code (ch): The subject's code as char
%   data_or_elec (struct): A Fieldtrip data structure (like preproc_data) or Fieldtrip elec structure (e.g., from ft_read_sens())
% 
% Outputs:
%   cleaned (struct): The data_or_elec without the bad electrodes
%   electrodes_to_remove (cell array): The bad electrode labels, to later remove them from preproc data if the input was elec

% Check if the input is a data or elec structure
if isfield(data_or_elec, 'fsample') % this assumes only a data structure has an fsample field
    input_type = "data";
elseif isfield(data_or_elec, 'type') % this assumes only an elec structure has a type field
    input_type = "elec";
else
    error('Input must be a FieldTrip data or elec structure');
end

% If any exceptions were flagged at all / for this subject
if ~isempty(exceptions.digitize) && any(strcmp(subj_code, exceptions.digitize(:,1)))

    % Select all relevant electrodes and inform user
    idx_except_subj = cellfun(@(x)isequal(x,subj_code), exceptions.digitize(:,1)); % row index of the cell for this subject
    electrodes_to_remove = exceptions.digitize(idx_except_subj,2); 
    electrodes_to_remove = electrodes_to_remove{1,1}; % extract cell
    fprintf('\nEXCEPTION - %s: removing %d wrongly digitized electrodes\n', subj_code, numel(electrodes_to_remove));

    % Correct elec structure by deleting the bad electrodes' fields
    if input_type == "elec"
        for i = 1:numel(electrodes_to_remove)
            label_bad_electrode = electrodes_to_remove(i); 
            idx_bad_electrode = strcmpi(data_or_elec.label, label_bad_electrode);
    
            if any(idx_bad_electrode)
                data_or_elec.label(idx_bad_electrode)    = [];
                data_or_elec.chanpos(idx_bad_electrode,:)= [];
                data_or_elec.elecpos(idx_bad_electrode,:) = [];
            end
        end
    % Correct data structure by removing the bad electrodes using Fieldtrip
    elseif input_type == "data"
        cfg = []; 
        cfg.channel = setdiff(data_or_elec.label, electrodes_to_remove); 
        data_or_elec = ft_selectdata(cfg, data_or_elec); 
    end 
else
    electrodes_to_remove = {};
end

% Whether modified or not, return the data/elec
cleaned = data_or_elec;

end