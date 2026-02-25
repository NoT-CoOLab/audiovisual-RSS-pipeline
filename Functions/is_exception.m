function tf = is_exception(exceptions, subj_code, cond)
% True if subj_code should be skipped.
% Works even if exceptions is empty or missing fields.

    tf = false;
    
    if isempty(exceptions) || ~isstruct(exceptions)
        return
    end
    
    if ~isfield(exceptions, 'conditions') || ~isstruct(exceptions.conditions)
        return
    end
    
    if ~isfield(exceptions.conditions, 'uni') || ~isstruct(exceptions.conditions.uni)
        return
    end
    
    if ~isfield(exceptions.conditions.uni, cond)
        return
    end
    
    skip_list = exceptions.conditions.uni.(cond);
    
    if isempty(skip_list)
        return
    end
    
    tf = any(strcmp(string(subj_code), string(skip_list)));
    
end