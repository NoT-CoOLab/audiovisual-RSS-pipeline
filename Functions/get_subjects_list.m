function subject_codes = get_subjects_list(paths)
    subjDirs = dir(fullfile(paths.data.raw, 'sub-*'));
    subjDirs = subjDirs([subjDirs.isdir]);
    
    % keep only subjects that have an EEG folder (we don't analyse participants
    % below guessing threshold)
    hasEEG = false(numel(subjDirs),1);
    for i = 1:numel(subjDirs)
        eegPath = fullfile(subjDirs(i).folder, subjDirs(i).name, 'eeg');
        hasEEG(i) = exist(eegPath,'dir') == 7;
    end
    
    subject_codes = subjDirs(hasEEG); % e.g. ["101","102","103"...], or ["con1","con2","exp1"...]
    subject_codes = {subject_codes.name}';
    
    fprintf('Found %d subjects with EEG data in derivatives.\n', numel(subject_codes));