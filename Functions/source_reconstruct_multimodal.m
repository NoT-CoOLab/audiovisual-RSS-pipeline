function source_reconstruct_multimodal(paths, subject_codes, subset)


%% Create output directories for subject-level plots

% Auditory left
paths.outputs.multi_aud_left_unflipped = fullfile(paths.outputs.multi, 'sign-flipping', 'aud_left', 'before_flip');
setup_dir(paths.outputs.multi_aud_left_unflipped, true); % 'true' -> new folder for today's date

paths.outputs.multi_aud_left_flipped = fullfile(paths.outputs.multi, 'sign-flipping', 'aud_left', 'after_flip');
setup_dir(paths.outputs.multi_aud_left_flipped, true); 

% Auditory right
paths.outputs.multi_aud_right_unflipped = fullfile(paths.outputs.multi, 'sign-flipping', 'aud_right', 'before_flip');
setup_dir(paths.outputs.multi_aud_right_unflipped, true); 

paths.outputs.multi_aud_right_flipped = fullfile(paths.outputs.multi, 'sign-flipping', 'aud_right', 'after_flip');
setup_dir(paths.outputs.multi_aud_right_flipped, true); 

% Visual
paths.outputs.multi_vis_unflipped = fullfile(paths.outputs.multi, 'sign-flipping', 'vis', 'before_flip');
setup_dir(paths.outputs.multi_vis_unflipped, true); 

paths.outputs.multi_vis_flipped = fullfile(paths.outputs.multi, 'sign-flipping', 'vis', 'after_flip');
setup_dir(paths.outputs.multi_vis_flipped, true); 


%% Process selected subjects

% Select a subset of subjects if specified
if isempty(subset)
    subjects_to_process = subject_codes;
else
    subjects_to_process = subset;
end

% To catch any errors
subjects_failed = [];

% Load default vol structure
load(fullfile(paths.fieldtrip.headmodel, 'standard_bem'), 'vol'); % TODO: revert to individual vol if not the same for all subjects


%% Loop through subjects

for s = subjects_to_process

    try

        %% Load data

        % Subject-specific input paths
        subj_code = char(s); % Get subject code as a char for compatibility with filenames
        paths_subj.derivative.eeg = fullfile(paths.data.derivative, ['sub-' subj_code], 'eeg\');

        % Load outputs from source_reconstruct_unimodal()
        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.elec_aligned], 'elec_ft');
        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.leadfield], 'grid');
        load([paths_subj.derivative.eeg 'sub-' subj_code filenames.leadfield_sl], 'grid_sl_finite');

        % Load preprocessed data for multimodal encoding, while handling potentially different names of the stored variable
        preproc_data = load([paths_subj.derivative.eeg 'sub-' subj_code filenames.multi.preproc]); % filenames.multi.preproc must represent encoding data only!
        fieldname_data = fieldnames(preproc_data);
        preproc_data = preproc_data(fieldname_data{1});

        % Exception: remove wrongly digitized electrodes from the data structure, if any
        preproc_data = handle_exception_digitize(exceptions, subj_code, preproc_data);









    catch 
        subjects_failed = [subjects_failed s];
    end
end

if ~isempty(subjects_failed)
    fprintf('\n⚠ WARNING: The code failed for the following subjects:\n')
    for s = subjects_failed
        fprintf('\nSubj %s\n', s);
    end
else
    fprintf('\n✅ All selected subjects processed successfully\n')
end

end
