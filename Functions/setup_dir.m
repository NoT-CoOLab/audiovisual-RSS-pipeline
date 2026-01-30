function setup_dir(path)
% SETUP_DIR - Check if a folder exists and if not, create it

if ~exist(path, 'dir')
    mkdir(path);
    fprintf('✅ Created new directory: %s\n', path);
else
    fprintf('✅ This directory exists: %s\n', path);
end

end