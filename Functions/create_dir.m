function create_dir(path)
if ~exist(path, 'dir')
    mkdir(path);
    fprintf("\n✅Created new directory: %s\n", path);
else
    fprintf("\n✅This directory exists: %s\n", path);
end
end