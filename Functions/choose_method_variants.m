function [input, fileExt] = choose_method_variants(param)
% CHOOSE_METHOD_VARIANTS - asks the user for input to select analysis parameter values and returns a filename extension
%
% Inputs:
%   param : one of "voxel", "GrammSchmidt", "bins", "Rayleigh"
%
% Outputs:
%   input : The user's reply
%   fileExt : a string to be concatenated to the name of a file to be loaded or saved

if param == "bins"

    input = questdlg('Use equal or fixed bins?', 'Decision', 'Fixed','Equal','Fixed');
    if input == "Fixed"
        fileExt = '_fixedBins';
    elseif input == "Equal"
        fileExt = '_equalBins';
    end

elseif param == "GrammSchmidt"

    input = questdlg('Apply Gram-Schmidt correction to orthogonalize source data?', 'Decision', 'Yes','No','No');
    if input == "Yes"
        fileExt = '_GS';
    elseif input == "No"
        fileExt = '';
    end

elseif param == "Rayleigh"

    input = questdlg('Keep only trials that pass the Rayleigh test?', 'Decision', 'Yes','No','No');
    if input == "Yes"
        fileExt = '_Ray';
    elseif input == "No"
        fileExt = '';
    end

else 
    fprintf("Invalid parameter name - choose either GrammSchmidt, bins, Rayleigh")
    return
end