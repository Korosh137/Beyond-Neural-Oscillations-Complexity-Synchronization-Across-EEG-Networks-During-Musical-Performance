function [M,archivePath] = Music_EEG_Supplementary_Analysis()
% MUSIC_EEG_SUPPLEMENTARY_ANALYSIS  Run the supplement to the ninth revision.
%   [M,Z] = Music_EEG_Supplementary_Analysis;
%   This is the same as [M,Z] = Music2('supplement'). M is the run folder.
%   Z is the verified results ZIP. Keep Music2.m in this folder and set
%   the EEG and output paths in the settings block of Music2.m.
%
%   The supplement includes Figures S1-S7 and Tables S1-S3. It computes
%   the primary networks for the matched comparisons. A full Music2 run
%   already includes this analysis, so there is no need to run it twice.

folder = fileparts(mfilename('fullpath'));
expected = fullfile(folder,'Music2.m');
actual = which('Music2');
if ~isfile(expected)
    error('Music2:MissingFile','Place the ninth-revision Music2.m in %s.',folder);
end
if ~(strcmp(actual,expected) || (ispc && strcmpi(actual,expected)))
    error('Music2:PathConflict', ...
        ['Set the MATLAB Current Folder to %s and run which Music2 -all. ' ...
         'Expected %s, but MATLAB selected %s.'],folder,expected,actual);
end
[M,archivePath] = Music2('supplement');
end
