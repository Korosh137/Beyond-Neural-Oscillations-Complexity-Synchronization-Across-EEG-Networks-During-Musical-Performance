function [M,archivePath] = Music_EEG_Main_Analysis(varargin)
% MUSIC_EEG_MAIN_ANALYSIS  Run Music2 using the earlier command name.
%   [M,Z] = Music_EEG_Main_Analysis; runs the full manuscript and supplement.
%   Music_EEG_Main_Analysis('selftest') runs the synthetic checks.
%   All arguments are passed to the adjacent Music2.m file. Configure
%   the data and output folders in that file. M is the output directory
%   and Z is the path to the results ZIP for an analysis run.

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
[M,archivePath] = Music2(varargin{:});
end
