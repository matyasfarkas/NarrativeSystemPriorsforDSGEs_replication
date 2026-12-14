function C = config(varargin)
%CONFIG  Machine-specific settings and package-relative folders of the NSP replication package.
%
%   C = config()          returns a struct with the package folders and the Dynare path.
%   C = config('dynare')  also adds Dynare to the MATLAB path (and stops with an error if it is not found).
%
%   Fields
%     ROOT         package root (the folder of this file)
%     USE_CASES    ROOT/use_cases
%     DATA         ROOT/data
%     FIG_DIR      ROOT/figures: every figure script writes its PDF here (created if absent)
%     DYNARE_PATH  the matlab/ folder of Dynare 6.3. Taken from the environment variable DYNARE_PATH; if that is
%                  empty, from the line marked EDIT below.
%
%   Every shipped MATLAB script that needs Dynare or writes a figure finds this file from its own location
%   (fullfile(fileparts(mfilename('fullpath')), '..', ...)), so no script contains a machine-specific path.
%   The shell launchers read the same settings from config.env.

C.ROOT      = fileparts(mfilename('fullpath'));
C.USE_CASES = fullfile(C.ROOT, 'use_cases');
C.DATA      = fullfile(C.ROOT, 'data');
C.FIG_DIR   = fullfile(C.ROOT, 'figures');

dp = getenv('DYNARE_PATH');
if isempty(dp)
    dp = 'EDIT_ME_path_to_Dynare_6.3/matlab';   % EDIT: e.g. the matlab folder inside your Dynare 6.3 installation
end
C.DYNARE_PATH = dp;

if ~isfolder(C.FIG_DIR), mkdir(C.FIG_DIR); end

if nargin > 0 && strcmpi(varargin{1}, 'dynare')
    if ~isfile(fullfile(C.DYNARE_PATH, 'dynare.m'))
        error('config:dynare', ['Dynare not found at "%s". Set the environment variable DYNARE_PATH to the matlab ' ...
            'folder of Dynare 6.3, or edit the line marked EDIT in %s.'], C.DYNARE_PATH, fullfile(C.ROOT, 'config.m'));
    end
    addpath(C.DYNARE_PATH);
end
end
