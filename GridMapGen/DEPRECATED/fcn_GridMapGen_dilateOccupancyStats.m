function varargout = fcn_GridMapGen_dilateOccupancyStats(varargin)
% fcn_GridMapGen_dilateOccupancyStats
% The old name of fcn_MapGen_gridDilateOccupancyStats. It warns about the
% rename, then calls that function with the same inputs, and returns its
% outputs. It is kept so that code in other repos does not stop. Use the
% new name in all new code.
%
% FORMAT:
%
%     The same as fcn_MapGen_gridDilateOccupancyStats: see its header.
%
% INPUTS:
%
%     The same as fcn_MapGen_gridDilateOccupancyStats
%
% OUTPUTS:
%
%     The same as fcn_MapGen_gridDilateOccupancyStats
%
% DEPENDENCIES:
%
%     fcn_MapGen_gridDilateOccupancyStats
%
% EXAMPLES:
%
%     To turn off this warning, for example in a loop:
%     warning('off','MapGen:renamedFunction');
%
% See the script: script_test_fcn_MapGen_gridOldNames
% for a full test suite.
%
% This function was written on 2026_12_25 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the wrapper, when the function was renamed (W009)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - remove this file once no repo uses the old name

warning('MapGen:renamedFunction', ['fcn_GridMapGen_dilateOccupancyStats is renamed. ' ...
    'Use fcn_MapGen_gridDilateOccupancyStats instead.']);

% At least one output is asked for, so that a call without any still sets
% "ans", as before
[varargout{1:max(nargout,1)}] = fcn_MapGen_gridDilateOccupancyStats(varargin{:});

end % Ends the function
