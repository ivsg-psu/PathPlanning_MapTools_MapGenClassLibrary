function [shrunkPolytope, newVertices, newProjectionVectors, cutDistance] = ...
    fcn_MapGen_polytopeShrinkEvenly_FAST(...
    unshrunkPolytope,...
    edgeCut,...
    varargin)
% fcn_MapGen_polytopeShrinkEvenly_FAST cuts edges off the polytopes
% Each edge is cut so that the entire polytope is trimmed exactly the same
% amount from each edge. Uses the vertex skeleton method.
%
% This is implemented in three steps:
% 1. Calculate the polytope skeleton, or use the skeleton if the user
% provides this as inputs.
%
% 2. Using the cut distance, find the template that is less than or equal
% to the cut distance. If less, then calculate the additional cut and
% project the verticies to their new points based on residual cut.
%
% 3. Convert the resulting verticies into the standard polytope form.
%
% NOTE: this function is kept only for existing code, and gives a warning at
% its first call in a MATLAB session. Use fcn_VSkel_polytopeShrinkFromEdges_fast of the VertexSkeleton
% library instead:
% https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton
% It does the same job, but its outputs differ:
%   - outputs here:  [shrunkPolytope, newVertices, newProjectionVectors, cutDistance]
%     outputs there: [shrunk_polytopes, cut_distance, vertexSkeleton]
%     and a skeleton from here cannot be used there;
%   - here there is always one polytope. There, a polytope that splits gives
%     several, and one of which nothing is left gives none (isempty);
%   - there, inward corners and holes are allowed. Here, an inward corner is
%     an error, MapGen:polytopeShrinkEvenly:notConvex.
% To get all the fields of a polytope, use fcn_MapGen_polytopeShrinkEvenly.
%
% To turn off the warning:
%   warning('off','MapGen:polytopeShrinkEvenly_FAST:useVertexSkeleton')
%
% FORMAT:
%
% [shrunkPolytope, (newVertices, newProjectionVectors, cutDistance)]= ...
%     fcn_MapGen_polytopeShrinkEvenly_FAST(...
%     unshrunkPolytope,...
%     edgeCut,...
%     (figNum))
%
% OR:
%
% [shrunkPolytope, (newVertices, newProjectionVectors, cutDistance)]= ...
%     fcn_MapGen_polytopeShrinkEvenly_FAST(...
%     unshrunkPolytope,...
%     edgeCut,...
%     (precalcVertices, precalcProjectionVectors, precalcCutDistance),...
%     (figNum))
%
% INPUTS:
%
%     unshrunkPolytope: original polytope with same fields as shrunkPolytopes
%     below
%
%     edgeCut: desired cut distance from each edge
%
%    (OPTIONAL INPUTS)
%
%    [precalcVertices, precalcProjectionVectors, precalcCutDistance] :
%    the 2nd, 3rd and 4th outputs of fcn_MapGen_polytopeShrinkEvenly
%    or outputs from previous calls, used to speed up code since this
%    skeleton calculation is by far the slowest code and only needs to be
%    calculated once per polytope.
%
%      figNum: a figure number to plot results. If set to -1, skips any
%      input checking or debugging, no figures will be generated, and sets
%      up code to maximize speed. As well, if given, this forces the
%      variable types to be displayed as output and as well makes the input
%      check process verbose.
%
% OUTPUTS:
%
%     shrunkPolytope: the shrunken polytope, a structure with, for speed,
%     only one field:
%       vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%         the number of the individual polytope vertices. If nothing is
%         left, it is one point, given twice.
%
%    [newVertices, newProjectionVectors, cutDistance] : the skeleton, as
%    described in fcn_MapGen_polytopeShrinkEvenly, to be given back in on the
%    next call for the same polytope.
%
% DEPENDENCIES:
%
%     fcn_MapGen_polytopeShrinkEvenly
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_plotPolytopes
%
% % EXAMPLES:
%
% For additional examples, see: script_test_fcn_MapGen_polytopeShrinkEvenly_FAST
%
% This function was written on 2021_08_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%

% REVISION HISTORY:
%
% 2021_08_02 by Sean Brennan, sbrennan@psu.edu
% - first write of code
%
% 2022_02_13 by Sean Brennan, sbrennan@psu.edu
% - supress MATLAB's warning about flags
%
% 2023_01_15 by Sean Brennan, sbrennan@psu.edu
% - clean up comments
%
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
%
% 2025_07_29 by Sean Brennan, sbrennan@psu.edu
% - added test script
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Header names VertexSkeleton as the maintained version of this code
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Gives a warning to use fcn_VSkel_polytopeShrinkFromEdges_fast instead
% - The skeleton now comes from the VertexSkeleton library, not from
%   % MapGen's older copy. The results are the same
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Header: the output has only the vertices field
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The skeleton comes from fcn_MapGen_polytopeShrinkEvenly, so that extra,
%   % repeated and clockwise corners, shapes that shrink to a line, and very
%   % small, large or far polytopes are right here too (B038, B042)
% - A cut given as a whole-number type no longer rounds the corners
% - Plots by handle

% TO-DO:
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Warn once in a MATLAB session (until "clear functions"). A warning at every
% call would make this function about 3 times slower when a skeleton is given,
% even if the warning is turned off
persistent flagHasWarned
if isempty(flagHasWarned)
    flagHasWarned = true;
    warning('MapGen:polytopeShrinkEvenly_FAST:useVertexSkeleton', ...
        ['fcn_MapGen_polytopeShrinkEvenly_FAST is kept only for existing code. ' ...
        'Use fcn_VSkel_polytopeShrinkFromEdges_fast of the VertexSkeleton library instead. ' ...
        'Its outputs differ: [shrunk_polytopes, cut_distance, vertexSkeleton], with several polytopes ' ...
        'if the shape splits, and none if nothing is left. (This warning is given once.)']);
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 6; % The largest Number of argument inputs to the function
flag_max_speed = 0;
if (nargin==MAX_NARGIN && isequal(varargin{end},-1)) || (nargin==3 && isequal(varargin{end},-1))
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS");
    MATLABFLAG_MAPGEN_FLAG_DO_DEBUG = getenv("MATLABFLAG_MAPGEN_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_MAPGEN_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_MAPGEN_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
end


%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if (0==flag_max_speed)
    if 1 == flag_check_inputs

        % Are there the right number of inputs?
        narginchk(2,MAX_NARGIN);

        % Check the unshrunkPolytope input
        fcn_MapGen_checkPolytopes(unshrunkPolytope, 'polytopeShrinkEvenly_FAST');

        % Check the edgeCut input: 1 number, zero or more
        if ~isnumeric(edgeCut) || ~isscalar(edgeCut) || ~isreal(edgeCut) || isnan(edgeCut) || edgeCut<0
            error('MapGen:polytopeShrinkEvenly_FAST:badEdgeCut', ...
                'edgeCut must be 1 number, zero or more.');
        end

    end
end

% Does user want to input skeleton values?
flag_use_user_skeleton = 0;
if  3 < nargin % Only way this happens is if user specifies skeleton
    if nargin<5
        error('Incorrect number of input arguments');
    end
    temp = varargin{1};
    if ~isempty(temp)
        newVertices = varargin{1};
        newProjectionVectors = varargin{2};
        cutDistance = varargin{3};

        flag_use_user_skeleton = 1;
    end

end

% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if  (0==flag_max_speed) && ((MAX_NARGIN == nargin) || (3==nargin)) % Only create a figure if NOT maximizing speed
    temp = varargin{end}; % Last argument is always figure number
    if ~isempty(temp) % Make sure the user is not giving empty input
        figNum = temp;
        flag_do_plot = 1; % Set flag to do plotting
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% A cut of a whole-number type would round the corners
edgeCut = double(edgeCut);

%% STEP 1. Calculate the polytope skeleton,
% or use the skeleton if the user provides this as inputs.

% Do we need to calculate skeleton values?
if 0 == flag_use_user_skeleton
    % (With a cost, no random numbers are used)
    polytopeForSkeleton = struct('vertices',{unshrunkPolytope.vertices},'cost',0);
    [~, newVertices, newProjectionVectors, cutDistance] = ...
        fcn_MapGen_polytopeShrinkEvenly(polytopeForSkeleton, 0, -1);
end

%% STEP 2. Using the cut distance, find the template
% We want to use the one that is less than or equal to the cut distance. If
% less, then calculate the additional cut and project the verticies to
% their new points based on residual cut.


% Find the shape that is less than or equal to the cut, within the rounding
% of the depths and of the coordinates
roundoff = max(1e-13*cutDistance(end), 10*eps(max(abs(newVertices{1}),[],'all')));
shape_index = find(cutDistance<=edgeCut+roundoff,1,'last');

% Grab vertices to start from, cut to start from
template_vertices = newVertices{shape_index};
template_start_cut = cutDistance(shape_index);

if shape_index==numel(newVertices)
    % At the last depth nothing is left, and nothing moves any more
    final_vertices = template_vertices;
else
    % Calculate projection distance
    additional_cutDistance = max(0, edgeCut - template_start_cut);

    % Determine final vertices
    final_vertices = template_vertices + newProjectionVectors{shape_index}*additional_cutDistance;
end

%% STEP 3. Convert the resulting verticies into the standard polytope form
% Fill in the results
shrunkPolytope.vertices = final_vertices;

% SKIPPING FOR SPEED: fill in other fields from the vertices field
% shrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(shrunkPolytope, [], -1);


%% Plot results?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plot
    figHandle = figure(figNum);
    axesHandle = figHandle.CurrentAxes;
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    grid(axesHandle,'on');
    hold(axesHandle,'on');
    axis(axesHandle,'equal');

    % Plot the input unshrunkPolytope in red
    % fcn_MapGen_plotPolytopes(unshrunkPolytope,figNum,'r',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(unshrunkPolytope, (plotFormat), (fillFormat), (figNum));
    set(h_plot,'DisplayName','Input: unshrunkPolytope');

    % plot the output polytope in blue
    % fcn_MapGen_OLD_plotPolytopes(shrunkPolytope,figNum,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(shrunkPolytope, (plotFormat), (fillFormat), (figNum));
    set(h_plot,'DisplayName','Output: shrunkPolytope');

    legend(axesHandle,'Interpreter','none','Location','best');

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

% (none)

