function [vx,vy,h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes,is_nonconvex, figNum, options)
% fcn_MapGen_generateVoronoiDiagramBetweenPolytopes
% Wraps the matlab voronoi() function to find the voronoi diagram using
% the vertices of polytopes as the seed points, in the case of convex obstacles
% or using densely packed colinear vertices along polytope sides as seed points
% in the case of nonconvex osbtacles.  Voronoi diagram boundaries may collide
% with polytope sides but voronoi diagram boundaries bewteen obstacles are also
% calcualted.  This is similar to the process used by Masehian et al. 2004, see:
% Masehian, Ellips, and M. R. Amin‐Naseri. "A voronoi diagram‐visibility graph‐potential field compound algorithm for robot path planning." Journal of Robotic Systems 21.6 (2004): 275-300.
% To generate the medial axis between polytopes without these errant edges, you may
% wish to use the fcn_MedialAxis_* functions in PathPlanning_GridFreePathPlanners_BoundedAStar
%
%
% FORMAT:
% [vx,vy,h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes,is_nonconvex, (FigNum=figNum))
%
% The older form, with the figure number by position, still works. It is kept
% for existing code, and will be removed some day.
%
% INPUTS:
%     polytopes - the initial polytope field. An empty one gives no lines, and
%     polytopes with corners that are NaN are left out
%
%     is_nonconvex - boolean flag indicating if there are or are not non-convex polytopes
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. Default is [] (no figure).
%      If set to -1, skips any input checking or debugging, no figures will
%      be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     Outputs are forwarded directly from Matlab's voronoi function.  See here for description:
%       https://www.mathworks.com/help/matlab/ref/voronoi.html
%
%     h holds the plot handles. If figNum is not given, asking for h draws
%     into the current figure, as MATLAB's voronoi does. If figNum is -1, h
%     is empty.
%
% DEPENDENCIES:
%     Matlab's voronoi function
%     fcn_MapGen_polytopesIncreaseVertexCount
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_generateVoronoiDiagramBetweenPolytopes.m
% for a full test suite.
%
% Questions or comments? contact sjh6473@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2024_03_15
% - first written by Steve Harnett
% 
% 2025_04_16
% - commented by Steve Harnett
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% - fixed call to fcn_MapGen_polytopesFillFieldsFromVertices
% 
% 2025_07_17 by Sean Brennan, sbrennan@psu.edu
% - standardized Debugging and Input checks area, Inputs area
% - made codes use MAX_NARGIN definition at top of code, narginchk
% - made plotting flag_do_plots and code consistent across all functions
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - With a figure number, the figure shows the diagram and the polytopes,
%   % and the handles in h are valid. Before, the figure was cleared after
%   % drawing (B007)
% - Without a figure number, nothing is drawn unless h is asked for; in
%   % fast mode (figNum = -1), never, and h is then empty
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Every plotting command names its figure or axes
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - For nonconvex polytopes, the side from the last corner to the first is
%   % looked at too when choosing how closely to place the points
% - Works for an empty map, for polytopes that shrank to nothing, for polytopes
%   % that touch, and for small maps far from the origin

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.



% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    is_nonconvex
    figNum = []            % OLD positional 3rd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:generateVoronoiDiagramBetweenPolytopes:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0;
if isequal(figNum,-1)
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

        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the polytopes input. Only the corners are used here, so not
        % all the fields of a polytope are asked for
        if ~isstruct(polytopes) || ~all(isfield(polytopes,{'xv','yv'}))
            error('MapGen:generateVoronoiDiagramBetweenPolytopes:badPolytopes', 'polytopes must be a structure array with the fields xv and yv.');
        end

        % Check the is_nonconvex input
        if ~(isnumeric(is_nonconvex) || islogical(is_nonconvex)) || ~isscalar(is_nonconvex) || isnan(is_nonconvex)
            error('MapGen:generateVoronoiDiagramBetweenPolytopes:badIsNonconvex', 'is_nonconvex must be 0 or 1.');
        end
        if is_nonconvex && ~isfield(polytopes,'vertices')
            error('MapGen:generateVoronoiDiagramBetweenPolytopes:badPolytopes', 'For nonconvex polytopes, the field vertices is needed too.');
        end

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum)
    flag_do_plots = 1;
end

%% Start of main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

% The corners, as rows. A polytope that shrank to nothing may have corners
% that are NaN; it is left out
polytopes = reshape(polytopes,1,[]);
if ~isempty(polytopes)
    polytopes = polytopes(arrayfun(@(p) all(isfinite(p.xv(:))) && all(isfinite(p.yv(:))), polytopes));
end
if isempty(polytopes)
    % No polytopes, so no lines between them
    vx = zeros(2,0);
    vy = zeros(2,0);
    h = [];
    if flag_do_plots
        clf(figure(figNum));
    end
    if flag_do_debug
        fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
    end
    return
end
allX = cell2mat(arrayfun(@(p) reshape(p.xv,1,[]), polytopes, 'UniformOutput', false));
allY = cell2mat(arrayfun(@(p) reshape(p.yv,1,[]), polytopes, 'UniformOutput', false));

if ~is_nonconvex
    seedPoints = [allX' allY'];
else
    % min of distance between all points /2 so at least every side is cut in half
    sideLengths = [];
    for ith_poly = 1:numel(polytopes)
        theseX = polytopes(ith_poly).xv(:);
        theseY = polytopes(ith_poly).yv(:);
        sideLengths = [sideLengths; hypot(diff([theseX; theseX(1)]), diff([theseY; theseY(1)]))]; %#ok<AGROW>
    end
    shortestSide = min(sideLengths(sideLengths>1e-9*max(sideLengths)));
    % The steps from one polytope to the next in the list count too, unless
    % the two touch: a step of about 0 would need endless points
    listSteps = hypot(diff(allX), diff(allY));
    min_distance_between_verts = min([shortestSide listSteps(listSteps>1e-3*shortestSide)]);
    resolution = min_distance_between_verts/2;
    interpolated_polytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, resolution);
    seedPoints = [[interpolated_polytopes.xv]' [interpolated_polytopes.yv]'];
end
% Polytopes that touch can have points in common. MATLAB's voronoi would
% leave out the repeats itself, with a warning
seedPoints = unique(seedPoints,'rows','stable');
if size(seedPoints,1)<3
    error('MapGen:generateVoronoiDiagramBetweenPolytopes:notEnoughPoints', ...
        'The polytopes must have at least 3 different corners in all.');
end
seedX = seedPoints(:,1)';
seedY = seedPoints(:,2)';

% Far from (0,0), for the size of the map, rounding would spoil the lines:
% they are then worked out near (0,0) and moved back
mapShift = [0 0];
mapSize = max(max(seedPoints)-min(seedPoints));
if max(abs(seedPoints),[],'all') > 1e5*mapSize
    mapShift = mean(seedPoints,1);
end
[vx,vy] = voronoi(seedX-mapShift(1), seedY-mapShift(2));
vx = vx + mapShift(1);
vy = vy + mapShift(2);

% The plot handles, h. With a figure number, they are made in the plotting
% section below. Without one, MATLAB's voronoi draws into the current
% figure, as it always does; so it is called only if h was asked for, and
% never in fast mode
h = [];
if ~flag_do_plots && (0==flag_max_speed) && nargout>=3
    h = voronoi(seedX-mapShift(1), seedY-mapShift(2));
    fcn_INTERNAL_moveLines(h, mapShift);
end

%% Plot the results (for debugging)?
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



if flag_do_plots
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');

    % The Voronoi diagram, then the polytopes in black. The axes show the
    % polytopes: some Voronoi edges run on very far
    h = voronoi(axesHandle, seedX-mapShift(1), seedY-mapShift(2));
    fcn_INTERNAL_moveLines(h, mapShift);
    plotFormat.LineWidth = 2;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 0];
    fillFormat = [];
    fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (figNum));
    lowest  = [min(seedX) min(seedY)];
    highest = [max(seedX) max(seedY)];
    margin = 0.1*(highest-lowest);
    axis(axesHandle, [lowest(1)-margin(1) highest(1)+margin(1) lowest(2)-margin(2) highest(2)+margin(2)]);

end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends the function

%% Functions follow

%% fcn_INTERNAL_moveLines
function fcn_INTERNAL_moveLines(h, mapShift)
% Moves the lines that voronoi drew near (0,0) back to where the map is
if any(mapShift~=0)
    for ith_line = 1:numel(h)
        set(h(ith_line), 'XData', get(h(ith_line),'XData')+mapShift(1), 'YData', get(h(ith_line),'YData')+mapShift(2));
    end
end
end % Ends fcn_INTERNAL_moveLines
