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
%     polytopes - the initial polytope field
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
        if ~isnumeric(is_nonconvex) && ~islogical(is_nonconvex)
            error('MapGen:generateVoronoiDiagramBetweenPolytopes:badIsNonconvex', 'is_nonconvex must be 0 or 1.');
        end

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum)
    figure(figNum);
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

if ~is_nonconvex
    seedX = [polytopes.xv];
    seedY = [polytopes.yv];
else
    % min of diff between all points /2 so at least every side is cut in half
    distances = diff([[polytopes.xv]',[polytopes.yv]']);
    min_distance_between_verts = min(sqrt(sum(distances.*distances,2)));
    % poly_map_stats = fcn_MapGen_statsPolytopes(polytopes);
    % % want to ensure that a side with length of 2 std dev below mean is still interpolated at least in half
    % resolution = (poly_map_stats.average_side_length - 2*poly_map_stats.std_side_length)/2;
    resolution = min_distance_between_verts/2;
    interpolated_polytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, resolution);
    % Polytopes that touch can have points in common. MATLAB's voronoi would
    % leave out the repeats itself, with a warning
    seedPoints = unique([[interpolated_polytopes.xv]' [interpolated_polytopes.yv]'],'rows','stable');
    seedX = seedPoints(:,1)';
    seedY = seedPoints(:,2)';
end
[vx,vy] = voronoi(seedX, seedY);

% The plot handles, h. With a figure number, they are made in the plotting
% section below. Without one, MATLAB's voronoi draws into the current
% figure, as it always does; so it is called only if h was asked for, and
% never in fast mode
h = [];
if ~flag_do_plots && (0==flag_max_speed) && nargout>=3
    h = voronoi(seedX, seedY);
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
    h = voronoi(axesHandle, seedX, seedY);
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
