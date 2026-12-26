function [verticesIncludingSelfIntersections, flag_wasIntersection] = ...
    fcn_MapGen_polytopeFindSelfIntersections(vertices, figNum, options)
% fcn_MapGen_polytopeFindSelfIntersections finds the points where the
% vertices of a polytope create self-intersections, e.g. where the "walls"
% of the polytope cross each other. The algorithm returns all the points
% where this occurs within the vertices, in order. In other words, if
% vertex 1 to vertex 2 crosses an edge, then the output would be:
% [vertex1; crossing; vertex2; (etc)]
%
% FORMAT:
% 
%    [verticesIncludingSelfIntersections, flag_wasIntersection] = ...
%    fcn_MapGen_polytopeFindSelfIntersections(vertices, (FigNum=figNum))
%
%     The older form, with figNum as the last input by position, still works.
%     It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     vertices: an Nx2 matrix of [x y] vertices. For a closed outline, repeat
%     the first one at the end.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     verticesIncludingSelfIntersections: an Mx2 matrix of [x y] points,
%     which include both the input vertices and added crossings
%     (self-intersections) where walls intersect with other walls. A vertex
%     that is repeated right after itself is in it once.
%
%     flag_wasIntersection: a flag that is 0 if there were no self
%     intersections detected, 1 if there were, so that points were added
%   
% DEPENDENCIES:
% 
%     fcn_Path_findSensorHitOnWall
% 
% EXAMPLES:
%      
% For additional examples, see:
% script_test_fcn_MapGen_polytopeFindSelfIntersections
%
% This function was written on 2021_08_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu 
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_08_02 by Sean Brennan, sbrennan@psu.edu
% - first write of code
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_10 by Sean Brennan, sbrennan@psu.edu
% - updated variable names for clarity
% - changed fcn_MapGen_findIntersectionOfSegments to use
%    % fcn_Path_findSensorHitOnWall instead, as the Path function is far more
%    % tested/debugged and regularly updated
% - fixed bug with flag_wasIntersection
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
% - The figure number can be given by name, FigNum=3; the older form still
%   % works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Plots by handle; layout follows the IVSG function template v1.2
% - The debugging plot uses a figure number that exists
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The size of the outline no longer matters: very small ones got crossings
%   % that are not there
% - An outline that is not closed keeps its last point; one or two points
%   % no longer stop it
% - A corner repeated right after itself is dropped, and is not reported as
%   % a self-intersection; two of them no longer stop it
% - Whole-number classes, such as uint8, no longer stop it

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    vertices
    figNum = []            % OLD positional 2nd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopeFindSelfIntersections:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(figNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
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

        % Check the vertices input: at least 1 row and 2 columns of numbers, [x y]
        if ~isnumeric(vertices) || ~ismatrix(vertices) || isempty(vertices) || size(vertices,2)~=2 || any(isnan(vertices),'all')
            error('MapGen:polytopeFindSelfIntersections:badVertices', ...
                'vertices must have at least 1 row and 2 columns of numbers, [x y], with no NaN.');
        end

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum)
    flag_do_plots = 1;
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

% Finds all vertices where the polytope intersects itself. Assumes the
% vertices already wrap around

% Whole-number classes cannot hold the places of the crossings
if isinteger(vertices), vertices = double(vertices); end

% Work at a size near 1, so that the tolerances fit. (See the function below)
givenVertices = vertices;
[scale, tolerance] = fcn_INTERNAL_scaleAndTolerance(vertices, vertices);
vertices = vertices*scale;

% Drop vertices that are repeated right after themselves: there is no wall
% between them
if size(vertices,1)>1
    isRepeated = [sqrt(sum(diff(vertices,1,1).^2,2))<=tolerance; false];
    vertices = vertices(~isRepeated,:);
end

% Fill in blank verticesIncludingSelfIntersections as starter
verticesIncludingSelfIntersections = [];

start_vertices = vertices(1:end-1,:);
end_vertices = vertices(2:end,:);
all_indices = (1:(length(vertices(:,1))-1))'; 

flag_wasIntersection = 0;
% Find all intersection points
for ith_point = 1:length(start_vertices(:,1))
    verticesIncludingSelfIntersections = [verticesIncludingSelfIntersections; start_vertices(ith_point,:)]; %#ok<AGROW>
    
    % Define start and end of the sensor
    sensor_vector_start = start_vertices(ith_point,:);
    sensor_vector_end = end_vertices(ith_point,:);
    
    % Define the start and end of the walls
    wall_indices = all_indices(all_indices~=ith_point);
    wall_start   = start_vertices(wall_indices,:);    
    wall_end     = end_vertices(wall_indices,:);
    midpoints = (wall_start+wall_end)/2; 

    if isempty(wall_indices)
        continue; % There is only one wall, so nothing to cross
    end
    
    if flag_do_debug
        debugFigHandle = figure(debug_figNum);
        clf(debugFigHandle);
        debugAxes = axes('Parent',debugFigHandle);
        hold(debugAxes,'on');
        grid(debugAxes,'on');
        axis(debugAxes,'equal');
        grid(debugAxes,'minor');
        
        % Plot the vertices
        plot(debugAxes,vertices(:,1),vertices(:,2),'r-');
        
        % Plot the sensor
        plot(debugAxes,...
            [sensor_vector_start(1,1) sensor_vector_end(1,1)],...
            [sensor_vector_start(1,2) sensor_vector_end(1,2)],...
            'g-');
        
        % Plot the walls, and number them
        Nwalls = length(wall_start(:,1));
        for ith_wall = 1:Nwalls
            handle_plot = plot(debugAxes,...
                [wall_start(ith_wall,1) wall_end(ith_wall,1)],...
                [wall_start(ith_wall,2) wall_end(ith_wall,2)],...
                '.-','Linewidth',5);
            line_color = get(handle_plot,'Color');
            handle_text = text(debugAxes,midpoints(ith_wall,1),midpoints(ith_wall,2),sprintf('%.0d',ith_wall));
            set(handle_text,'Color',line_color);
            set(handle_text,'Fontsize',20);
        end
    end


    % Call a function that determines where and if the sensor crosses the
    % walls
    [distance, location] = ...
        fcn_Path_findSensorHitOnWall(...
        wall_start,...           % wall start
        wall_end,...             % wall end
        sensor_vector_start,...  % sensor_vector_start
        sensor_vector_end,...    % sensor_vector_end
        (1), ...                 % (flag_search_return_type) -- 1 means ALL hit of any results,
        (0), ...                 % (flag_search_range_type)  -- 0 means only if overlapping wall/sensor, ...
        (tolerance),...          % (tolerance)
        (-1));                   % (figNum) -- -1 means to use "fast mode")
    
    % Sort by distances
    sorting_data = [distance location];
    sorted_data = sortrows(sorting_data,1); % sort by 1st column
    distance = sorted_data(:,1);
    location = sorted_data(:,2:3);
    
    % Add each place once, but not the two ends of this wall: there, it always
    % meets its neighbors
    Nadded = 0;
    for ith_hit = 1:sum(~isnan(distance))
        thisPlace = location(ith_hit,:);
        if norm(thisPlace-sensor_vector_start)<=4*tolerance || norm(thisPlace-sensor_vector_end)<=4*tolerance
            continue;
        end
        if Nadded>0 && norm(thisPlace-verticesIncludingSelfIntersections(end,:))<=4*tolerance
            verticesIncludingSelfIntersections(end,:) = thisPlace;
        else
            verticesIncludingSelfIntersections = [verticesIncludingSelfIntersections; thisPlace]; %#ok<AGROW>
            Nadded = Nadded+1;
            flag_wasIntersection = 1;
        end
    end
    
end

% The last vertex, and back to the user's size
verticesIncludingSelfIntersections = [verticesIncludingSelfIntersections; vertices(end,:)]/scale;
vertices = givenVertices;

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

if flag_do_plots
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    grid(axesHandle,'on');
    grid(axesHandle,'minor');
    hold(axesHandle,'on');
    axis(axesHandle,'equal');
    
    % Plot the vertices
    plot(axesHandle,vertices(:,1),vertices(:,2),'r-');
    
    % Plot the verticesIncludingSelfIntersections
    plot(axesHandle,verticesIncludingSelfIntersections(:,1),verticesIncludingSelfIntersections(:,2),'ko');

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file); 
end

end % Ends function

%% Functions follow

%% fcn_INTERNAL_scaleAndTolerance
function [scale, tolerance] = fcn_INTERNAL_scaleAndTolerance(sizePoints, allPoints)
% The scale brings the size of sizePoints to between 1 and 2, so that the
% fixed tolerances of the Path library mean the same for a shape of any
% size. It is a power of 2, which changes no digit of the numbers. The
% tolerance is the usual one of that library, or more if the coordinates are
% so large for the size of the shape that their rounding is coarser.
extent = double(max(max(sizePoints,[],1)-min(sizePoints,[],1)));
scale = 1;
if isfinite(extent) && extent>0
    scale = 2^(-floor(log2(extent)));
end
tolerance = eps*1000;
largest = max(abs(allPoints(isfinite(allPoints))));
if ~isempty(largest)
    tolerance = max(tolerance, 10*double(eps(largest))*scale);
end
end % Ends fcn_INTERNAL_scaleAndTolerance


