function croppedVertices = fcn_MapGen_verticesCropToAABB(...
    vertices, interiorPoint, AABB, figNum, options)
% fcn_MapGen_verticesCropToAABB
% crops the given vertices of a polytope to an axis-aligned bounding box
%
% FORMAT:
%
%    [croppedVertices] = ...
%     fcn_MapGen_verticesCropToAABB(...
%     vertices, ...
%     interiorPoint,...
%     AABB,...
%     (FigNum=figNum) ...
%     )
%
%    The older form, with (figNum) by position, still works. It is kept for
%    existing code, and will be removed some day.
%
% INPUTS:
%
%     vertices: the list of vertex points defining the polytope, in [x y]
%     format, where x and y are columns
%
%     interiorPoint: a point inside the polytope, in [x y]
%     format, where x and y are scalars
%
%     AABB: the axis-aligned bounding box, in format of
%     [xmin ymin xmax ymax], wherein the resulting polytopes must be
%     bounded.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results; the plot is added to what is
%     in the figure already. Default is [] (no figure). If set to -1, skips
%     any input checking or debugging, no figures will be generated, and
%     sets up code to maximize speed.
%
% OUTPUTS:
%
%     croppedVertices: the resulting vertices of the polytope, forced to
%     fit within the AABB
%
% DEPENDENCIES:
%
%     fcn_MapGen_AABBsnapTo
%     fcn_MapGen_AABBConvertToWalls
%     fcn_MapGen_polytopeProjectVerticesOntoWalls
%     fcn_MapGen_polytopeRemoveColinearVertices
%     fcn_Path_findSensorHitOnWall
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_verticesCropToAABB
% for a full test suite.
%
% This function was written on 2021_07_11 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

%
% REVISION HISTORY:
%
% 2021_07_11 by Sean Brennan, sbrennan@psu.edu
% - first write of function
% 
% 2021_07_30 by Sean Brennan, sbrennan@psu.edu
% - fixed errors due to corners being omitted
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_10 by Sean Brennan, sbrennan@psu.edu
% - changed fcn_MapGen_findIntersectionOfSegments to use
%   % fcn_Path_findSensorHitOnWall instead, as the Path function is better
%   % tested/debugged and regularly updated
% - renamed variables for clarity
% - improved plotting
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
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - An interior point on or outside the box is moved just inside the given
%   % box. It was moved to about 0 or 1, right only for the unit square (B026)

% TO-DO:
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - check that interior point is actually inside vertices!

% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    vertices
    interiorPoint
    AABB
    figNum = []            % OLD positional 4th input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:verticesCropToAABB:bothForms', ...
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
    debug_figNum = 999978; 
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

        % Check the vertices input, only can have 2 columns
        if ~isnumeric(vertices) || ~ismatrix(vertices) || size(vertices,2)~=2 || isempty(vertices) || any(isnan(vertices),'all')
            error('MapGen:verticesCropToAABB:badVertices', ...
                'vertices must be 1 or more rows of 2 numbers, [x y], with no NaN.');
        end

        % Check the interiorPoint input, 2 columns with 1 row
        if ~isnumeric(interiorPoint) || ~isequal(size(interiorPoint),[1 2]) || any(isnan(interiorPoint))
            error('MapGen:verticesCropToAABB:badInteriorPoint', ...
                'interiorPoint must be 1 row of 2 numbers, [x y], with no NaN.');
        end

        % Check the AABB input, 4 columns with 1 row
        if ~isnumeric(AABB) || ~isequal(size(AABB),[1 4]) || any(isnan(AABB))
            error('MapGen:verticesCropToAABB:badAABB', ...
                'AABB must be 1 row of 4 numbers, [xmin ymin xmax ymax], with no NaN.');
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

% Make sure vertices are not looped around or have any repeats
vertices = unique(round(vertices,6),'rows','stable');
NuniqueVertices = length(vertices(:,1));

% Convert axis-aligned bounding box to wall format
walls = fcn_MapGen_AABBConvertToWalls(AABB, -1);

% Open the figure if doing debugging
if flag_do_debug
    debugFigure = figure(debug_figNum);
    clf(debugFigure);
    debugAxes = axes('Parent',debugFigure);
    hold(debugAxes,'on');

    % Set the axis
    scale = max(AABB,[],'all') - min(AABB,[],'all');
    new_axis = [AABB(1)-scale/2 AABB(3)+scale/2 AABB(2)-scale/2 AABB(4)+scale/2];
    axis(debugAxes,new_axis);

    % Plot the original vertices as quiver
    vertexLoop = [vertices; vertices(1,:)];    
    arrowMagnitudes = diff(vertexLoop,1,1);
    quiver(debugAxes,vertices(:,1), vertices(:,2), arrowMagnitudes(:,1), arrowMagnitudes(:,2),1,'-','LineWidth',3);    

    % Plot the walls
    plot(debugAxes,walls(:,1),walls(:,2),'k-','LineWidth',3);

    % Plot the interior point
    plot(debugAxes,interiorPoint(:,1),interiorPoint(:,2),'ro');

end

% Nudge the interior point inward, if it is on a border
interiorPoint = ...
    fcn_INTERNAL_nudgeInteriorPointInward(interiorPoint, AABB);

if flag_do_debug
    % Plot the new interior point
    plot(debugAxes,interiorPoint(:,1),interiorPoint(:,2),'ro');

end

% Remove any infinite points
if any(isinf(vertices(:,1)))
    indicesInfinite = find(isinf(vertices(:,1)));
    if length(indicesInfinite)>2
        error('More than 2 infinite vertices found in a polytope. May cause problems!');
    end
    indexBefore = mod(indicesInfinite-2,NuniqueVertices)+1;
    indexAfter  = mod(indicesInfinite,NuniqueVertices)+1;

    % Snap points to nearest wall
    pointBeforeInf = fcn_MapGen_AABBsnapTo(AABB,vertices(indexBefore,:),1,-1);
    pointAfterInf  = fcn_MapGen_AABBsnapTo(AABB,vertices(indexAfter,:),1,-1);

    if flag_do_debug
        % Plot the snap points
        plot(debugAxes,pointBeforeInf(:,1),pointBeforeInf(:,2),'g.','MarkerSize',30);
        plot(debugAxes,pointAfterInf(:,1),pointAfterInf(:,2),'r.','MarkerSize',30);
    end

    if indexBefore<indexAfter
        % Normal case
        vertices_no_infinite = [vertices(1:indexBefore,:); pointBeforeInf; pointAfterInf; vertices(indexAfter:end,:)];
    else
        % This case happens when inf is either at very start or end
        % this [inf 2a 3 4 5b]  
        % or   [1a 2 3 4b inf]
        vertices_no_infinite = [pointBeforeInf; pointAfterInf; vertices(indexAfter:indexBefore,:)];
    end
else
    vertices_no_infinite = vertices;
end

if flag_do_debug
    % Plot the vertices_no_infinite as a vertex loop
    verticesLooped = [vertices_no_infinite; vertices_no_infinite(1,:)];
    plot(debugAxes,verticesLooped(:,1),verticesLooped(:,2),'c.-','MarkerSize',10);
end


% Sometimes the polytopes intersect the box boundaries. We can artificially
% add these border crossings as extra points so that we can project the
% polytope correctly back onto walls (in a later step).
[all_points, flag_was_intersection] = ...
    fcn_INTERNAL_findAllPoints(vertices_no_infinite, walls);

if flag_do_debug
    % Plot the all_points locations
    plot(debugAxes,all_points(:,1),all_points(:,2),'r.-','MarkerSize',30);
end

% Check for the enclosing case where the polytope goes completely around
% the bounding box (e.g. bounding box is INSIDE the polytope!?!). In this
% case, there will be no projection, and so we should just exit.
flag_vertices_outside = ((vertices_no_infinite(:,1)>=AABB(1,3)) + ...
    (vertices_no_infinite(:,1)<=AABB(1,1))).*((vertices_no_infinite(:,2)>=AABB(1,4)) + ...
    (vertices_no_infinite(:,2)<=AABB(1,2)));
if all(flag_vertices_outside) && (flag_was_intersection==0)
    croppedVertices = walls;
else

    % all_points_no_inf = all_points(~isinf(all_points(:,1)),:);
    all_points_no_inf = all_points; 

    % From the interior point, project all_points back onto the wall to create
    % a polytope limited by the bounding box.
    [projected_points_raw] = ...
        fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
        interiorPoint,...
        all_points_no_inf,...
        walls(1:end-1,:),...
        walls(2:end,:), -1);

    % Remove repeat points
    projected_points = unique(round(projected_points_raw,6),'rows','stable');

    if flag_do_debug
        % Plot the projected_points locations
        plot(debugAxes,projected_points(:,1),projected_points(:,2),'go-');
    end


    % Use the cross-product to eliminate co-linear points, as sometimes the
    % above process generates multiple points in a line, which is technically
    % not a polytope.
    [croppedVertices] = ...
        fcn_MapGen_polytopeRemoveColinearVertices(...,
        projected_points, -1);

    % Sometimes the cross-product step above removes the repeated last vertex.
    % So we may have to fix this
    if ~isempty(croppedVertices)
        if ~isequal(croppedVertices(1,:),croppedVertices(end,:))
            croppedVertices = [croppedVertices; croppedVertices(1,:)];
        end
    else
        error('Error in cropPolytopeToRange');
    end



end % Ends if statement to check if all points are enclosed


%§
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
    % The plot is added to the axes of the figure, if there are any
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    hold(axesHandle,'on');

    % Plot the input interiorPoint
    plot(axesHandle,interiorPoint(:,1),interiorPoint(:,2),'g.','MarkerSize', 30, 'DisplayName','Input: interiorPoint');

    % Plot the original vertices
    plot(axesHandle,...
        [vertices(:,1); vertices(1,1)],...
        [vertices(:,2); vertices(1,2)],...
        '.-', 'LineWidth',5, 'DisplayName','Input: vertices');

    % Plot the AABB
    plot(axesHandle,walls(:,1),walls(:,2),'k.-','LineWidth',3,'DisplayName','Input: AABB');

    % Plot the croppedVertices locations
    plot(axesHandle,croppedVertices(:,1),croppedVertices(:,2),'mo-','LineWidth',1, 'DisplayName','Output: croppedVertices');

    legend(axesHandle,'Interpreter','none');

end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends the function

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

%% fcn_INTERNAL_findAllPoints
function [all_points, flag_was_intersection] = fcn_INTERNAL_findAllPoints(vertices,walls)
% Finds all vertices where the polytope intersects the walls, as well as
% any wall start locations that are within the polytope

% Fill in blank all_points as starter
all_points = [];

% Check if any of the corners, e.g. where the walls start, are inside the
% polytope. If so, need to add these.
test_points = walls(1:4,:);
in_polytope = inpolygon(test_points(:,1),test_points(:,2),vertices(:,1),vertices(:,2));
if any(in_polytope)
    all_points = [all_points; test_points(in_polytope,:)];
end

% Pad the vertices to wrap around, so we don't miss the last wall
vertices = [vertices; vertices(1,:)];
start_vertices = vertices(1:end-1,:);
end_vertices = vertices(2:end,:);

% For each vertex edge, check to see if that edge crosses a wall. If so,
% save that point to all points along with prior vertices
flag_was_intersection = 0;
% Find all intersection points
for ith_point = 1:length(start_vertices(:,1))
    all_points = [all_points; start_vertices(ith_point,:)]; %#ok<AGROW>

    % Define start and end of the sensor
    sensor_vector_start = start_vertices(ith_point,:);
    sensor_vector_end = end_vertices(ith_point,:);

    % Define the start and end of the walls
    wall_start = walls(1:end-1,:);
    wall_end = walls(2:end,:);

    % Call a function that determines where and if the sensor crosses the
    % walls
    [distance, location] = ...
        fcn_Path_findSensorHitOnWall(...
        wall_start,...           % wall start
        wall_end,...             % wall end
        sensor_vector_start,...  % sensor_vector_start
        sensor_vector_end,...    % sensor_vector_end
        (1), ...                 % (flag_search_return_type) -- 1 means ALL hits of any results,
        (0), ...                 % (flag_search_range_type)  -- 0 means only if overlapping wall/sensor, ...
        ([]),...                 % (tolerance) -- default is eps * 1000,
        (-1));                   % (figNum) -- -1 means to use "fast mode")

    if ~isnan(distance)
        all_points = [all_points; location]; %#ok<AGROW>
        flag_was_intersection = 1;
    end

end
% Save last poing
all_points = [all_points; end_vertices(ith_point,:)]; 

% Get rid of duplicates (occurs when two points are both on edges)
all_points = unique(round(all_points,6),'rows','stable');

end % Ends fcn_INTERNAL_findAllPoints

%% fcn_INTERNAL_nudgeInteriorPointInward
function interiorPoint = fcn_INTERNAL_nudgeInteriorPointInward(interiorPoint,box)
% If the interior point is on the edge of the box, or even outside, this
% nudges the interior point to the true interior: just inside the wall that
% it is on or beyond. x (column 1) and y (column 2) are done one by one.

box = double(box);
for ith_axis = 1:2
    lowWall  = box(1,ith_axis);
    highWall = box(1,ith_axis+2);

    % "Just inside" is 1e-8 from the wall, or less for a box smaller than 1.
    % Far from the origin, such as UTM meters, numbers are too coarse for
    % that, so there it is 1000 times their spacing (eps); but never beyond
    % the middle of the box.
    boxSize = highWall - lowWall;
    lowNudge  = min(max(1e-8*min(1,boxSize), 1000*eps(lowWall)),  boxSize/2);
    highNudge = min(max(1e-8*min(1,boxSize), 1000*eps(highWall)), boxSize/2);

    if interiorPoint(1,ith_axis)<=lowWall
        interiorPoint(1,ith_axis) = lowWall + lowNudge;
    elseif interiorPoint(1,ith_axis)>=highWall
        interiorPoint(1,ith_axis) = highWall - highNudge;
    end
end
end % Ends fcn_INTERNAL_nudgeInteriorPointInward



