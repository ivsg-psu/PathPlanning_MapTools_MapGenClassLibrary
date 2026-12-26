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
%     format, where x and y are columns. A corner at infinity is an error,
%     since the directions of its two edges are not known. The outer cells of
%     a Voronoi diagram have such corners: use
%     fcn_MapGen_verticesCropCellToAABB for them. It finds a cell from the
%     seed points.
%
%     interiorPoint: a point inside the polytope, in [x y]
%     format, where x and y are scalars. If the polytope is not convex, all
%     of it must be in sight from this point.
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
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The size and place of the box no longer matter: the work is done in
%   % fractions of the box. Crops in small and in large boxes lost corners,
%   % or stopped (B031)
% - The corners are not rounded to 6 decimals any more
% - Checks that the interior point is inside the polytope; if it is not, a
%   % better one is found
% - An error, not the whole box, if the polytope is beside the box
% - The plot shows the inputs as they were given
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - A corner at infinity is an error. Its place was guessed, and the guess
%   % was wrong for about 3 of 4 Voronoi cells (B045)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The debugging plot gives its axis limits directly (B054)

% TO-DO:
%
% (none)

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

% A corner at infinity cannot be cropped: where its two edges go is not in
% the inputs. (This is checked in fast mode too, as it takes no time)
if any(isinf(vertices),'all')
    error('MapGen:verticesCropToAABB:infiniteCorner', ...
        ['vertices has a corner at infinity, and where its two edges go is not known. ' ...
        'For the cells of a Voronoi diagram, use ' ...
        'fcn_MapGen_verticesCropCellToAABB(seedPoints, seedIndex, AABB): it needs all the seed points, ' ...
        'and the row number of the one whose cell is wanted.']);
end

% Numbers of class single give a result of class single
flagIsSingle = isa(vertices,'single') || isa(AABB,'single') || isa(interiorPoint,'single');

% The box as given, with its lower limits first
box = double(AABB);
box = [min(box(1:2),box(3:4)) max(box(1:2),box(3:4))];
vertices = double(vertices);
interiorPoint = double(interiorPoint);

% A side of the box without a limit is put well beyond the polytope
beyond = 1 + max(abs([vertices; interiorPoint; reshape(box(isfinite(box)),[],1)*[1 1]]),[],'all');
box = min(max(box,-2*beyond),2*beyond);

boxCorner = box(1:2);
boxSize   = box(3:4)-box(1:2);
if any(boxSize<=0)
    error('MapGen:verticesCropToAABB:badAABB', ...
        'AABB must be wider and taller than zero, but it is %g by %g.', boxSize(1), boxSize(2));
end

% The box and the vertices as the user gave them, for the plots
givenWalls = fcn_MapGen_AABBConvertToWalls(AABB, -1);
givenVertices = vertices;
givenInteriorPoint = interiorPoint;

% Make sure vertices are not looped around or have any repeats
vertices = unique(vertices,'rows','stable');

% From here on, everything is in fractions of the box: 0 is the left or
% bottom wall, 1 the right or top wall. So a tolerance means the same for a
% box of any size and place. The result is turned back at the end.
vertices      = (vertices-boxCorner)./boxSize;
interiorPoint = (interiorPoint-boxCorner)./boxSize;
AABB = [0 0 1 1];

% Convert axis-aligned bounding box to wall format
walls = fcn_MapGen_AABBConvertToWalls(AABB, -1);

% Open the figure if doing debugging
if flag_do_debug
    debugFigure = figure(debug_figNum);
    clf(debugFigure);
    debugAxes = axes('Parent',debugFigure);
    hold(debugAxes,'on');

    % Set the axis
    axis(debugAxes,[-0.5 1.5 -0.5 1.5]); % the box is from 0 to 1 here

    % Plot the original vertices as quiver
    % (This figure is in fractions of the box)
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
    fcn_INTERNAL_nudgeInteriorPointInward(interiorPoint);

if flag_do_debug
    % Plot the new interior point
    plot(debugAxes,interiorPoint(:,1),interiorPoint(:,2),'ro');

end

% Sometimes the polytopes intersect the box boundaries. We can artificially
% add these border crossings as extra points so that we can project the
% polytope correctly back onto walls (in a later step).
[all_points, flag_was_intersection, sharedPoints] = ...
    fcn_INTERNAL_findAllPoints(vertices, walls);

% Does the polytope reach into the box at all? If all shared points are on
% one line, it only touches the box
if isempty(sharedPoints) || isempty(fcn_MapGen_polytopeRemoveColinearVertices(sharedPoints, -1))
    error('MapGen:verticesCropToAABB:noOverlap', ...
        'The polytope and the AABB do not overlap, so nothing is left after the crop.');
end

% The interior point must be inside the polytope. If it is not, or moving it
% into the box took it out, use the middle of the points that the polytope
% and the box share: for a convex polytope, that is always inside both.
if ~fcn_INTERNAL_isStrictlyInside(interiorPoint, vertices)
    interiorPoint = mean(sharedPoints,1);
    if ~fcn_INTERNAL_isStrictlyInside(interiorPoint, vertices)
        error('MapGen:verticesCropToAABB:badInteriorPoint', ...
            'interiorPoint must be inside the polytope, and the polytope must reach into the AABB.');
    end
end

if flag_do_debug
    % Plot the all_points locations
    plot(debugAxes,all_points(:,1),all_points(:,2),'r.-','MarkerSize',30);
end

% Check for the enclosing case where the polytope goes completely around
% the bounding box (e.g. bounding box is INSIDE the polytope!?!). In this
% case, there will be no projection, and so we should just exit.
flag_vertices_outside = ((vertices(:,1)>=AABB(1,3)) + ...
    (vertices(:,1)<=AABB(1,1))).*((vertices(:,2)>=AABB(1,4)) + ...
    (vertices(:,2)<=AABB(1,2)));
if all(flag_vertices_outside) && (flag_was_intersection==0)
    croppedVertices = walls;
else

    % From the interior point, project all_points back onto the wall to create
    % a polytope limited by the bounding box.
    [projected_points_raw] = ...
        fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
        interiorPoint,...
        all_points,...
        walls(1:end-1,:),...
        walls(2:end,:), -1);

    % Remove repeat points
    projected_points = unique(projected_points_raw,'rows','stable');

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
        error('MapGen:verticesCropToAABB:noOverlap', ...
            'The polytope only touches the AABB, so nothing is left after the crop.');
    end

end % Ends if statement to check if all points are enclosed

% Back to the user's units. A corner on a wall gets exactly the wall's number
isOnLowWall  = croppedVertices<1E-12;
isOnHighWall = croppedVertices>1-1E-12;
croppedVertices = croppedVertices.*boxSize + boxCorner;
lowWalls  = repmat(box(1:2),size(croppedVertices,1),1);
highWalls = repmat(box(3:4),size(croppedVertices,1),1);
croppedVertices(isOnLowWall)  = lowWalls(isOnLowWall);
croppedVertices(isOnHighWall) = highWalls(isOnHighWall);
if flagIsSingle
    croppedVertices = single(croppedVertices);
end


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
    plot(axesHandle,givenInteriorPoint(:,1),givenInteriorPoint(:,2),'g.','MarkerSize', 30, 'DisplayName','Input: interiorPoint');

    % Plot the original vertices
    plot(axesHandle,...
        [givenVertices(:,1); givenVertices(1,1)],...
        [givenVertices(:,2); givenVertices(1,2)],...
        '.-', 'LineWidth',5, 'DisplayName','Input: vertices');

    % Plot the AABB
    plot(axesHandle,givenWalls(:,1),givenWalls(:,2),'k.-','LineWidth',3,'DisplayName','Input: AABB');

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
function [all_points, flag_was_intersection, sharedPoints] = fcn_INTERNAL_findAllPoints(vertices,walls)
% Finds all vertices where the polytope intersects the walls, as well as
% any wall start locations that are within the polytope. sharedPoints are
% the points that both the polytope and the box contain: the crossings, the
% corners of the box in the polytope, and the vertices in the box. (The box
% is from 0 to 1 here)

% Fill in blank all_points as starter
all_points = [];
sharedPoints = vertices(all(vertices>=0 & vertices<=1,2),:);

% Check if any of the corners, e.g. where the walls start, are inside the
% polytope. If so, need to add these.
test_points = walls(1:4,:);
in_polytope = inpolygon(test_points(:,1),test_points(:,2),vertices(:,1),vertices(:,2));
if any(in_polytope)
    all_points = [all_points; test_points(in_polytope,:)];
    sharedPoints = [sharedPoints; test_points(in_polytope,:)];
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
        sharedPoints = [sharedPoints; location]; %#ok<AGROW>
        flag_was_intersection = 1;
    end

end
% Save last poing
all_points = [all_points; end_vertices(ith_point,:)]; 

% Get rid of duplicates (occurs when two points are both on edges)
all_points = unique(all_points,'rows','stable');

end % Ends fcn_INTERNAL_findAllPoints

%% fcn_INTERNAL_nudgeInteriorPointInward
function interiorPoint = fcn_INTERNAL_nudgeInteriorPointInward(interiorPoint)
% If the interior point is on the edge of the box, or even outside, this
% nudges the interior point to the true interior: just inside the wall that
% it is on or beyond. (The box is from 0 to 1 here)
nudge = 1e-8;
interiorPoint(interiorPoint<=0) = nudge;
interiorPoint(interiorPoint>=1) = 1 - nudge;
end % Ends fcn_INTERNAL_nudgeInteriorPointInward

%% fcn_INTERNAL_isStrictlyInside
function flagIsInside = fcn_INTERNAL_isStrictlyInside(point,vertices)
% Is the point inside the polytope, and not on its edge?
[isIn,isOn] = inpolygon(point(1),point(2),vertices(:,1),vertices(:,2));
flagIsInside = isIn && ~isOn;
end % Ends fcn_INTERNAL_isStrictlyInside



