function [polytopes, polytopeVertices] = fcn_MapGen_generatePolysFromTiling(seedPoints, V, C, AABB, stretch, flag_removeEdgePolytopes, figNum, options)
% fcn_MapGen_generatePolysFromTiling
% creates polytopes given seed points, V and C matrices from Voronoi
% tiling, and stretch matrix
%
% FORMAT:
%
%    [polytopes, polytopeVertices] = ...
%        fcn_MapGen_generatePolysFromTiling(...
%        seedPoints, V, C, AABB, stretch, ...
%        (FlagRemoveEdgePolytopes=flag_removeEdgePolytopes), ...
%        (FigNum=figNum))
%
%    The older form, with the optional inputs by position
%    (flag_removeEdgePolytopes, figNum), still works. It is kept for
%    existing code, and will be removed some day.
%
% INPUTS:
%
%     seedPoints: the list of seed points in [x y] format, where x and y
%     are columns
%
%     V: the V matrix resulting from Voronoi calculations
%
%     C: the C matrix resulting from Voronoi calculations
%
%     AABB: the axis-aligned bounding box, in format of
%     [xmin ymin xmax ymax], wherein the resulting polytopes must be
%     bounded.
%
%     stretch: the factor to stretch the polytopes after they are
%     calculated, in format of [xmagnification ymagnification]
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FlagRemoveEdgePolytopes: if 0 (default), the polytopes on the edges
%     of the AABB are trimmed to create new polytopes so that the bounding
%     box is completely filled. This usually causes the number of generated
%     polytopes to be equal to or greater than the number of seed points.
%     The additional polytopes are for those created to fill the corners.
%     If set to 1, any polytope crossing over the edge of the bounding box
%     is removed and the result is, typically, that the number of generated
%     polytopes is less, sometimes significantly so, than the number of
%     seed points.
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     polytopes: the resulting polytopes after converting to polytope form.
%     A seed point outside the AABB whose cell does not reach into the AABB
%     gives no polytope.
%
%     polytopeVertices: an Mx3 list of the corners of the cells before they
%     are cropped to the AABB, in [cellNumber x y] format. Unused rows are
%     NaN.
%
% DEPENDENCIES:
%
%     fcn_MapGen_polytopeFillEmptyPoly
%     fcn_MapGen_AABBisWithin
%     fcn_MapGen_verticesCropCellToAABB
%     fcn_MapGen_polytopesFillFieldsFromVertices
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_generatePolysFromTiling
% for a full test suite.
%
% This function was written on 2021_07_02 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2021_07_02 by Sean Brennan, sbrennan@psu.edu
% - first write of function
% 
% 2021_07_30 by Sean Brennan, sbrennan@psu.edu
% - fixed errors due to corners being omitted
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% - fixed call to fcn_MapGen_polytopesFillFieldsFromVertices
% 
% 2025_07_07 by Sean Brennan, sbrennan@psu.edu
% - added flag_removeEdgePolytopes option to be compatible with Bounded
%    Astar library usage of old codes
% 
% 2025_07_07 by Sean Brennan, sbrennan@psu.edu
% - updated header debugging and input area to fix global flags,
%    streamline plotting and make debugging/editing easier in future
% 
% 2025_07_10 by Sean Brennan, sbrennan@psu.edu
% - changed fcn_MapGen_findIntersectionOfSegments to use
%   % fcn_Path_findSensorHitOnWall instead, as the Path function is better
%   % tested/debugged and regularly updated
% - updated some variable naming
% - clean-up of comments
% 
% 2025_07_10 by Sean Brennan, sbrennan@psu.edu
% - updated header debugging and input area to fix global flags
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
% - Fixed bug where some sets of seed points stopped with an error, or
%   % left part of the box empty: cells that reach outside the box are now
%   % cropped by fcn_MapGen_verticesCropCellToAABB (B012)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - Checks its inputs with MATLAB's own functions, not with DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    seedPoints
    V
    C
    AABB
    stretch
    flag_removeEdgePolytopes = []           % OLD positional 6th input, kept for existing callers
    figNum = []                             % OLD positional 7th input
    options.FlagRemoveEdgePolytopes = []    % 1 to leave out polytopes that cross the box; [] or 0 to crop them
    options.FigNum = []                     % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.
if isempty(flag_removeEdgePolytopes)
    flag_removeEdgePolytopes = options.FlagRemoveEdgePolytopes;
elseif ~isempty(options.FlagRemoveEdgePolytopes)
    error('MapGen:generatePolysFromTiling:bothForms', ...
        'The flag was given twice, by position and as FlagRemoveEdgePolytopes=... Give it once, as FlagRemoveEdgePolytopes=...');
end
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:generatePolysFromTiling:bothForms', ...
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

        % Check the seedPoints input, make sure it is 2 columns
        if ~isnumeric(seedPoints) || ~ismatrix(seedPoints) || isempty(seedPoints) || size(seedPoints,2)~=2 || any(isnan(seedPoints),'all')
            error('MapGen:generatePolysFromTiling:badSeedPoints', ...
                'seedPoints must be 1 or more rows of 2 numbers, [x y], with no NaN.');
        end

        % Check the stretch input, make sure it is 2 columns, 1 row
        if ~isnumeric(stretch) || ~isequal(size(stretch),[1 2]) || any(isnan(stretch))
            error('MapGen:generatePolysFromTiling:badStretch', ...
                'stretch must be 1 row of 2 numbers, [xmagnification ymagnification], with no NaN.');
        end

    end
end

% Does user want to specify the flag_removeEdgePolytopes input?
if isempty(flag_removeEdgePolytopes)
    flag_removeEdgePolytopes = 0; % Default is to NOT remove the edges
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

%% Initiate data structures
num_poly = size(seedPoints,1);
polytopes(num_poly) = fcn_MapGen_polytopeFillEmptyPoly((-1));

Npolys = length(polytopes);
Nvertices_per_poly = max(20, max(cellfun(@numel,C))+1); % Room for the largest cell, closed
Nvertices_per_map = Npolys*Nvertices_per_poly;
polytopeVertices = nan(Nvertices_per_map,3);
% all_neighbors = nan(Nvertices_per_map,1);

%% Loop through the polytopes, filling verticies and neighbors matrix
for ith_poly = 1:Npolys

    %     if ith_poly==50
    %         disp('Stop here');
    %     end

    vertices_open = V(C{ith_poly},:);

    % Remove ill-conditioned points by setting the ones really, really far
    % away to infinity
    scale = max(AABB,[],'all') - min(AABB,[],'all');
    center = [AABB(1)+AABB(3), AABB(2)+AABB(4)]/2;
    distances_from_center = sum((vertices_open-center).^2,2).^0.5;
    near_infinite = (distances_from_center/scale)>1E5;
    if any(near_infinite)
        vertices_open(near_infinite,:) = inf;
        % Remove repeated infinities
        vertices_open = unique(vertices_open,'rows','stable');
    end

    % Append results to close off the vector loop
    vertices = [vertices_open; vertices_open(1,:)]; % Close off the vertices

    Nvertices = length(vertices(:,1));
    if Nvertices>Nvertices_per_poly
        error('Need to resize the number of allowable vertices');
    else
        row_offset = (ith_poly-1)*Nvertices_per_poly;
        polytopeVertices(row_offset+1:row_offset+Nvertices,1) = ith_poly;
        polytopeVertices(row_offset+1:row_offset+Nvertices,2:3) = vertices;
    end
end

%% Crop the cells to the box
keepPolytope = true(num_poly,1); % which cells to keep
for ith_poly = 1:num_poly % pull each cell from the voronoi diagram
    % Grab this cell's corners
    vertices = polytopeVertices(polytopeVertices(:,1)==ith_poly,2:3);

    % Are any corners outside the AABB, or at infinity?
    if all(fcn_MapGen_AABBisWithin(AABB,vertices,-1)==1)
        cropped_vertices = vertices;
    elseif 1==flag_removeEdgePolytopes
        % don't keep polytopes with any vertices outside the bounding box
        cropped_vertices = [];
    else
        cropped_vertices = fcn_MapGen_verticesCropCellToAABB(seedPoints, ith_poly, AABB, FigNum=-1);
    end

    if isempty(cropped_vertices)
        keepPolytope(ith_poly) = false;
    else
        % make sure the corners are listed counter-clockwise
        vec1 = [cropped_vertices(2,:)-cropped_vertices(1,:),0]; % vector leading into point
        vec2 = [cropped_vertices(3,:)-cropped_vertices(2,:),0]; % vector leading out of point
        xing = cross(vec1,vec2); % cross product of two vectors
        if sign(xing(3)) == -1 % points ordered in wrong direction
            cropped_vertices = flipud(cropped_vertices);
        end

        % enter info into polytope structure
        polytopes(ith_poly).vertices = cropped_vertices;
    end
end

% remove the polytopes that are not kept
polytopes = polytopes(keepPolytope);

% Apply the stretch
num_poly = length(polytopes);
for ith_poly = 1:num_poly % pull each cell from the voronoi diagram
    polytopes(ith_poly).vertices  = polytopes(ith_poly).vertices.*stretch;
end % Ends for loop for stretch

% Fill in all the other fields
is_nonconvex = 1;
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), (-1));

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

    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes('Parent',figHandle);
    hold(axesHandle,'on');
    scale = max(AABB,[],'all') - min(AABB,[],'all');
    new_axis = [AABB(1)-scale/2 AABB(3)+scale/2 AABB(2)-scale/2 AABB(4)+scale/2];
    axis(axesHandle,new_axis);

    % plot the polytopes
    % fcn_MapGen_OLD_plotPolytopes(polytopes,figNum,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat),(fillFormat),(figNum)); %#ok<NASGU>


    % plot all vertices
    plot(axesHandle,polytopeVertices(:,2),polytopeVertices(:,3),'c','Linewidth',1);

    % plot the seed points in red
    plot(axesHandle,seedPoints(:,1),seedPoints(:,2),'r.','Markersize',10);

    % plot the means in black
    temp = zeros(length(polytopes),2);
    for ith_poly = 1:length(polytopes)
        temp(ith_poly,:) = polytopes(ith_poly).mean;
    end
    plot(axesHandle,temp(:,1),temp(:,2),'ko','Markersize',3);

    % number the polytopes at seed points
    for ith_poly = 1:length(polytopes)
        text_location = seedPoints(ith_poly,:);
        text(axesHandle,text_location(1,1),text_location(1,2),sprintf('%.0d',ith_poly));
    end


    % plot the connections between the polytope neighbors
    if 1==0
        % Clean up and sort the vertices so that we can associate neighbors
        polytopeVertices_no_nan = polytopeVertices(~isnan(polytopeVertices(:,1)),:);
        sorted_polytopeVertices = sortrows(polytopeVertices_no_nan,[2 3]);

        % Remove repeats
        sorted_polytopeVertices = unique(sorted_polytopeVertices,'rows','stable');

        % Remove infinities
        sorted_polytopeVertices = sorted_polytopeVertices(~isinf(sorted_polytopeVertices(:,2)));

        Nrealvertices = floor(length(sorted_polytopeVertices(:,1))/3);
        data = zeros(Nrealvertices*6,2);
        for ith_poly = 1:Nrealvertices
            row_offset = (ith_poly-1)*3;
            neighbors = sorted_polytopeVertices(row_offset+1:row_offset+3,1);

            for jth_neighbor = 2:length(neighbors)
                neigh_offset = (ith_poly-1)*6 + ((jth_neighbor-2)*3);
                data(neigh_offset+1:neigh_offset+3,:) = [seedPoints(neighbors(1),:); seedPoints(neighbors(jth_neighbor),:); nan nan];
            end
        end
        plot(axesHandle,data(:,1),data(:,2),'-','Linewidth',0.5);
    end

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

