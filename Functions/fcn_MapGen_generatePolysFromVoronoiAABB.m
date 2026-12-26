function [polytopes, polytopeVertices, keptSeedPoints] = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, V, C, AABB, stretch, figNum, options)
% fcn_MapGen_generatePolysFromVoronoiAABB
% creates polytopes given seed points, V and C matrices from Voronoi
% tiling, and stretch matrix
%
% FORMAT:
%
%    [polytopes, polytopeVertices, keptSeedPoints] = ...
%        fcn_MapGen_generatePolysFromVoronoiAABB(...
%        seedPoints, V, C, AABB, stretch, ...
%        (FlagRemoveEdgePolytopes=flag), (FigNum=figNum))
%
%    The older form, with the figure number by position, still works. It is
%    kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     seedPoints: an Nx2 list of seed points in [x y] format, where x and y
%     are columns
%
%     V, C: the corners and the cells of the Voronoi diagram, from
%     [V,C] = voronoin(seedPoints). MATLAB's voronoin stops with an error
%     for 1 or 2 seed points, and for seed points that are all in one line.
%     For these give V = [] and C = {}: their cells are found from the
%     seed points alone, as they also are for coordinates that are too large
%     for voronoin. A repeated seed point counts once.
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
%     FlagRemoveEdgePolytopes: 0 (default) crops the polytopes that cross
%     the edge of the AABB, so that the map fills it. 1 leaves them out.
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     polytopes: an array, N long, with each entry as a polytope. A seed
%     point outside the AABB whose cell does not reach into the AABB gives
%     no polytope, so the array is then shorter than N.
%
%     polytopeVertices: an Mx3 list of the corners of the cells before they
%     are cropped to the AABB, in [cellNumber x y] format. Unused rows are
%     NaN.
%
%     keptSeedPoints: the seed point of each polytope, one row for each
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
% See the script: script_test_fcn_MapGen_generatePolysFromVoronoiAABB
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
% 2023_03_13 by Sean Brennan, sbrennan@psu.edu
% - converted over to narginchk
% - converted over to Debug input checking (via fcn_DebugTools_checkInputsToFunctions)
% - fixed error with empty figure number inputs
% 
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_15 by Sean Brennan, sbrennan@psu.edu
% - cleaned variable naming to remove underscores
% - turned on fast mode for subfunctions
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
% - Fixed bug where many sets of seed points stopped with an error, or
%   % left part of the box empty: cells that reach outside the box are now
%   % cropped by fcn_MapGen_verticesCropCellToAABB (B012)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - Checks its inputs with MATLAB's own functions, not with DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Works for 1 or 2 seed points, and for seed points in one line, which
%   % have no V and C: give [] and {} for them (B032)
% - Works for repeated seed points: each place counts once
% - Works for coordinates that are large for the size of the box, such as
%   % UTM meters (B049)
% - The plot is stretched as the polytopes are, numbers each polytope at
%   % its own seed point, and fits boxes that are far from the origin
% - Removed plotting code that was switched off and did not work
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - New option FlagRemoveEdgePolytopes, and output keptSeedPoints:
%   % fcn_MapGen_generatePolysFromTiling, which had a copy of this code, now
%   % calls this function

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
    figNum = []            % OLD positional 6th input, kept for existing callers
    options.FlagRemoveEdgePolytopes = []    % 1 to leave out polytopes that cross the box; [] or 0 to crop them
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:generatePolysFromVoronoiAABB:bothForms', ...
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
            error('MapGen:generatePolysFromVoronoiAABB:badSeedPoints', ...
                'seedPoints must be 1 or more rows of 2 numbers, [x y], with no NaN.');
        end

        % Check the stretch input, make sure it is 2 columns, 1 row
        if ~isnumeric(stretch) || ~isequal(size(stretch),[1 2]) || any(isnan(stretch))
            error('MapGen:generatePolysFromVoronoiAABB:badStretch', ...
                'stretch must be 1 row of 2 numbers, [xmagnification ymagnification], with no NaN.');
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


% A repeated seed point counts once. V and C do not fit the points then
uniqueSeedPoints = unique(seedPoints,'rows','stable');
if size(uniqueSeedPoints,1)<size(seedPoints,1)
    seedPoints = uniqueSeedPoints;
    C = {};
end

% If the coordinates are large for the size of the box, such as UTM meters
% for a small map, rounding makes the corners that voronoin gives wrong
boxSize = [AABB(3)-AABB(1), AABB(4)-AABB(2)];
if max(abs([seedPoints(:); AABB(:)]))>1E3*min(abs(boxSize))
    C = {};
end

% No Voronoi cells that can be used? Then find each one from the seed
% points, inside a box that is larger by one box size on every side. These
% steps are done near the origin, where rounding is smallest
if isempty(C)
    V = [Inf Inf]; % for a cell that has no part in the larger box
    C = cell(size(seedPoints,1),1);
    for ith_poly = 1:size(seedPoints,1)
        cellVertices = fcn_MapGen_verticesCropCellToAABB(seedPoints-AABB(1:2), ith_poly, [-boxSize 2*boxSize], FigNum=-1);
        if isempty(cellVertices)
            C{ith_poly} = 1;
        else
            Ncorners = size(cellVertices,1)-1;
            C{ith_poly} = size(V,1)+(1:Ncorners);
            V = [V; cellVertices(1:Ncorners,:)+AABB(1:2)]; %#ok<AGROW>
        end
    end
end

%% Initiate data structures
num_poly = size(seedPoints,1);
polytopes(num_poly)  = fcn_MapGen_polytopeFillEmptyPoly((-1));

Npolys = length(polytopes);
Nvertices_per_poly = max(20, max(cellfun(@numel,C))+2); % Room for the largest cell, closed, and a row of NaN after it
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
    scale = max(AABB(3)-AABB(1), AABB(4)-AABB(2));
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
keepPolytope = true(num_poly,1); % which cells have a part inside the box
for poly = 1:num_poly % pull each cell from the voronoi diagram
    % Grab this cell's corners
    vertices = polytopeVertices(polytopeVertices(:,1)==poly,2:3);

    % Are any corners outside the AABB, or at infinity? If so, must crop
    isInside = all(fcn_MapGen_AABBisWithin(AABB,vertices,-1)==1);
    if ~isInside && isequal(options.FlagRemoveEdgePolytopes,1)
        cropped_vertices = []; % the user does not want this one
    elseif ~isInside
        cropped_vertices = fcn_MapGen_verticesCropCellToAABB(seedPoints, poly, AABB, FigNum=-1);

        % Far from the origin, rounding can put two corners at one place:
        % keep one
        sideLengths = sqrt(sum(diff(cropped_vertices).^2,2));
        if any(sideLengths<=4*eps(max(abs(AABB))))
            cropped_vertices = cropped_vertices(sideLengths>4*eps(max(abs(AABB))),:);
            cropped_vertices = [cropped_vertices; cropped_vertices(1,:)]; %#ok<AGROW>
        end
    else
        cropped_vertices = vertices;
    end

    if isempty(cropped_vertices)
        keepPolytope(poly) = false; % no part of this cell is inside the box
    else
        % make sure the corners are listed counter-clockwise
        vec1 = [cropped_vertices(2,:)-cropped_vertices(1,:),0]; % vector leading into point
        vec2 = [cropped_vertices(3,:)-cropped_vertices(2,:),0]; % vector leading out of point
        xing = cross(vec1,vec2); % cross product of two vectors
        if sign(xing(3)) == -1 % points ordered in wrong direction
            cropped_vertices = flipud(cropped_vertices);
        end

        % enter info into polytope structure
        polytopes(poly).vertices = cropped_vertices;
    end
end

% remove the empty polytopes
polytopes = polytopes(keepPolytope);
keptSeedPoints = seedPoints(keepPolytope,:); % the seed point of each polytope that is left

% Apply the stretch
num_poly = length(polytopes);
for poly = 1:num_poly % pull each cell from the voronoi diagram
    polytopes(poly).vertices  = polytopes(poly).vertices.*stretch;
end % Ends for loop for stretch

% Fill in all the other fields
isNonconvex = 1; % V and C from elsewhere may hold cells with an inward corner
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, isNonconvex, -1);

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

    % plot the polytopes    
    % fcn_MapGen_OLD_plotPolytopes(polytopes,figNum,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat),(fillFormat),(figNum)); %#ok<NASGU>

    % plot all vertices
    plot(axesHandle,polytopeVertices(:,2)*stretch(1),polytopeVertices(:,3)*stretch(2),'.-', 'Color',0.8*[1 1 1],'Linewidth',1, 'MarkerSize',20, 'DisplayName','vertices');

    % plot the seed points in red
    plot(axesHandle,seedPoints(:,1)*stretch(1),seedPoints(:,2)*stretch(2),'r.','Markersize',10, 'DisplayName', 'seedPoints');

    % plot the means in black
    temp = zeros(length(polytopes),2);
    for ith_poly = 1:length(polytopes)
        temp(ith_poly,:) = polytopes(ith_poly).mean;
    end
    plot(axesHandle,temp(:,1),temp(:,2),'ko','Markersize',3,'DisplayName', 'polytope means');

    legend(axesHandle,'Interpreter','none','location','best');

    % number the polytopes at seed points?
    if 1==flag_do_debug
        for ith_poly = 1:length(polytopes)
            text_location = keptSeedPoints(ith_poly,:).*stretch;
            text(axesHandle,text_location(1,1),text_location(1,2),sprintf('%.0d',ith_poly));
        end
    end

    %     % number the polytopes at means
    %     for ith_poly = 1:length(polytopes)
    %         text_location = polytopes(ith_poly).mean;
    %         text(text_location(1,1),text_location(1,2),sprintf('%.0d',ith_poly));
    %     end

    % Show the box with some room around it. This comes last, since
    % fcn_MapGen_plotPolytopes sets limits of its own
    xOfBox = sort(AABB([1 3])*stretch(1)); % the box, stretched as the map is
    yOfBox = sort(AABB([2 4])*stretch(2));
    scale = max(diff(xOfBox),diff(yOfBox));
    new_axis = [xOfBox(1)-scale/2 xOfBox(2)+scale/2 yOfBox(1)-scale/2 yOfBox(2)+scale/2];
    axis(axesHandle,new_axis);

end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends the function




% Fill in neighbors - Note: this is SLOW. A much better way to do this
% would be to sort the all-verticies by the point values, then cluster
% the polytope indices together.

%         if jth_neighbor~=ith_poly % Make sure not checking self
%             vertices_neighbors = V(C{jth_neighbor},:); % Grab verticies
%             vertices_neighbors = vertices_neighbors(~isinf(vertices_neighbors(:,1)),:);
%             if any(ismember(vertices_open,vertices_neighbors)) % Any shared?
%                 neighbors_vector = all_neighbors(row_offset+1:row_offset+Nvertices_per_poly,:);
%                 if ~any(ismember(neighbors_vector,jth_neighbor))
%                     next_index = find(isnan(neighbors_vector),1,'first');
%                     if ~isempty(next_index)
%                         neighbors_vector(next_index) = jth_neighbor;
%                         all_neighbors(row_offset+1:row_offset+Nvertices_per_poly,:) = ...
%                             neighbors_vector;
%                     else
%                         error('Need to make neighbors bigger');
%                     end
%                 end
%             end
%         end
% end % Ends loop through neighbors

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

