function [polytopes, allVertices] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, AABB, stretch, figNum, options)
% fcn_MapGen_generatePolysFromVoronoiAABBWithTiling
% creates polytopes given seed points, V and C matrices from Voronoi
% tiling, and stretch matrix. This function is very similar to:
% fcn_MapGen_generatePolysFromVoronoiAABB except that it tiles the points
% such that the resulting polytope map is itself completely tile-symmetric,
% e.g. it also tiles correctly with itself. This avoids particular edge
% issues that occur when using fcn_MapGen_generatePolysFromVoronoiAABB.
%
% FORMAT:
%
%    [polytopes, allVertices] = ...
%        fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(...
%        seedPoints, AABB, stretch, (FigNum=figNum))
%
%    The older form, with the figure number by position, still works. It is
%    kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     seedPoints: the list of seed points in [x y] format, where x and y
%     are columns. Points that fall on each other when the map is tiled
%     count once.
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
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     polytopes: the resulting polytopes after converting to polytope form.
%     The extra field seed_point holds the [x y] of each one's seed point.
%
%     allVertices: a Mx3 array with M>N where N is number of polytopes
%     containing NaN values separating rows of real data. Each column
%     consists of [polyID vertexX vertexY] data, when not nan values. These
%     are the vertices before the stretch.
%
% DEPENDENCIES:
%
%     fcn_MapGen_verticesTiling
%     fcn_MapGen_verticesCropCellToAABB
%     fcn_MapGen_polytopeFillEmptyPoly
%     fcn_MapGen_polytopesFillFieldsFromVertices
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_generatePolysFromVoronoiAABBWithTiling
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
% - fixed docstrings to correct argument listing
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
% - Options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - Checks its inputs with MATLAB's own functions, not with DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
% - In debug mode, all polytopes are drawn in the debug figure (two of the
%   % plot calls named the other figure)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Works for a single seed point (B032), for cells with more than 19
%   % corners, for seed points spread wider than the box, and for repeated
%   % seed points
% - Works for coordinates that are large for the size of the box, such as
%   % UTM meters, and for very long boxes. These gave an error, wrong corners,
%   % or corners at infinity (B049)
% - The field seed_point holds [x y], stretched as the polytope is. It held
%   % only x
% - The plot is stretched as the polytopes are, and fits boxes that are far
%   % from the origin
% - Removed plotting code that was switched off and did not work: part of
%   % it called fcn_MapGen_polytopesShrinkFromEdges, which is gone. The demo
%   % script_demo_MapGen_tileMap shows the steps instead (B041)

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    seedPoints
    AABB
    stretch
    figNum = []            % OLD positional 4th input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:generatePolysFromVoronoiAABBWithTiling:bothForms', ...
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
        if ~isnumeric(seedPoints) || ~ismatrix(seedPoints) || isempty(seedPoints) || size(seedPoints,2)~=2 || ~all(isfinite(seedPoints),'all')
            error('MapGen:generatePolysFromVoronoiAABBWithTiling:badSeedPoints', ...
                'seedPoints must be 1 or more rows of 2 finite numbers, [x y].');
        end

        % Check the AABB input, make sure it is 4 columns, 1 row
        if ~isnumeric(AABB) || ~isequal(size(AABB),[1 4]) || ~all(isfinite(AABB)) || AABB(1)==AABB(3) || AABB(2)==AABB(4)
            error('MapGen:generatePolysFromVoronoiAABBWithTiling:badAABB', ...
                'AABB must be 1 row of 4 finite numbers, [xmin ymin xmax ymax], with a width and a height.');
        end

        % Check the stretch input, make sure it is 2 columns, 1 row
        if ~isnumeric(stretch) || ~isequal(size(stretch),[1 2]) || any(isnan(stretch))
            error('MapGen:generatePolysFromVoronoiAABBWithTiling:badStretch', ...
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

boxSize = [AABB(3)-AABB(1), AABB(4)-AABB(2)];
if max(abs(boxSize))>1E5*min(abs(boxSize))
    error('MapGen:generatePolysFromVoronoiAABBWithTiling:boxTooLong', ...
        'The box is more than 100000 times longer than it is wide: its cells cannot be calculated.');
end

% Seed points at the same place in the tiled map share one cell, so only the
% first of them is used. Points on opposite walls of the box are such points.
placeInBox = (seedPoints-AABB(1:2))./boxSize;
[~,firstOfEach] = unique(mod(round(placeInBox*1E9),1E9),'rows','stable');
seedPoints = seedPoints(firstOfEach,:);

% Seed points that are spread wider than the box are first moved by whole
% boxes, until they are less than one box apart. Their cells are the same,
% and are moved back below
lowestSeed = min(seedPoints,[],1);
movedBy = zeros(size(seedPoints));
if any(max(seedPoints,[],1)-lowestSeed>abs(boxSize))
    movedBy = floor((seedPoints-lowestSeed)./abs(boxSize)).*abs(boxSize);
end

% Put one copy of the points in a perimeter around the points, tiled by
% the AABB
tile_depth = 1;
Nseedpoints = size(seedPoints,1);
[tiled_original_seedPoints] = fcn_MapGen_verticesTiling(seedPoints-movedBy,tile_depth,AABB, -1);

% Choose the seed points from the middle area
mid_tile_superindex = ceil((2*tile_depth+1)^2/2);
mid_tile_range = ((Nseedpoints*(mid_tile_superindex-1)+1):Nseedpoints*mid_tile_superindex)';
seedPoints_to_use = tiled_original_seedPoints(mid_tile_range,:);

% Calculate the corners of the cells of these seed points
cellCorners = fcn_INTERNAL_findCellCorners(seedPoints_to_use, tiled_original_seedPoints, mid_tile_range, tile_depth, boxSize);

%% for each of the seed points, save the polytope for it
% Start by initializing the data structure
num_poly = size(seedPoints_to_use,1);
polytopes(num_poly) = fcn_MapGen_polytopeFillEmptyPoly((-1));
Npolys = length(polytopes);
Nvertices_per_poly = max(20, max(cellfun(@(corners) size(corners,1),cellCorners))+2); % Room for the largest cell, closed, and a row of NaN after it
Nvertices_per_map = Npolys*Nvertices_per_poly;
allVertices = nan(Nvertices_per_map,3);
% all_neighbors = nan(Nvertices_per_map,1);


%% Loop through the polytopes, filling seed point, verticies
% (and neighbors matrix?)

% Prep a plot?
if flag_do_debug
    fig_debug = 12345;
    figDebugHandle = figure(fig_debug);
    clf(figDebugHandle);
    axesDebugHandle = axes('Parent',figDebugHandle);
    hold(axesDebugHandle,'on');

    scale = 3*max(AABB(3)-AABB(1), AABB(4)-AABB(2));
    new_axis = [AABB(1)-scale/2 AABB(3)+scale/2 AABB(2)-scale/2 AABB(4)+scale/2];
    axis(axesDebugHandle,new_axis);
end

% Start the loop
for ith_poly = 1:Nseedpoints
    % Fill in seed_point
    polytopes(ith_poly).seed_point = seedPoints(ith_poly,:);


    %     if ith_poly==50
    %         disp('Stop here');
    %     end

    vertices_open = cellCorners{ith_poly} + movedBy(ith_poly,:);

    % Far from the origin, rounding can put two corners at one place: keep one
    distanceToNext = sqrt(sum((vertices_open([2:end 1],:)-vertices_open).^2,2));
    vertices_open = vertices_open(distanceToNext>4*eps(max(abs(vertices_open),[],'all')),:);

    % Append results to close off the vector loop
    vertices = [vertices_open; vertices_open(1,:)]; % Close off the vertices

    % Save verticies to this polytope
    polytopes(ith_poly).vertices = vertices;

    % Plot the poly?
    if flag_do_debug

        % Replot the poly before this one in blue (to cover it up)
        line_width = 3;
        if ith_poly>1
            % fcn_MapGen_OLD_plotPolytopes(polytopes(ith_poly-1),fig_debug,'b-',line_width);
            plotFormat.LineWidth = line_width;
            plotFormat.MarkerSize = 10;
            plotFormat.LineStyle = '-';
            plotFormat.Color = [0 0 1];
            fillFormat = [];
            h_plot = fcn_MapGen_plotPolytopes(polytopes(ith_poly-1), (plotFormat),(fillFormat),(fig_debug)); %#ok<NASGU>
        end

        % Plot this one in red
        % fcn_MapGen_OLD_plotPolytopes(polytopes(ith_poly),fig_debug,'r-',line_width);
        plotFormat.LineWidth = line_width;
        plotFormat.MarkerSize = 10;
        plotFormat.LineStyle = '-';
        plotFormat.Color = [1 0 0];
        fillFormat = [];
        h_plot = fcn_MapGen_plotPolytopes(polytopes(ith_poly), (plotFormat),(fillFormat),(fig_debug)); %#ok<NASGU>
        title(axesDebugHandle,sprintf('Polytope: %.0d',ith_poly));

        % Is it the last poly? Plot it in blue
        if ith_poly==Npolys
            % fcn_MapGen_OLD_plotPolytopes(polytopes(ith_poly),fig_debug,'b-',line_width);
            plotFormat.LineWidth = line_width;
            plotFormat.MarkerSize = 10;
            plotFormat.LineStyle = '-';
            plotFormat.Color = [0 0 1];
            fillFormat = [];
            h_plot = fcn_MapGen_plotPolytopes(polytopes(ith_poly), (plotFormat),(fillFormat),(fig_debug)); %#ok<NASGU>

        end

        % Plot this one's seed point:
        plot(axesDebugHandle,seedPoints(ith_poly,1),seedPoints(ith_poly,2),'r.');

    end

    % Save verticies to the all_verticies array
    Nvertices = length(vertices(:,1));
    if Nvertices>Nvertices_per_poly
        error('Need to resize the number of allowable vertices');
    else
        row_offset = (ith_poly-1)*Nvertices_per_poly;
        allVertices(row_offset+1:row_offset+Nvertices,1) = ith_poly;
        allVertices(row_offset+1:row_offset+Nvertices,2:3) = vertices;
    end
end


%% Apply the stretch
num_poly = length(polytopes);
for poly = 1:num_poly % pull each cell from the voronoi diagram
    polytopes(poly).vertices   = polytopes(poly).vertices.*stretch;
    polytopes(poly).seed_point = polytopes(poly).seed_point.*stretch;
end % Ends for loop for stretch

%% Fill in all the other fields
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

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
    plot(axesHandle,allVertices(:,2)*stretch(1),allVertices(:,3)*stretch(2),'-', 'Color',0.8*[1 1 1],'Linewidth',1, 'MarkerSize',20, 'DisplayName','vertices');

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
    if 1== flag_do_plots
        for ith_poly = 1:length(polytopes)
            text_location = polytopes(ith_poly).seed_point;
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

%% fcn_INTERNAL_findCellCorners
function cellCorners = fcn_INTERNAL_findCellCorners(theseSeedPoints, tiledSeedPoints, theseIndices, tileDepth, boxSize)
% Finds the corners of the Voronoi cell of each of theseSeedPoints, in a
% cell array. Each cell fits in a box of boxSize around its seed point: any
% place farther away is closer to one of that seed point's own copies, one
% box away. So no corner can be at infinity.

% voronoin squares the coordinates. If they are large for the size of the
% box, rounding then makes its corners wrong, or it stops with an error
largestCoordinate = max(abs(tiledSeedPoints),[],'all');
if largestCoordinate<=1E3*min(abs(boxSize))
    [V,C] = voronoin(tiledSeedPoints);
    cellCorners = cellfun(@(indices) V(indices,:), C(theseIndices), 'UniformOutput', false);
    return
end

% Otherwise cut each cell out of the box around its seed point, with all
% coordinates measured from that seed point
Nseeds = size(theseSeedPoints,1);
fromFirst = theseSeedPoints-theseSeedPoints(1,:);
tiledFromFirst = fcn_MapGen_verticesTiling(fromFirst, tileDepth, [0 0 boxSize], -1);
cellCorners = cell(Nseeds,1);
for ith_seed = 1:Nseeds
    fromThis = tiledFromFirst-fromFirst(ith_seed,:);
    fromThis(theseIndices(ith_seed),:) = [0 0];
    % A box that is larger than the cell can be
    aroundThis = abs(boxSize).*[-1 -1; 1 1]*0.75;
    corners = fcn_MapGen_verticesCropCellToAABB(fromThis, theseIndices(ith_seed), [aroundThis(1,:) aroundThis(2,:)], FigNum=-1);
    cellCorners{ith_seed} = corners(1:end-1,:)+theseSeedPoints(ith_seed,:);
end
end % Ends fcn_INTERNAL_findCellCorners
