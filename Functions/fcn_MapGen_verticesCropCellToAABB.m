function cellVertices = fcn_MapGen_verticesCropCellToAABB(seedPoints, seedIndex, AABB, options)
% fcn_MapGen_verticesCropCellToAABB
% Finds the part of one seed point's Voronoi cell that is inside a box.
%
% The Voronoi cell of a seed point is every place that is closer to that
% seed point than to any other. So the function starts with the whole box,
% and for each other seed point cuts away the side of the halfway line that
% is closer to the other one. What is left is the cell inside the box. This
% needs no corner of the cell to be finite, so it also works for cells that
% run off to infinity, which is what every cell at the edge of a map does.
%
% FORMAT:
%
%       cellVertices = fcn_MapGen_verticesCropCellToAABB(seedPoints, ...
%           seedIndex, AABB, (FigNum=figNum))
%
% INPUTS:
%
%      seedPoints: an Nx2 list of seed points in [x y] format. They may be
%      inside or outside the box. If a seed point is in the list twice, both
%      have the same cell.
%
%      seedIndex: which seed point's cell to find, from 1 to N.
%
%      AABB: the axis-aligned bounding box, in format of
%      [xmin ymin xmax ymax]
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the results in. Default is [] (no
%      figure). If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      cellVertices: an Mx2 list of the corners in [x y] format, listed
%      counter-clockwise, with the first corner repeated at the end. It is
%      empty (0x2) if no part of the cell is inside the box.
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       % Two seed points share a box: the first one's cell is the left half
%       cellVertices = fcn_MapGen_verticesCropCellToAABB([0.25 0.5; 0.75 0.5], 1, [0 0 1 1]);
%
%       See the script:
%       script_test_fcn_MapGen_verticesCropCellToAABB for a full test suite.
%
% This function was written on 2026_12_25 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code, to replace the steps that failed for cells that run off
%   % to infinity (B012)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Corners are the same if they are closer than a billionth of the shorter
%   % side of the box, not the longer one: in very long boxes, whole cells
%   % disappeared (B053)
% - Boxes far from the origin are worked out from their own corner, so that
%   % less is lost to rounding
% - Whole-number classes, such as uint8, give the right cell

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. This block only names the inputs and sets the
% option defaults. The real input checks are in the gated section below.
arguments
    seedPoints
    seedIndex
    AABB
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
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

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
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
if 0==flag_max_speed
    if flag_check_inputs
        if ~isnumeric(seedPoints) || ~ismatrix(seedPoints) || size(seedPoints,2)~=2 || isempty(seedPoints) || ~all(isfinite(seedPoints),'all')
            error('MapGen:verticesCropCellToAABB:badSeedPoints','seedPoints must be an Nx2 list of finite numbers.');
        end
        if ~isnumeric(seedIndex) || ~isscalar(seedIndex) || ~any(seedIndex==1:size(seedPoints,1))
            error('MapGen:verticesCropCellToAABB:badSeedIndex','seedIndex must be a whole number from 1 to the number of seed points.');
        end
        if ~isnumeric(AABB) || ~isequal(size(AABB),[1 4]) || ~all(isfinite(AABB)) || AABB(3)<=AABB(1) || AABB(4)<=AABB(2)
            error('MapGen:verticesCropCellToAABB:badAABB','AABB must be [xmin ymin xmax ymax], with each maximum above its minimum.');
        end
    end
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Whole-number classes cannot hold halves, or numbers below 0
if isinteger(seedPoints), seedPoints = double(seedPoints); end
if isinteger(AABB), AABB = double(AABB); end

% If the box is far from the origin for its size, measure everything from the
% lower left corner of the box: small numbers are rounded less.
boxSize = AABB(3:4)-AABB(1:2);
flagIsFarAway = max(abs(AABB)) > 1000*max(boxSize);
if flagIsFarAway
    origin = AABB(1:2);
else
    origin = [0 0];
end
seeds = seedPoints-origin;
box = AABB-[origin origin];
thisSeed = seeds(seedIndex,:);

% Corners closer together than this are the same corner. It is far smaller
% than any real cell, and larger than the rounding of the numbers, which
% matters for boxes that are extremely long, or far from the origin.
sameCornerDistance = max([1e-9*min(boxSize), 64*eps(max(abs(box))), 4*eps(max(abs(AABB)))]);

% Start with the whole box, counter-clockwise
corners = [box(1) box(2); box(3) box(2); box(3) box(4); box(1) box(4)];

% Cut with the nearest seed points first: they do most of the cutting, so
% that the far ones can be skipped
distancesToSeeds = sqrt(sum((seeds-thisSeed).^2,2));
[sortedDistances, sortedIndices] = sort(distancesToSeeds);

for ith_other = 1:length(sortedIndices)
    thisDistance = sortedDistances(ith_other);
    if thisDistance==0
        continue; % This is the seed point itself, or an exact copy of it
    end

    % The halfway line is half of thisDistance away. If every corner is
    % closer than that, this seed point and all farther ones cut nothing.
    farthestCorner = sqrt(max(sum((corners-thisSeed).^2,2)));
    if thisDistance/2 > farthestCorner
        break;
    end

    % How far each corner is past the halfway line (negative: on our side)
    otherSeed = seeds(sortedIndices(ith_other),:);
    towardOther = (otherSeed-thisSeed)/thisDistance;
    distancePast = (corners-(thisSeed+otherSeed)/2)*towardOther';

    if all(distancePast<=0)
        continue; % Nothing to cut
    end
    if all(distancePast>=0)
        corners = zeros(0,2); % The whole box part belongs to the other one
        break;
    end

    % Walk around the corners: keep those on our side, and add a new corner
    % wherever an edge crosses the halfway line
    Ncorners = size(corners,1);
    keptCorners = zeros(Ncorners+2,2);
    Nkept = 0;
    for ith_corner = 1:Ncorners
        next_corner = mod(ith_corner,Ncorners)+1;
        pastHere = distancePast(ith_corner);
        pastNext = distancePast(next_corner);
        if pastHere<=0
            Nkept = Nkept+1;
            keptCorners(Nkept,:) = corners(ith_corner,:);
        end
        if (pastHere<0 && pastNext>0) || (pastHere>0 && pastNext<0)
            fraction = pastHere/(pastHere-pastNext);
            Nkept = Nkept+1;
            keptCorners(Nkept,:) = corners(ith_corner,:) + fraction*(corners(next_corner,:)-corners(ith_corner,:));
        end
    end
    corners = keptCorners(1:Nkept,:);
end

% Merge corners that are the same but for rounding
if ~isempty(corners)
    distanceToNext = sqrt(sum((corners([2:end 1],:)-corners).^2,2));
    corners = corners(distanceToNext>sameCornerDistance,:);
end

% Fewer than 3 corners is a point or a line: nothing of the cell is inside
if size(corners,1)<3
    cellVertices = zeros(0,2);
else
    cellVertices = [corners; corners(1,:)];

    % Back to the user's coordinates. A corner on a wall gets exactly the
    % wall's number
    if flagIsFarAway
        isOnHighWall = cellVertices==box(3:4);
        cellVertices = cellVertices+origin;
        highWalls = repmat(AABB(3:4),size(cellVertices,1),1);
        cellVertices(isOnHighWall) = highWalls(isOnHighWall);
    end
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
flag_do_plots = ~isempty(options.FigNum) && ~isequal(options.FigNum,-1);
if flag_do_plots
    figHandle = figure(options.FigNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    axis(axesHandle,'equal');
    plot(axesHandle, AABB([1 3 3 1 1]), AABB([2 2 4 4 2]), 'k-', 'LineWidth',3, 'DisplayName','Input: AABB');
    plot(axesHandle, seedPoints(:,1), seedPoints(:,2), 'r.', 'MarkerSize',10, 'DisplayName','Input: seedPoints');
    plot(axesHandle, seedPoints(seedIndex,1), seedPoints(seedIndex,2), 'go', 'MarkerSize',10, 'DisplayName','Input: the chosen seed point');
    plot(axesHandle, cellVertices(:,1), cellVertices(:,2), 'b.-', 'LineWidth',2, 'MarkerSize',20, 'DisplayName','Output: cellVertices');
    legend(axesHandle, 'Interpreter','none', 'Location','best');
    xlabel(axesHandle,'X Position');
    ylabel(axesHandle,'Y Position');
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
