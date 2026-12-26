function tiledPoints = fcn_MapGen_verticesTiling(...
    inputPoints, tileDepth, AABB, figNum, options)
% fcn_MapGen_verticesTiling - creates a tiling of points. 
%
% Given an input set of Nx2 vector of points that specify a points in an
% area "X", this returns a tiling of the points by repeating them but with
% coordinate displacements along the Axis-aligned Bounding Box (AABB), a
% certain tile "depth". For example, if a region "X" is specified and a
% tiling depth of 1 is used, this returns tiling points that make a 1-unit
% boundary around X, as:
%
%                 Y Y Y
%                 Y X Y
%                 Y Y Y
%
% For a tiling depth of 2, then a boundary of 2 repetitions are done around
% the region "X" as:
%
%                 Y Y Y Y Y
%                 Y Y Y Y Y
%                 Y Y X Y Y
%                 Y Y Y Y Y
%                 Y Y Y Y Y
%
% Note: a tile depth of 0 returns simply X.
%
% The points are ordered such that the resulting matrix is Kx2, with K =
% (N*(2d+1)^2), and where d is the depth. Thus a depth of 2, which produces
% a 5x5 tiling, will produce N*25x2 matrix. The original points are in the
% middle-most portion of the matrix. Specifically, the resulting tile sets,
% S1 to SK, are organized as follows, using the depth=1 case as an example:
%
%                 S3 S6 S9
%                 S2 S5 S8
%                 S1 S4 S7
%
% Thus, S1 contains the points on rows (1..N), S2 is ((N+1)...(2N)), S3 is
% ((2N+1)...(3N)), etc.
%
% FORMAT:
%
%    [tiledPoints] = ...
%    fcn_MapGen_verticesTiling(...
%    inputPoints, tileDepth, AABB, (FigNum=figNum))
%
%    The older form, with (figNum) by position, still works. It is kept for
%    existing code, and will be removed some day.
%
% INPUTS:
%
%     inputPoints: An Nx2 vector of points to be tiled. The points do not
%     have to be within the AABB.
%
%     tileDepth: an integer specifying how "deep" the tiling should be.
%     For example, an integer of 2 specifies that the tiling should be 2
%     deep around the inputPoints.
%
%     AABB: the axis-aligned bounding box, in format of
%     [xmin ymin xmax ymax], specifying the boundaries of the repeating
%     pattern.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     tiledPoints: the resulting vertices of the tiled inputPoints. The
%     points are ordered such that the resulting matrix is (N*(2d+1)^2)x2,
%     where d is the tileDepth.
%
%
% DEPENDENCIES:
%
%     (none outside base MATLAB)
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_verticesTiling
% for a full test suite.
%
% This function was written on 2021_07_17 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)


% REVISION HISTORY:
% 
% 2023_02_23 by Sean Brennan, sbrennan@psu.edu
% - first write of function
% 
% 2023_03_13 by Sean Brennan, sbrennan@psu.edu
% - shut off debugging
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_10 by Sean Brennan
% - fixed variable names for clarity
% 
% 2025_07_17 by Sean Brennan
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
% - Checks its inputs with MATLAB's own functions, so no library is needed
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Tiles a single point too. It stopped with a size error, or, for a
%   % tileDepth of 0, returned the point twice (B025)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The middle tile is exactly the points as given, as the header says; for
%   % some boxes, their last digit was changed
% - Whole-number classes, such as uint8, no longer stop it
% - A box without limits is an error; the points became NaN
% - In the plot, the boxes are drawn a little smaller, so that all their
%   % colors show, as was meant


% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    inputPoints
    tileDepth
    AABB
    figNum = []            % OLD positional 4th input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:verticesTiling:bothForms', ...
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

        % Check the inputPoints input, make sure it is Nx2
        if ~isnumeric(inputPoints) || ~ismatrix(inputPoints) || size(inputPoints,2)~=2 || isempty(inputPoints) || any(isnan(inputPoints),'all')
            error('MapGen:verticesTiling:badInputPoints', ...
                'inputPoints must be 1 or more rows of 2 numbers, [x y], with no NaN.');
        end

        % Check the tileDepth input, make sure it is 1x1 integer
        if ~isnumeric(tileDepth) || ~isscalar(tileDepth) || ~(tileDepth>=0) || round(tileDepth)~=tileDepth
            error('MapGen:verticesTiling:badTileDepth', ...
                'tileDepth must be one whole number, 0 or more.');
        end

        % Check the AABB input, make sure it is 1x4
        if ~isnumeric(AABB) || ~isequal(size(AABB),[1 4]) || ~all(isfinite(AABB))
            error('MapGen:verticesTiling:badAABB', ...
                'AABB must be 1 row of 4 finite numbers, [xmin ymin xmax ymax].');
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
% Method: the tiling is created by calculating offsets relative to the
% center of a "super matrix". These offsets are generated by using an
% ind2sub calculation of each subset matrix relative to the center. Then,
% using these offsets, the points are calculated for the entire
% supermatrix in one step.

% Whole-number classes cannot hold offsets below 0
if isinteger(inputPoints), inputPoints = double(inputPoints); end
if isinteger(AABB), AABB = double(AABB); end
tileDepth = double(tileDepth);

% Calculate the number of tiles to create, e.g. the K value
Npoints = size(inputPoints,1); % The rows. (length gives 2 for a single point)
superMatrix_height = (2*tileDepth+1);
NumTiles = superMatrix_height^2;

if NumTiles<1 || ~isnumeric(NumTiles)
    error('Tile depth producing an unusable tiling pattern.')
end

% Convert to indices and then to rows/columns in the super-array. These
% indices count down the columns, starting with column 1. They are
% converted into row/column I and J values for the superMatrix, and are
% used later to calculate the offsets.
index_numbers = (1:NumTiles)'; 
[superMatrix_I,superMatrix_J] = ind2sub([superMatrix_height superMatrix_height],index_numbers);


% Calculate origin and range from AABB
origin_point = AABB(1,1:2);
range_xy_points  = AABB(1,3:4) - origin_point;

% The center of the super matrix will be at an offset (tileDepth+1), so we
% need to subtract that offset from the superMatrix I and J indices before
% calculating the overall offsets.
offset_superMatrix_I = superMatrix_I - (tileDepth+1);
offset_superMatrix_J = superMatrix_J - (tileDepth+1);

% Make each of the offsets one "big" offset matrix
only_row_matrix_I = reshape(offset_superMatrix_I',1,NumTiles);
only_row_matrix_J = reshape(offset_superMatrix_J',1,NumTiles);

repeated_only_row_matrix_I = repmat(only_row_matrix_I,Npoints,1);
repeated_only_row_matrix_J = repmat(only_row_matrix_J,Npoints,1);

% The integer offset super matrix is the matrix that represents, for each
% point, its "integer offset" tile count from the center of the tiling. The
% geometric center is at  integer offset (0,0). The tile to the left of
% this is at (-1,0), the one "above" is at (0,1), etc. The one that is 2
% tiles to the right is at (2,0).
BIG_integer_offset_superMatrix_I = reshape(repeated_only_row_matrix_I,Npoints*NumTiles,1);
BIG_integer_offset_superMatrix_J = reshape(repeated_only_row_matrix_J,Npoints*NumTiles,1);

% NOTE: I and J indices are in matrix form, which rows are "Y" and columns
% are "X", so we reverse the order here
BIG_integer_offset_superMatrix   = [BIG_integer_offset_superMatrix_J BIG_integer_offset_superMatrix_I];

% Convert these to offsets
BIG_offsets = BIG_integer_offset_superMatrix.*range_xy_points;

% Next, shift all the points to the AABB origin, so that range operations
% are multiplicative. In other words, we want to make points that are 2
% times away as y = 2*x if x is the point. This doesn't work if there's a
% non-zero origin
shifted_points = inputPoints - origin_point;

% We are going to need points to cover the entire tiling, so we repeat the
% points across all tiles
BIG_shifted_points = repmat(shifted_points,NumTiles,1);

% Finally, calculate the tiledPoints by transforming the points
tiledPoints = (BIG_shifted_points+BIG_offsets)+origin_point;

% The middle tile is the original points, without any rounding
rowsOfMiddle = (NumTiles-1)/2*Npoints + (1:Npoints);
tiledPoints(rowsOfMiddle,:) = inputPoints;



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
    grid(axesHandle,'on');
    grid(axesHandle,'minor');

    % Plot the inputPoints
    plot(axesHandle,inputPoints(:,1),inputPoints(:,2),'bo','Markersize',5);

    % Label the center
    center_of_label = origin_point + range_xy_points/2;
    label_location = center_of_label;
    text(axesHandle,label_location(1,1), label_location(1,2),sprintf('Original\nPoints'),'Fontsize',14,'Color',[0 0 1],'HorizontalAlignment','Center');

    % Calculate the AABB, but shifted in a little so that they don't lie on
    % top of each other when tiled
    offset = 0.01*range_xy_points;
    AABB_coordinates = [...
        AABB(1,1)+offset(1)  AABB(1,2)+offset(2);
        AABB(1,3)-offset(1)  AABB(1,2)+offset(2);
        AABB(1,3)-offset(1)  AABB(1,4)-offset(2);
        AABB(1,1)+offset(1)  AABB(1,4)-offset(2);
        AABB(1,1)+offset(1)  AABB(1,2)+offset(2);
        ];

    % Plot the AABB
    plot(axesHandle,AABB_coordinates(:,1),AABB_coordinates(:,2),'b-','Linewidth',3);

    centerTile = ceil(NumTiles/2);
    % Plot the shifted points and AABBs, each in a different color
    AABB_offsets = [offset_superMatrix_J offset_superMatrix_I].*range_xy_points;
    for ith_tile = 1:NumTiles
        range = (ith_tile-1)*Npoints + (1:Npoints)';
        lineHandle = plot(axesHandle,tiledPoints(range,1),tiledPoints(range,2),'.','Markersize',10);
        
        if ith_tile~=centerTile
            % Plot the AABB in the same color
            offset_AABB = AABB_coordinates + AABB_offsets(ith_tile,:);
            plot(axesHandle,offset_AABB(:,1),offset_AABB(:,2),'-','Linewidth',2,'Color',get(lineHandle,'Color'));
            
            % Label the tile
            label_location = center_of_label + AABB_offsets(ith_tile,:);
            text(axesHandle,label_location(1,1), label_location(1,2),sprintf('%.0d',ith_tile),'Fontsize',14,'Color',get(lineHandle,'Color'),'HorizontalAlignment','Center');
        end
    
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

