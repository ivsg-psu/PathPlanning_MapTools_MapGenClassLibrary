function [snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo( ...
    axisAlignedBoundingBox, testPoint, snapType, figNum, options)
% fcn_MapGen_AABBsnapTo
% Given an axis-aligned bounding box (AABB), and a test point, returns a
% snap point representing the contact point on the closest wall to the
% test point.
%
% FORMAT:
%
%    [snapPoint, wallNumber] = ...
%    fcn_MapGen_AABBsnapTo( ...
%    axisAlignedBoundingBox, ...
%    testPoint, ...
%    (SnapType=snapType), ...
%    (FigNum=figNum) ...
%    )
%
%    The older form, with (snapType), (figNum) by position, still works. It
%    is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     axisAlignedBoundingBox: the axis-aligned bounding box, in format
%     [xmin ymin xmax ymax]
%
%     testPoint: the test point, in format [x y]
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     SnapType:
%         0 - (default) snap to projection from middle of AABB wall
%         1 - snap to closest wall,
%         2 - project the vector to closest wall.
%             for option 2: testPoint must have 2 rows representing
%             [start; end] of vector
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     snapPoint: the resulting snap point, in format [x y]
%
%     wallNumber: the wall that was hit: 1 is the bottom, 2 the right, 3
%     the top, 4 the left
%
% DEPENDENCIES:
%
%     fcn_MapGen_AABBisWithin
%     fcn_Path_findSensorHitOnWall
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_AABBsnapTo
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
% 2021_07_14 by Sean Brennan, sbrennan@psu.edu
% - added snap type to allow projections from center
% 
% 2021_07_17 by Sean Brennan, sbrennan@psu.edu
% - added vector projection snap type
% 
% 2023_02_22 by Sean Brennan, sbrennan@psu.edu
% - fixed snapType bug, where 2 was specified but 3 was used. Made all 2.
% - better comments
% - error check on snap type 2 to force 2 rows
% - switched over to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_04_24 by Sean Brennan, sbrennan@psu.edu
% - fixed comments and argument listings
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_14 by Sean Brennan, sbrennan@psu.edu
% - removed internal call to geometry function, and replaced with external
%   % call to path library (this is supported and better tested)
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
% - Options can be given by name, SnapType=1 and FigNum=3; the older form
%   % still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    axisAlignedBoundingBox
    testPoint
    snapType = []          % OLD positional 3rd input, kept for existing callers
    figNum = []            % OLD positional 4th input, kept for existing callers
    options.SnapType = []  % 0 (default), 1 or 2, see the header
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(snapType)
    snapType = options.SnapType;
elseif ~isempty(options.SnapType)
    error('MapGen:AABBsnapTo:bothForms', ...
        'The snap type was given twice, by position and as SnapType=... Give it once, as SnapType=...');
end
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:AABBsnapTo:bothForms', ...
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

        % Check the axisAlignedBoundingBox input, make sure it 1x4
        if ~isnumeric(axisAlignedBoundingBox) || ~isequal(size(axisAlignedBoundingBox),[1 4]) || any(isnan(axisAlignedBoundingBox))
            error('MapGen:AABBsnapTo:badAxisAlignedBoundingBox', ...
                'axisAlignedBoundingBox must be 1 row of 4 numbers, [xmin ymin xmax ymax], with no NaN.');
        end

        % Check the testPoint input, make sure it is either 1x2 or 2x2
        if ~isnumeric(testPoint) || ~(isequal(size(testPoint),[1 2]) || isequal(size(testPoint),[2 2])) || any(isnan(testPoint),'all')
            error('MapGen:AABBsnapTo:badTestPoint', ...
                'testPoint must be 1 or 2 rows of 2 numbers, [x y], with no NaN.');
        end

    end
end

% Does user want to specify flag_snapType?
flag_snapType = 0;  % Set default
if ~isempty(snapType)
    flag_snapType = snapType;
    if 2 == flag_snapType && (1 == flag_check_inputs)
        % Check the snapType input, make sure it is one number
        if ~isnumeric(flag_snapType) || ~isscalar(flag_snapType)
            error('MapGen:AABBsnapTo:badSnapType', ...
                'SnapType must be one number: 0, 1 or 2.');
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
walls = [...
    axisAlignedBoundingBox(1,1) axisAlignedBoundingBox(1,2); ...
    axisAlignedBoundingBox(1,3) axisAlignedBoundingBox(1,2); ...
    axisAlignedBoundingBox(1,3) axisAlignedBoundingBox(1,4); ...
    axisAlignedBoundingBox(1,1) axisAlignedBoundingBox(1,4); ...
    axisAlignedBoundingBox(1,1) axisAlignedBoundingBox(1,2)];

center = [mean([axisAlignedBoundingBox(1,1) axisAlignedBoundingBox(1,3)]),mean([axisAlignedBoundingBox(1,2) axisAlignedBoundingBox(1,4)])];
vector = testPoint - center;
angle = atan2(vector(2),vector(1));

% Is the point within the AABB?
if fcn_MapGen_AABBisWithin(axisAlignedBoundingBox,testPoint, -1)
    
    % Snap via projection, or nearest wall?
    if flag_snapType == 0    % Use projection from center of AABB to wall
        [rawDistance,rawSnapPoint,rawWallNumber] = ...
        fcn_Path_findSensorHitOnWall(...
        walls(1:end-1,:),...     % wall start
        walls(2:end,:),...       % wall end
        center,...               % sensor_vector_start
        testPoint,...            % sensor_vector_end
        (1), ...                 % (flag_search_return_type) - 1 means ALL hits of any results,
        (1), ...                 % (flag_search_range_type)  - 1 means ANY   projection of the sensor used with GIVEN projection of wall, ...
        ([]),...                 % (tolerance) - default is eps * 1000,
        (-1));                   % (figNum) - -1 means to use "fast mode")
        
        [sortedDistances, sortedIndices] = sort(rawDistance);
        minIndex = find(sortedDistances>=0,1,'first');
        bestIndex = sortedIndices(minIndex);
        snapPoint = rawSnapPoint(bestIndex,:);
        wallNumber = rawWallNumber(bestIndex,:);

        
    elseif flag_snapType == 1     % Use nearest wall
        snapPoint = testPoint;
        if angle>=-pi/4 && angle<pi/4  % This is the x-max wall
            snapPoint(1,1) = axisAlignedBoundingBox(1,3);
            wallNumber = 2;
        elseif angle>=pi/4 && angle<pi*3/4 % This is the y-max wall
            snapPoint(1,2) = axisAlignedBoundingBox(1,4);
            wallNumber = 3;
        elseif angle>=-3*pi/4 && angle<(-pi/4) % This is the y-min wall
            snapPoint(1,2) = axisAlignedBoundingBox(1,2);
           wallNumber = 1;
         else % This is the x-min wall
            snapPoint(1,1) = axisAlignedBoundingBox(1,1);
           wallNumber = 4;
         end
    elseif flag_snapType == 2    % Use user-entered vector projection

        [rawDistance,rawSnapPoint,rawWallNumber] = ...
            fcn_Path_findSensorHitOnWall(...
            walls(1:end-1,:),...     % wall start
            walls(2:end,:),...       % wall end
            testPoint(1,:),...       % sensor_vector_start
            testPoint(2,:),...       % sensor_vector_end
            (1), ...                 % (flag_search_return_type) - 1 means ALL hits of any results,
            (1), ...                 % (flag_search_range_type)  - 1 means ANY   projection of the sensor used with GIVEN projection of wall, ...
            ([]),...                 % (tolerance) - default is eps * 1000,
            (-1));                   % (figNum) - -1 means to use "fast mode")

        [sortedDistances, sortedIndices] = sort(rawDistance);
        minIndex = find(sortedDistances>=0,1,'first');
        bestIndex = sortedIndices(minIndex);
        snapPoint = rawSnapPoint(bestIndex,:);
        wallNumber = rawWallNumber(bestIndex,:);

    else
        error('Unrecognized projection type!');
    end
else % Point is outside the box - no need to snap
    [rawDistance,~,rawWallNumber] = ...
        fcn_Path_findSensorHitOnWall(...
        walls(1:end-1,:),...     % wall start
        walls(2:end,:),...       % wall end
        center,...               % sensor_vector_start
        testPoint,...            % sensor_vector_end
        (1), ...                 % (flag_search_return_type) - 1 means ALL hits of any results,
        (1), ...                 % (flag_search_range_type)  - 1 means ANY   projection of the sensor used with GIVEN projection of wall, ...
        ([]),...                 % (tolerance) - default is eps * 1000,
        (-1));                   % (figNum) - -1 means to use "fast mode")
        
        [sortedDistances, sortedIndices] = sort(rawDistance);
        minIndex = find(sortedDistances>=0,1,'first');
        bestIndex = sortedIndices(minIndex);
        wallNumber = rawWallNumber(bestIndex,:);

    snapPoint = testPoint;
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
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes('Parent',figHandle);
    hold(axesHandle,'on');
    axis(axesHandle,'equal');
    grid(axesHandle,'on');

    % Plot the bounding box
    plot(axesHandle,walls(:,1),walls(:,2),'-');

    % Plot the test point(s)
    plot(axesHandle,testPoint(:,1),testPoint(:,2),'o-');

    % Plot the snap point
    plot(axesHandle,snapPoint(:,1),snapPoint(:,2),'x');

    % Plot the snap point to test point line
    plot(axesHandle,[testPoint(1,1) snapPoint(1,1)],[testPoint(1,2) snapPoint(:,2)],'-');
    %
    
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

