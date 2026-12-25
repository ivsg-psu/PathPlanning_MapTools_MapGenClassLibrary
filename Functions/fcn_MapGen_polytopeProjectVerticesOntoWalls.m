function [projectedPoints] = ...
    fcn_MapGen_polytopeProjectVerticesOntoWalls(...
    interiorPoint,...
    vertices,...
    wall_start,...
    wall_end,...
    figNum,...
    options)
% fcn_MapGen_polytopeProjectVerticesOntoWalls
% From the interior point, project all_points back onto the wall. The
% results are sorted as well by polar angles around the interior point.
%
% FORMAT:
% 
% [projectedPoints] = ...
%    fcn_MapGen_polytopeProjectVerticesOntoWalls(...
%     interiorPoint, vertices, wall_start, wall_end, ...
%     (FigNum=figNum))
%
%     The older form, with figNum as the last input by position, still works.
%     It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     interiorPoint: an 1x2 matrix of the [x y] point that is interior to
%     the walls, e.g. the "test point".
%
%     vertices: an Nx2 matrix of [x y] vertices
%
%     wall_start: an N x 2 vector containing the X,Y points of the
%     starting points of each "wall".
%
%     wall_end: an N x 2 vector containing the X,Y points of the
%     ending points of each "wall".
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     projectedPoints: an Nx2 matrix of [x y] points, each representing
%     the first hit of projected points onto a wall. If no wall is hit,
%     then the vertex is kept as is. Points are sorted by polar angle
%     around the interiorPoint.
%   
% DEPENDENCIES:
% 
%     fcn_Path_findSensorHitOnWall
% 
% EXAMPLES:
%      
% For additional examples, see:
% script_test_fcn_MapGen_polytopeProjectVerticesOntoWalls
%
% This function was written on 2021_08_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu 
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_08_03 by Sean Brennan, sbrennan@psu.edu
% - first write of code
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
% - The figure number can be given by name, FigNum=3; the older form still
%   % works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Plots by handle; layout follows the IVSG function template v1.2

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    interiorPoint
    vertices
    wall_start
    wall_end
    figNum = []            % OLD positional 5th input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopeProjectVerticesOntoWalls:bothForms', ...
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

        % Check the interiorPoint input: 1 row of 2 numbers, [x y]
        if ~isnumeric(interiorPoint) || ~isequal(size(interiorPoint),[1 2]) || any(isnan(interiorPoint),'all')
            error('MapGen:polytopeProjectVerticesOntoWalls:badInteriorPoint', ...
                'interiorPoint must have 1 row of 2 numbers, [x y], with no NaN.');
        end

        % Check the vertices input: at least 1 row and 2 columns of numbers, [x y]
        if ~isnumeric(vertices) || ~ismatrix(vertices) || isempty(vertices) || size(vertices,2)~=2 || any(isnan(vertices),'all')
            error('MapGen:polytopeProjectVerticesOntoWalls:badVertices', ...
                'vertices must have at least 1 row and 2 columns of numbers, [x y], with no NaN.');
        end

        % Check the wall_start input: at least 1 row and 2 columns of numbers, [x y]
        if ~isnumeric(wall_start) || ~ismatrix(wall_start) || isempty(wall_start) || size(wall_start,2)~=2 || any(isnan(wall_start),'all')
            error('MapGen:polytopeProjectVerticesOntoWalls:badWallStart', ...
                'wall_start must have at least 1 row and 2 columns of numbers, [x y], with no NaN.');
        end

        % Check the wall_end input: 2 columns of numbers, [x y], and as many rows as wall_start
        if ~isnumeric(wall_end) || ~isequal(size(wall_end),[size(wall_start,1) 2]) || any(isnan(wall_end),'all')
            error('MapGen:polytopeProjectVerticesOntoWalls:badWallEnd', ...
                'wall_end must have 2 columns of numbers, [x y], and as many rows as wall_start, with no NaN.');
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


% Convert the input xy data into polar coordinates, so that we can sort by
% theta. If we don't do this, then sometimes (rarely) the walls of the
% polytope will jump around producing very weird results.
offset_points = vertices - interiorPoint;
[theta,~]=cart2pol(offset_points(:,1),offset_points(:,2));
[~,index_sorted] = sort(theta,'ascend');
all_points = vertices(index_sorted,:);

% Now see where the points hit via projection
projectedPoints = 0*all_points;
for ith_point = 1:length(all_points(:,1))
    
    % Define start and end of the sensor
    sensor_vector_start = interiorPoint;
    sensor_vector_end = all_points(ith_point,:);
   
    [distance, location] = ...
        fcn_Path_findSensorHitOnWall(...
        wall_start,...           % wall start
        wall_end,...             % wall end
        sensor_vector_start,...  % sensor_vector_start
        sensor_vector_end,...    % sensor_vector_end
        (0), ...                 % (flag_search_return_type) -- 0 means first hit of any results,
        (0), ...                 % (flag_search_range_type)  -- 0 means only if overlapping wall/sensor, ...
        ([]),...                 % (tolerance) -- default is eps * 1000,
        (-1));                   % (figNum) -- -1 means to use "fast mode")
    
    % Did we hit anything?
    if ~isnan(distance)
        projectedPoints(ith_point,:) = location;
    else
        projectedPoints(ith_point,:) = sensor_vector_end;
    end
    
end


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

    % Plot the input interiorPoint
    plot(axesHandle,interiorPoint(:,1),interiorPoint(:,2),'g.','MarkerSize', 30, 'DisplayName','Input: interiorPoint');

    % Plot the input vertices
    plot(axesHandle,vertices(:,1),vertices(:,2),'r.-', 'DisplayName','Input: vertices');
    
    % Number the vertices
    temp = axis(axesHandle);
    nudge = (temp(2)-temp(1))/100;
    for ith_point = 1:length(vertices(:,1))
        NrepeatsSoFar = nnz(ismember(vertices(1:ith_point,:), vertices(ith_point,:), 'rows'))-1;
        NrepeatsAhead = nnz(ismember(vertices(ith_point:end,:), vertices(ith_point,:), 'rows'))-1;
        if NrepeatsAhead>0
            text(axesHandle,vertices(ith_point,1)+nudge+NrepeatsSoFar*nudge*3,vertices(ith_point,2)+3*nudge,sprintf('%.0d,',ith_point),'Color',[1 0.5 0.5]);
        else
            text(axesHandle,vertices(ith_point,1)+nudge+NrepeatsSoFar*nudge*3,vertices(ith_point,2)+3*nudge,sprintf('%.0d',ith_point),'Color',[1 0.5 0.5]);
        end
    end


    % Plot the projectedPoints
    plot(axesHandle,projectedPoints(:,1),projectedPoints(:,2),'ko', 'DisplayName','Output: projectedPoints');
    
    % Number the projectedPoints
    temp = axis(axesHandle);
    nudge = (temp(2)-temp(1))/100;
    for ith_point = 1:length(projectedPoints(:,1))
        NrepeatsSoFar = nnz(ismember(projectedPoints(1:ith_point,:), projectedPoints(ith_point,:), 'rows'))-1;
        NrepeatsAhead = nnz(ismember(projectedPoints(ith_point:end,:), projectedPoints(ith_point,:), 'rows'))-1;
        if NrepeatsAhead>0
            text(axesHandle,projectedPoints(ith_point,1)+nudge+NrepeatsSoFar*nudge*3,projectedPoints(ith_point,2),sprintf('%.0d,',ith_point));
        else
            text(axesHandle,projectedPoints(ith_point,1)+nudge+NrepeatsSoFar*nudge*3,projectedPoints(ith_point,2),sprintf('%.0d',ith_point));
        end
    end

    legend(axesHandle,'Interpreter','none');
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file); 
end

end % Ends function