function [centroid, area] = fcn_MapGen_polytopeCentroidAndArea(vertices, figNum, options)
% fcn_MapGen_polytopeCentroidAndArea
% calculates the centroid and area of a closed polytope.
% 
% FORMAT:
% 
%    [centroid, area] = fcn_MapGen_polytopeCentroidAndArea( vertices, (FigNum=figNum))
%
%     The older form, with figNum as the last input by position, still works.
%     It is kept for existing code, and will be removed some day.
%
% INPUTS:
% 
%     vertices: the list of verticies used to perform calculation, in 
%     format [x y] where x and y are column vectors. X: x coordinates of 
%     the polytope (with the same first and last point)  Y: y coordinates 
%     of the polytope (with the same first and last point). The corners may
%     be listed counter-clockwise or clockwise.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
% 
%     centroid: the calculated centroid of the polytope, given as 
%     [x-coordinate y_coordinate]. If the area is zero (all corners on one
%     line, or at one point), the average of the corners.
%
%     area: the unsigned area enclosed by the polytope
% 
% DEPENDENCIES:
% 
%     (none outside base MATLAB)
% 
% 
% EXAMPLES:
% 
% See the script: script_test_fcn_MapGen_polytopeCentroidAndArea
% for a full test suite.
% 
% This function was written on 2021_07_02 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_02_23 by Seth Tau
% - Added comments
% 
% 2021_03_02 by Seth Tau
% - Removed old add path stuff on 
% 
% 2021_07_02 by Sean Brennan, sbrennan@psu.edu
% - Cleaned up arguments a bit to compactify x,y coordinate convention
% - rebased code to MapGen format
% 
% 2022_02_17 by Sean Brennan, sbrennan@psu.edu
% - Fixed bug when someone passes a line segment or repeated point
%   % sequence, causing area to be zero. Get a divide-by-zero problem. This is
%   % fixed now via an if-statement check which uses the mean of points if A=0.
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_16 by Sean Brennan, sbrennan@psu.edu
% - cleaned up header
% 
% 2025_07_17 by Sean Brennan, sbrennan@psu.edun
% - standardized Debugging and Input checks area, Inputs area
% - made codes use MAX_NARGIN definition at top of code, narginchk
% - made plotting flag_do_plots and code consistent across all functions
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The centroid is now also right for corners listed clockwise. Before, it
%   % was then the plain average of the corners (B016)
% - An area as small as rounding errors now counts as zero
% - Coordinates are measured from the first vertex, so that rounding no
%   % longer spoils the results far from the origin (B020)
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
    vertices
    figNum = []            % OLD positional 2nd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopeCentroidAndArea:bothForms', ...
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
            error('MapGen:polytopeCentroidAndArea:badVertices', ...
                'vertices must have at least 1 row and 2 columns of numbers, [x y], with no NaN.');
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

% Work with coordinates measured from the first vertex. The formulas below
% subtract products of coordinates: for a small polytope far from the origin,
% these are huge numbers that are nearly equal, and rounding spoils the result
firstVertex = vertices(1,:);
localVertices = vertices - firstVertex;

% current points
xi = localVertices(1:end-1,1);
yi = localVertices(1:end-1,2);

% next points
xip1 = localVertices(2:end,1);
yip1 = localVertices(2:end,2);

% signed area
A = sum(xi.*yip1 - xip1.*yi)/2; 

% The area is positive if the corners are listed counter-clockwise, and
% negative if clockwise; the centroid formula below holds for both. An area
% that is no larger than rounding errors counts as zero: the corners are then
% on one line, or all at one point, and dividing by it would give nonsense
smallestArea = 10*eps*max(abs(vertices),[],'all')*max(abs(localVertices),[],'all');

% centroid calculation
if abs(A)>smallestArea
    Cx = sum((xi+xip1).*(xi.*yip1 - xip1.*yi))/(6*A); % centroid x coordinate
    Cy = sum((yi+yip1).*(xi.*yip1 - xip1.*yi))/(6*A); % centroid y coordinate
    centroid = firstVertex + [Cx, Cy];
else
    centroid = firstVertex + [mean(xi) mean(yi)];
end

area = abs(A); % unsigned area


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
    
    plot(axesHandle,vertices(:,1),vertices(:,2),'b-','linewidth',2);
    
    plot(axesHandle,centroid(:,1),centroid(:,2),'go','Markersize',10);
    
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

    
