function walls = fcn_MapGen_AABBConvertToWalls(AABB, figNum, options)
% fcn_MapGen_AABBConvertToWalls
% Converts an axis-aligned bounding box into the equivalent enclosing walls
%
% FORMAT:
%
%       walls = fcn_MapGen_AABBConvertToWalls(AABB, (FigNum=figNum))
%
%      The older form, fcn_MapGen_AABBConvertToWalls(AABB, (figNum)), still
%      works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%      AABB: the axis-aligned bounding box, in format of
%      [xmin ymin xmax ymax]
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. Default is [] (no figure).
%      If set to -1, skips any input checking or debugging, no figures will
%      be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%      walls: the corners of the walls, a 5x2 list in [x y] format. The
%      walls enclose the box, so the last corner is the same as the first.
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       % The walls of a box that is 1 wide and 1 tall
%       walls = fcn_MapGen_AABBConvertToWalls([0 0 1 1]);
%
%       See the script:
%       script_test_fcn_MapGen_AABBConvertToWalls for a full test suite.
%
% This function was written on 2021_07_11 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_07_17 by Sean Brennan, sbrennan@psu.edu
% - first write of function
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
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
% - Checks its input with MATLAB's own functions, so no library is needed
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The plot leaves half of the box's own width and height around it. Boxes
%   % far from the origin were drawn very small (B054)
% - A box without a limit, or with its limits in the wrong order, can be
%   % plotted too

% TO-DO:
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    AABB
    figNum = []            % OLD positional 2nd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:AABBConvertToWalls:bothForms', ...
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

        % Check the AABB input: 1 row of 4 numbers. Inf is allowed, for a
        % box without a limit on that side. The order of the numbers is not
        % checked, as before.
        if ~isnumeric(AABB) || ~isequal(size(AABB),[1 4]) || any(isnan(AABB))
            error('MapGen:AABBConvertToWalls:badAABB', ...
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
% Convert axis-aligned bounding box to wall format
walls = [...
    AABB(1,1) AABB(1,2); ...
    AABB(1,3) AABB(1,2); ...
    AABB(1,3) AABB(1,4); ...
    AABB(1,1) AABB(1,4); ...
    AABB(1,1) AABB(1,2)];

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

    % Leave half of the box's width and height around it. (A box without a
    % limit, or without a width or height, gets MATLAB's own axes)
    xOfBox = sort(double(AABB([1 3])));
    yOfBox = sort(double(AABB([2 4])));
    marginX = diff(xOfBox)/2;
    marginY = diff(yOfBox)/2;
    if all(isfinite(AABB)) && marginX>0 && marginY>0
        axis(axesHandle,[xOfBox(1)-marginX xOfBox(2)+marginX yOfBox(1)-marginY yOfBox(2)+marginY]);
    end

    % Plot the walls
    plot(axesHandle,walls(:,1),walls(:,2),'b-');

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



