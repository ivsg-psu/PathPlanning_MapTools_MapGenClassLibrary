function [polytopes,fig]=fcn_MapGen_generatePolysFromName(...
    map_name,...
    plot_flag,...
    disp_name,...
    varargin)
% fcn_MapGen_generatePolysFromName generates a map based on 
% map_name which specifies the map characteristics in a way that allows map
% to be recreated exactly from the name alone.
%
% FORMAT:
%
% [polytopes,fig]=fcn_MapGen_generatePolysFromName(...
%     map_name,...
%     plot_flag,...
%     disp_name,...
%     (FigNum=figNum),...
%     (LineSpec=line_spec),...
%     (LineWidth=line_width),...
%     (Color=color),...
%     (AxisLimits=axis_limits),...
%     (AxisStyle=axis_style),...
%     (FillInfo=fill_info))
%
% The older form, by position, still works. It is kept for existing code,
% and will be removed some day. It has either only the first 3 inputs, or
% at least the first 6:
%
% [polytopes,fig]=fcn_MapGen_generatePolysFromName(...
%     map_name, plot_flag, disp_name,...
%     (figNum), (line_spec), (line_width),...
%     (color), (axis_limits), (axis_style), (fill_info))
%
% INPUTS:
%
%     map_name: string with map characteristic numbers seperated by indicating 
%       letters. See details below.
%
%     plot_flag: a number that determines whether the map is plotted
%       (1=Yes, anything else=No). A plot also needs a figure number, FigNum
%
%     disp_name: variable determining whether the map name is displayed on the plot
%       (1=Yes), where the name goes (x,y), what color ([r g b]), and the font
%       size (e.g. 12). If the first value is 1, all 7 values are needed 
%
%       Example [Yes, origin, red, size 12] = [1, 0 0, 1 0 0, 12]
%
%       If not desired set the first value to anything but 1 and the rest will
%       be ignored
%       Example [No, NA, NA, NA] = [0, 1 2, 3 4 5, 6], or 0, or 999  
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results, if plot_flag is 1. Default is
%     [], no plot. If set to -1, skips any input checking or debugging, no figures will be
%     generated, and sets up code to maximize speed.
%
%     LineSpec: text, the line specifications such as color, 'r', and line
%     or point type, '-'. Default is 'k-'
%
%     LineWidth: width of the line to be plotted. Default is MATLAB's
%
%     Color: a 1-by-3 vector to specify the RGB plot colors [Red Green Blue],
%     where 0 <= Red,Green,Blue <= 1. It is used instead of the color in
%     LineSpec
%
%     AxisLimits: a 1-by-4 vector to specify the start and end of the x and
%     y axes, [xstart xend ystart yend]. Default is the limits that
%     fcn_MapGen_plotPolytopes gives, which are tight around the map
%
%     AxisStyle: text, controls the style of the axis, such as 'square' or
%     'equal'. It can be any style that MATLAB's axis command takes: see
%     axisStyles, below. Default is equal lengths on both axes. If
%     AxisLimits is given too, the style is set first, then the limits
%
%     FillInfo: a 1-by-5 vector to specify whether or not there is fill,
%     and the color of the fill, [Y/N, R, G, B, alpha]. Default is no fill.
%     The opacity of each polytope is its cost; alpha is not used
%
%
% OUTPUTS:
%
%     polytopes: a 1-by-n seven field structure, where n <= number of
%       the map polytopes with fields:
%       vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%         the number of the individual polytope vertices
%       xv: a 1-by-m vector of vertice x-coordinates
%       yv: a 1-by-m vector of vertice y-coordinates
%       distances: a 1-by-m vector of perimeter distances from one point to the
%         next point, distances(i) = distance from vertices(i) to vertices(i+1)
%       mean: centroid xy coordinate of the polytope
%       area: area of the polytope
%       max_radius: distance from the mean to the farthest vertex
% 
%     fig: the handle of the figure with the plot, or [] if there is no plot
%
% CHARACTERISTICS:
% 
% %% List of Map Characteristics:
% %%% Generation:
%       HST: Halton set voronoi tiling
%           requires: minimum value and maximum value of Halton set
%           example: HST 1 1000
% %%% Trimming
%       SQT: Square trimming 
%           requires: low x value, high x value, low y value, high y value
%           example: SQT 0 1 0 1
% %%% Shrinking
%       SMV: Shrink to mean radius with specified variance
%           requires: mean radius, standard deviation of radius, minimum
%           radius to shrink to, shrink seed
%           example: SMV 0.02 0.005 1e-6 1234
%
% DEPENDENCIES:
%
%      fcn_MapGen_generatePolysFromSeedGeneratorNames
%      fcn_MapGen_polytopesDeleteByAABB
%      fcn_MapGen_polytopesShrinkToRadius
%      fcn_MapGen_polytopesFillFieldsFromVertices
%      fcn_MapGen_plotFormatFromText
%      fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% Basic Example:
%   map_name = "HST 1 100 SQT 0 1 0 1 SMV 0.01 0.001 1e-6 1111";
%   plot_flag = 1; disp_name = 0;
%   [polytopes,fig]=fcn_MapGen_generatePolysFromName(map_name,plot_flag,disp_name,FigNum=1,LineSpec='r-',LineWidth=2);
%
% Advanced Example
%   map_name = "HST 30 450 SQT 0 1 0 1 SMV 0.02 0.005 1e-6 1234";
%   plot_flag = 1; disp_name = [1, 0.05 -0.05, 0.5 0.5 0.5, 10];
%   fill_info = [1 1 0 1 0.5];
%   [polytopes,fig]=fcn_MapGen_generatePolysFromName(map_name,plot_flag,disp_name,FigNum=999,LineSpec='-',LineWidth=2,Color=[0 0 1],FillInfo=fill_info);
%
%
% See the script: script_test_fcn_MapGen_generatePolysFromName
% for a full test suite.
%
% This function was written on 2020_07_02 by Seth Tau
% Comments added on 2021_02_23 by Seth Tau
% Questions or comments? sat5340@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 202106_08 by Sean Brennan, sbrennan@psu.edu
% - revised function to prep for MapGen class 
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - swit_ched input checking to fcn_DebugTools_checkInputsToFunctions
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
% - The axis limits and the axis style now have an effect (Q034). Before,
%   % they were accepted and not used
% - Header says that plot_flag is checked, but not used
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - plot_flag has the effect that the header first gave it: the map is
%   % plotted only if it is 1 (B037)
% - A disp_name that starts with 1 but is too short is refused before
%   % anything is plotted
% - More than one space between the parts of map_name does no harm
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The costs come from the shrink seed in the name again, as the radii do.
%   % The obstacles keep their cost while they are shrunk (B040), so the
%   % costs of the tiling are taken off first (B050)
% - A name without shrinking also gives the same costs each time

% TO-DO:
%
% (none)


% The options are read here, and not in an arguments block, because a line
% specification such as 'c' or 'f' would there be taken for the start of an
% option name. Everything before the first full option name is the older form.
optionNames = {'FigNum','LineSpec','LineWidth','Color','AxisLimits','AxisStyle','FillInfo'};
NoldInputs = numel(varargin);
for ith_input = 1:numel(varargin)
    thisInput = varargin{ith_input};
    if (ischar(thisInput) || isStringScalar(thisInput)) && any(strcmpi(thisInput,optionNames))
        NoldInputs = ith_input-1;
        break
    end
end
flag_noOptionNames = NoldInputs==numel(varargin); % All the inputs are in the older form
if NoldInputs>numel(optionNames)
    error('MapGen:generatePolysFromName:tooManyInputs', ...
        'Too many inputs: expected at most 3 inputs and %.0f options.', numel(optionNames));
end
options = fcn_INTERNAL_readOptions(varargin{NoldInputs+1:end});

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.
for ith_input = 1:NoldInputs
    thisName = optionNames{ith_input};
    if ~isempty(varargin{ith_input})
        if ~isempty(options.(thisName))
            error('MapGen:generatePolysFromName:bothForms', ...
                '%s was given twice, by position and as %s=... Give it once, as %s=...', thisName, thisName, thisName);
        end
        options.(thisName) = varargin{ith_input};
    end
end
figNum = options.FigNum;
if NoldInputs<2 && isempty(options.LineSpec)
    options.LineSpec = 'k-'; % The default, if there is no line specification at all
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(figNum,-1)
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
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

        % Is the older form complete? With a figure number, it must have a
        % line specification and a line width too
        if nargin<3 || (flag_noOptionNames && NoldInputs>0 && NoldInputs<3)
            error('MapGen:generatePolysFromName:badNumberOfInputs', ...
                'Expected map_name, plot_flag and disp_name, then options by name; or, in the older form, 3 or 6 to 10 inputs.');
        end

        % Check the map_name input
        if ischar(map_name) % convert to string if a character
            map_name = convertCharsToStrings(map_name);
        elseif ~isstring(map_name)
            error('MapGen:generatePolysFromName:badMapName','map_name must be a string.');
        end

        % Check the plot_flag input: one number
        if ~isnumeric(plot_flag) || ~isscalar(plot_flag) || isnan(plot_flag)
            error('MapGen:generatePolysFromName:badPlotFlag','plot_flag must be one number.');
        end

        % Check the disp_name input: numbers, and all 7 if it is to be shown
        if ~isnumeric(disp_name) || isempty(disp_name) || (disp_name(1)==1 && (numel(disp_name)<7 || any(isnan(disp_name(1:7)))))
            error('MapGen:generatePolysFromName:badDispName', ...
                'disp_name must be 0, or 7 numbers: [1, x, y, red, green, blue, font size].');
        end

        % Check the AxisLimits input, if given: 4 numbers, each start
        % smaller than its end
        if ~isempty(options.AxisLimits)
            axisLimits = options.AxisLimits;
            if ~isnumeric(axisLimits) || ~isequal(size(axisLimits),[1 4]) || ~(axisLimits(1)<axisLimits(2)) || ~(axisLimits(3)<axisLimits(4))
                error('MapGen:generatePolysFromName:badAxisLimits', ...
                    'AxisLimits must be 4 numbers, [xstart xend ystart yend], with each start smaller than its end.');
            end
        end

        % Check the AxisStyle input, if given: one of MATLAB's axis styles
        if ~isempty(options.AxisStyle)
            axisStyles = {'equal','square','image','normal','tight','padded','fill','vis3d','auto','manual','on','off','xy','ij'};
            thisStyle = options.AxisStyle;
            if ~(ischar(thisStyle) || isStringScalar(thisStyle)) || ~any(strcmp(thisStyle,axisStyles))
                error('MapGen:generatePolysFromName:badAxisStyle', ...
                    'AxisStyle must be one of these: %s.', strjoin(axisStyles,', '));
            end
        end

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum) && isequal(plot_flag,1)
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

%% Split map_name
split_name = split(string(map_name)); % split name string at each space
split_name = split_name(split_name~=""); % two spaces in a row leave an empty part

%% Base Map Generation
if sum(split_name=="HST")>0 % Check for Halton Set Tiling (HST) 
    HST_index = find(split_name=="HST"); % index of the HST string
    if length(HST_index)>1 % more than one instance of HST
        error('HST is repeated in map_name.')
    end
    % generate base map based on the values following HST
    halton_range = ...
        [str2double(split_name(HST_index+1)),str2double(split_name(HST_index+2))];
    % generate Voronoi tiling from Halton points
    seedGeneratorNames = 'haltonset';
    seedGeneratorRanges = halton_range;
    AABBs = [0 0 1 1];
    mapStretchs = [1 1];
    [base_polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
        seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
        seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
        (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
        (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
        (-1));

% elseif % check for other generating methods

    % generate using other method
else % no map generation method specified
    error('No map generation method specified.')
end

%% Trim map if necessary
if sum(split_name=="SQT")>0 % check for square triming (SQT)
    SQT_index = find(split_name=="SQT"); % index of the SQT string
    if length(SQT_index)>1 % more than one instance of SQT
        error('SQT is repeated in map_name')
    end
    
    % trim the base polytopes based on the values following SQT
    bounding_box = ...
        [str2double(split_name(SQT_index+1)),str2double(split_name(SQT_index+3)), ...
        str2double(split_name(SQT_index+2)),str2double(split_name(SQT_index+4))];
    
    trim_polytopes = fcn_MapGen_polytopesDeleteByAABB(...
        base_polytopes,bounding_box, -1);
% elseif % check for other trim methods
    % trim polytopes
else % no trim method specified
    trim_polytopes = base_polytopes; % no trimming so trim_polytopes is the same
end

%% Shrink map if necessary
if sum(split_name=="SMV")>0 % check for shrinking to mean and variance (SMV)
    SMV_index = find(split_name=="SMV"); % index of the SMV string
    if length(SMV_index)>1 % more than 1 instance of SMV
        error('SMV is repeated in map_name')
    end
    % shrink based on the values following SMV
    [trim_polytopes.cost] = deal([]); % new costs are made below, from the shrink seed
    rng(str2double(split_name(SMV_index+4))) % set the rng to the shrink seed
    polytopes = fcn_MapGen_polytopesShrinkToRadius(...
        trim_polytopes,str2double(...
        split_name(SMV_index+1)),...
        str2double(split_name(SMV_index+2)),...
        str2double(split_name(SMV_index+3)), -1);
% elseif % check for other shrink methods
    % trim polytopes
else % no trim method specified
    % No shrinking, so the polytopes are the same. Such a name has no seed for
    % the random costs, so they are made from a fixed one
    polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(trim_polytopes, CostSeed=0, FigNum=-1);
end

fig = []; % set value empty to return as default. Value is filled below if plotting is turned on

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
    plotFormat = fcn_MapGen_plotFormatFromText(options.LineSpec, 'generatePolysFromName');
    if ~isempty(options.LineWidth)
        plotFormat.LineWidth = options.LineWidth;
    end
    if ~isempty(options.Color)
        plotFormat.Color = options.Color;
    end

    fig = figure(figNum);
    fcn_MapGen_plotPolytopes(polytopes, (plotFormat),(options.FillInfo),(figNum));

    % Set the style of the axes, then their limits. In this order, because
    % some styles set the limits too
    if ~isempty(options.AxisStyle)
        axis(fig.CurrentAxes, options.AxisStyle);
    end
    if ~isempty(options.AxisLimits)
        axis(fig.CurrentAxes, options.AxisLimits);
    end

    % Show the name
    if disp_name(1) == 1 % add map_name to plot
        text(fig.CurrentAxes,disp_name(2),disp_name(3),map_name,'color',disp_name(4:6),'FontSize',disp_name(7));
    end
end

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_readOptions
function options = fcn_INTERNAL_readOptions(options)
% Reads the options given by name. An option name that does not exist is an
% error.
arguments
    options.FigNum = []      % Figure to plot in; [] for none, -1 for fast mode
    options.LineSpec = []    % Text such as 'r-'
    options.LineWidth = []   % Width of the lines
    options.Color = []       % [Red Green Blue]
    options.AxisLimits = []  % [xstart xend ystart yend]; [] for limits around the map
    options.AxisStyle = []   % Text such as 'square'; [] for equal lengths on both axes
    options.FillInfo = []    % [Y/N, R, G, B, alpha]; [] for no fill
end
end % Ends fcn_INTERNAL_readOptions
