function h_plot = fcn_MapGen_plotPolytopes(polytopes, varargin)
% fcn_MapGen_plotPolytopes
% Plots polytopes, as outlines or filled, with user-defined formatting
%
% FORMAT:
%
%      h_plot = fcn_MapGen_plotPolytopes(polytopes, ...
%          (PlotFormat=plotFormat), (FillFormat=fillFormat), (FigNum=figNum))
%
%      The older form, by position, still works. It is kept for existing
%      code, and will be removed some day:
%      h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (figNum))
%
% INPUTS:
%
%      polytopes: an individual structure or a 1-by-N structure array of
%      polytopes. Only the vertices field is needed, and the cost field if
%      they are filled. See fcn_MapGen_polytopeFillEmptyPoly for details.
%
%      (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      PlotFormat: one of the following. Default is 'k', a black line.
%
%          * a format text of 1 to 4 characters, e.g. 'b-', that dictates
%            the plot style
%          * a [1x3] color vector specifying the RGB ratios from 0 to 1
%          * a structure whose subfields are the plot properties to change,
%            for example:
%            plotFormat.LineWidth = 3;
%            plotFormat.MarkerSize = 10;
%            plotFormat.Color = [1 0.5 0.5];
%            A full list of properties can be found by examining the plot
%            handle, for example: h_plot = plot(1:10); get(h_plot)
%
%      FillFormat: a 1-by-5 vector to specify whether or not there is fill,
%      and the color of the fill, in the form [Y/N, R, G, B, alpha].
%      Default is [0 0 0 0 0]. Note: alpha is not used. The opacity of each
%      polytope is its cost.
%
%      FigNum: a figure number to plot results. Default is [], the current
%      figure (or a new one, if there is none). If set to -1, debug mode is
%      off; the plot still goes to the current figure.
%
% OUTPUTS:
%
%      h_plot: the handle to the plotting result
%
% DEPENDENCIES:
%
%      fcn_MapGen_plotFormatFromText
%
% EXAMPLES:
%
%       % Plot a triangle with a thick blue line
%       triangle.vertices = [0 0; 4 2; 2 4; 0 0];
%       plotFormat.LineWidth = 3;
%       plotFormat.Color = [0 0 1];
%       h_plot = fcn_MapGen_plotPolytopes(triangle, PlotFormat=plotFormat, FigNum=1);
%
%       See the script:
%       script_test_fcn_MapGen_plotPolytopes for a full test suite.
%
% This function was written on 2021_06_06 by Sean Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_06_06 by Sean Brennan, sbrennan@psu.edu
% - revised from fcn_plot_polytopes
% - added revisions to prep for MapGen library
% 
% 2021_06_07 by Sean Brennan, sbrennan@psu.edu
% - updated examples in header
% - added test script for function
% 
% 2023_01_15 by Sean Brennan, sbrennan@psu.edu
% - uses narginchk now
% 
% 2023_02_20 by Sean Brennan, sbrennan@psu.edu
% - checks if figure exists
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_16 by Sean Brennan, sbrennan@psu.edu
% - imported plot structure into format from fcn_plotRoad_plotXY
% 
% 2025_07_17 by Sean Brennan, sbrennan@psu.edu
% - standardized Debugging and Input checks area, Inputs area
% - made codes use MAX_NARGIN definition at top of code, narginchk
% - made plotting flag_do_plots and code consistent across all functions
% 
% 2025_11_06 by Sean Brennan, sbrennan@psu.edu
% - removed duplicate figure() call within Inputs area (not needed)
% 
% 2025_11_08 by Sean Brennan, sbrennan@psu.edu
% - removed handle visibility on fill command to avoid "data" generic
%   % label in legend commands thereafter
% - fixed minor warnings
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - In fcn_MapGen_plotPolytopes
%   % * fixed bug where polytope plotting not plotting closed form in case
%   %   % where input polytopes are not closed off
%   % * Updated rev history to be in Markdown format
%   % * Updated rescaling on plotting to use userdata rather than children
%   % * Updated auto axes to use padding methods from MATLAB
%   % * Replaced fig_+num with figNum
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The plotting calls (set, get, hold, axis, labels, plot, fill) name the
%   % figure's axes by their handle instead of using gca, so the plot
%   % always goes to figure figNum (IVSG style MUST 11)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - A plot format alone, without the other options, now works
% - Text formats are read by fcn_MapGen_plotFormatFromText, so DebugTools
%   % is no longer needed. A format that is wrong opens no figure

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% The inputs are read here, and not in an arguments block, because a plot
% format such as 'p' or 'f' would there be taken for the start of an option
% name. Everything before the first full option name is the older form.
optionNames = {'PlotFormat','FillFormat','FigNum'};
NoldInputs = numel(varargin);
for ith_input = 1:numel(varargin)
    thisInput = varargin{ith_input};
    if (ischar(thisInput) || isStringScalar(thisInput)) && any(strcmpi(thisInput,optionNames))
        NoldInputs = ith_input-1;
        break
    end
end
if NoldInputs>numel(optionNames)
    error('MapGen:plotPolytopes:tooManyInputs', ...
        'Too many inputs: expected polytopes, and at most a plot format, a fill format and a figure number.');
end
options = fcn_INTERNAL_readOptions(varargin{NoldInputs+1:end});

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.
for ith_input = 1:NoldInputs
    thisName = optionNames{ith_input};
    if ~isempty(varargin{ith_input})
        if ~isempty(options.(thisName))
            error('MapGen:plotPolytopes:bothForms', ...
                '%s was given twice, by position and as %s=... Give it once, as %s=...', thisName, thisName, thisName);
        end
        options.(thisName) = varargin{ith_input};
    end
end
plotFormat = options.PlotFormat;
fillFormat = options.FillFormat;
figNum     = options.FigNum;

%% Debugging and Input checks

% Fast mode, with a figure number of -1, only turns debugging off: this
% function's work is the plot, so it always plots
if isequal(figNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    figNum = []; % Use the current figure
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS");
    MATLABFLAG_MAPGEN_FLAG_DO_DEBUG = getenv("MATLABFLAG_MAPGEN_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_MAPGEN_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_MAPGEN_FLAG_DO_DEBUG);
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

% Set plotting defaults
if isempty(plotFormat)
    plotFormat = 'k';
end
if isempty(fillFormat)
    fillFormat = [0 0 0 0 0];
end

% Turn the plot format into a structure of plot properties
if ischar(plotFormat) && length(plotFormat)<=4 % Text
    finalPlotFormat = fcn_MapGen_plotFormatFromText(plotFormat, 'plotPolytopes');
elseif isnumeric(plotFormat)  % Numbers are a color
    finalPlotFormat = struct('Color',plotFormat);
elseif isstruct(plotFormat)  % Structures give properties
    finalPlotFormat = plotFormat;
else
    error('MapGen:plotPolytopes:badPlotFormat', ...
        'PlotFormat must be a text of 1 to 4 characters, such as ''b-'', a color as [red green blue], or a structure of plot properties.');
end

% Which figure to plot into?
flag_do_plots = 1; % This function always plots
if isempty(figNum)
    currentFigure = gcf;
    figNum = currentFigure.Number;
end


%% Solve for the Maxs and Mins
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Fill in the x and y data
polytope_plot_data_x = [];
polytope_plot_data_y = [];


for polys = 1:size(polytopes,2) % plot each polytope
    thisPolyXs = polytopes(polys).vertices(:,1);
    thisPolyYs = polytopes(polys).vertices(:,2);

    startPoint = [thisPolyXs(1) thisPolyYs(1)];
    endPoint   = [thisPolyXs(end) thisPolyYs(end)];

    diffDistance = sum((startPoint - endPoint).^2,2);

    % If distance between start/end are too large, repeat start at end to
    % "close off" the polytope
    if diffDistance>1000*eps
        thisPolyXsClosed = [thisPolyXs; thisPolyXs(1)];
        thisPolyYsClosed = [thisPolyYs; thisPolyYs(1)];

    else
        thisPolyXsClosed = thisPolyXs;
        thisPolyYsClosed = thisPolyYs; 
    end

    polytope_plot_data_x = [polytope_plot_data_x; thisPolyXsClosed; nan]; %#ok<AGROW>
    polytope_plot_data_y = [polytope_plot_data_y; thisPolyYsClosed; nan]; %#ok<AGROW>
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
if flag_do_plots


    % Check whether the figure already has data. The figure's current
    % axes are named by their handle from here on, so every call below
    % acts on this figure even if another figure becomes current
    figHandle = figure(figNum);
    axesHandle = figHandle.CurrentAxes;
    if isempty(axesHandle)
        axesHandle = axes(figHandle);
    end
    flag_rescale_axis = 0;
    if isempty(get(axesHandle,'UserData'))
        axis(axesHandle,'equal');
        flag_rescale_axis = 1; % Set to 1 to force rescaling
        plotFlags = struct;
        plotFlags.flagAlreadyPlotted = 1;
        set(axesHandle,'UserData',plotFlags)
    end

    hold(axesHandle,'on');
    axis(axesHandle,'equal');

    xlabel(axesHandle,'X [m]');
    ylabel(axesHandle,'Y [m]');

    % If plotting only one point, make sure point style is filled
    NplotPoints = length(polytope_plot_data_x(:,1));
    if NplotPoints==1 %#ok<ISCL>
        if ~isfield(plotFormat,'Marker') || strcmp(plotFormat.Marker,'none')
            finalPlotFormat.Marker = '.';
            finalPlotFormat.LineStyle = 'none';
        end
    end


    % Do plotting
    % Plot polytope as filled object, using 'fill'
    if fillFormat(1) == 1
        for polys = 1:size(polytopes,2)
            filler = fill(axesHandle, polytopes(polys).vertices(:,1)',polytopes(polys).vertices(:,2)',fillFormat(2:4));
            filler.FaceAlpha = polytopes(polys).cost;
            filler.HandleVisibility = 'off';
        end
    end


    % Plot polytope edges depending on line style
    h_plot = plot(axesHandle, polytope_plot_data_x,polytope_plot_data_y);
    list_fieldNames = fieldnames(finalPlotFormat);
    for ith_field = 1:length(list_fieldNames)
        thisField = list_fieldNames{ith_field};
        h_plot.(thisField) = finalPlotFormat.(thisField);
    end

    % Make axis slightly larger?
    if flag_rescale_axis
        drawnow;
        set(axesHandle,'XLimitMethod','padded')
        set(axesHandle,'YLimitMethod','padded')

        temp = axis(axesHandle);
        axis_range_x = temp(2)-temp(1);
        axis_range_y = temp(4)-temp(3);
        percent_larger = 0.3;
        axis(axesHandle, [temp(1)-percent_larger*axis_range_x, temp(2)+percent_larger*axis_range_x,  temp(3)-percent_larger*axis_range_y, temp(4)+percent_larger*axis_range_y]);
    end

    axis(axesHandle,'equal');
    axis(axesHandle,'tight');

end % Ends check if plotting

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

%% fcn_INTERNAL_readOptions
function options = fcn_INTERNAL_readOptions(options)
% Reads the options given by name. An option name that does not exist is an
% error.
arguments
    options.PlotFormat = []  % Text, color or structure; [] for a black line
    options.FillFormat = []  % [Y/N, R, G, B, alpha]; [] for no fill
    options.FigNum = []      % Figure to plot in; [] for the current one
end
end % Ends fcn_INTERNAL_readOptions
