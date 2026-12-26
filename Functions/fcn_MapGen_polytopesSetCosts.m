function polytopesWithNewCost = fcn_MapGen_polytopesSetCosts(polytopes, desiredCost, figNum, options)
% fcn_MapGen_polytopesSetCosts
% sets the cost of all obstacles in a field to a desired cost value
%
% FORMAT:
%
%      polytopesWithNewCost = fcn_MapGen_polytopesSetCosts(polytopes, desiredCost, (FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
% POLYTOPES: a 1-by-n seven field structure of shrunken polytopes,
% where n <= number of polytopes with fields:
%   vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%     the number of the individual polytope vertices
%   xv: a 1-by-m vector of vertice x-coordinates
%   yv: a 1-by-m vector of vertice y-coordinates
%   distances: a 1-by-m vector of perimeter distances from one point to the
%     next point, distances(i) = distance from vertices(i) to vertices(i+1)
%   mean: centroid xy coordinate of the polytope
%   area: area of the polytope
%
%      desiredCost: value of cost of polytope traversal in fraction above free space traversal cost
%      i.e. a desiredCost of 0.2 means the traversal cost of crossing a polytope is 1.2 times harder
%      than traversing free space outside of polytopes
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
% polytopesWithNewCost: a new polytope structure containing the same polytopes, with their costs
%   modified accordingly
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% For additional examples, see: script_test_fcn_MapGen_polytopesSetCosts.m
%
% This function was written in 2022_05 by Steve Harentt
% Questions or comments? sjh6473@psu.edu or sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_16 by Sean Brennan 
% - changed function name to
%   % fcn_MapGen_polytopesSetCosts from fcn_polytope_editing_set_all_costs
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
% - Checks its inputs without DebugTools: with MATLAB's own functions, and
%   % fcn_MapGen_checkPolytopes
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - With a figure number, plots the polytopes, shaded by their cost. Before,
%   % the figure was only cleared

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - it may be possible to speed this up with setfield() or extract field instead of a loop
% - a good feature to add would be to allow for specification of a mean and standard deviation
%    of costs so that a cost distribution can be applied instead of a fixed uniform cost



% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    desiredCost
    figNum = []            % OLD positional last input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesSetCosts:bothForms', ...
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

        % Check the polytopes input
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesSetCosts');

        % Check the desiredCost input: one number, zero or more
        if ~isnumeric(desiredCost) || ~isscalar(desiredCost) || isnan(desiredCost) || desiredCost<0
            error('MapGen:polytopesSetCosts:badDesiredCost', ...
                'desiredCost must be one number, zero or more.');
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

for poly_idx = 1:length(polytopes)
    polytopes(poly_idx).cost = desiredCost;
end
polytopesWithNewCost = polytopes;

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

    % The polytopes, shaded by cost: the higher the cost, the darker. The
    % shade must be from 0 to 1, but a cost can be more
    if ~isempty(polytopesWithNewCost)
        polytopesToPlot = polytopesWithNewCost;
        [polytopesToPlot.cost] = deal(min(1,desiredCost));
        plotFormat.LineWidth = 2;
        plotFormat.LineStyle = '-';
        plotFormat.Color = [0 0 0];
        fillFormat = [1 0 0 0 0.5];
        fcn_MapGen_plotPolytopes(polytopesToPlot, (plotFormat), (fillFormat), (figNum));
        title(figHandle.CurrentAxes, sprintf('All costs: %g', desiredCost));
    end

end % Ends the flag_do_plot if statement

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


