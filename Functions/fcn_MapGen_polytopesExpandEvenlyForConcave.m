function expandedPolytopes = fcn_MapGen_polytopesExpandEvenlyForConcave(polytopes, expansionDistance, figNum, options)

% fcn_MapGen_polytopesExpandEvenlyForConcave
% Expands an obstacle out by expansionDistance on all sides using matlab's polyshape object
% and the polybuffer object function (method). The utility of this is that this
% method is compatible with nonconvex polytopes while the implementation of
% fcn_MapGen_polytopesExpandEvenly is not.
%
% FORMAT:
%
%    expandedPolytopes = fcn_MapGen_polytopesExpandEvenlyForConcave(polytopes, expansionDistance,(FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     polytopes: the structure of 'polytopes' type that stores the
%     polytopes to be expanded
%
%     expansionDistance: distance to expand the obstacle
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     expandedPolytopes: structure of expanded polytopes. Each keeps its
%     cost and its parent_poly_id. If an obstacle grows around a free space
%     and closes it in, the hole is filled, since a polytope cannot have a
%     hole. A warning says so, with the identifier
%     MapGen:polytopesExpandEvenlyForConcave:holeFilled
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopesFillFieldsFromVertices
%     fcn_MapGen_plotPolytopes
%     MATLAB's polyshape object and polybuffer object function (method)
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_polytopesExpandEvenlyForConcave
% for a full test suite.
%
% This function was written 5 Feb. 2024 by Steve Harnett
% Questions or comments? contact sjharnett@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2024_02_05, Steve Harnett
% - first write of script
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_16 by Sean Brennan, sbrennan@psu.edu
% - cleaned up header comments
% - replaced exp_dist with expansionDistance
% - changed plotPolytopes to new format
% - turned on fast mode on sub-function calls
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
% - The obstacles keep their cost, and any other field that does not depend
%   % on the corners. Before, only the corners were passed on (B040)
% - A hole that closes inside a growing obstacle is filled, with a warning.
%   % Before, all fields of that obstacle were NaN
% - An empty array of polytopes gives an empty array, not an error
% - A polytope without any area gives an error that says so

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.



% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    expansionDistance
    figNum = []            % OLD positional last input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesExpandEvenlyForConcave:bothForms', ...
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
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesExpandEvenlyForConcave');

        % Check the expansionDistance input: one number, zero or more
        if ~isnumeric(expansionDistance) || ~isscalar(expansionDistance) || isnan(expansionDistance) || expansionDistance<0
            error('MapGen:polytopesExpandEvenlyForConcave:badExpansionDistance', ...
                'expansionDistance must be one number, zero or more.');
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

expandedPolytopes = polytopes; % keeps the cost and all else that does not depend on the corners
for p = 1:numel(polytopes)
    this_polytope = polytopes(p); % look at one polytope
    this_polyshape = polyshape(this_polytope.vertices); % convert it to matlab polyshape
    scaled_polyshape = polybuffer(this_polyshape,expansionDistance,'JointType','miter','MiterLimit',2); % use polyshape to enlarge it by a buffer
    if scaled_polyshape.NumHoles>0
        warning('MapGen:polytopesExpandEvenlyForConcave:holeFilled', ...
            'Polytope %.0f closed in a free space while it grew. The hole is filled.', p);
        scaled_polyshape = rmholes(scaled_polyshape);
    end
    if 1~=scaled_polyshape.NumRegions
        error('MapGen:polytopesExpandEvenlyForConcave:notOnePiece', ...
            'Polytope %.0f cannot be expanded: its corners enclose %.0f separate areas, not one.', p, scaled_polyshape.NumRegions);
    end
    new_vertices = scaled_polyshape.Vertices; % extract the vertices from the polyshape
    new_vertices = [new_vertices; new_vertices(1,:)]; %#ok<AGROW> % duplicate first vertex at end of array
    expandedPolytopes(p).vertices = new_vertices; % store vertices in expanded poly struct array
end
expandedPolytopes= fcn_MapGen_polytopesFillFieldsFromVertices(expandedPolytopes,1, -1); % fill polytopes from vertices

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
    axesHandle = figHandle.CurrentAxes; % uses the axes already there, if any
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end

    % LineWidth = 2;
    % fcn_MapGen_OLD_plotPolytopes(polytopes,figNum,'r-',LineWidth);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>

    % fcn_MapGen_OLD_plotPolytopes(expandedPolytopes,figNum,'b-',LineWidth,'square');
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(expandedPolytopes, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>
    legend(axesHandle,'Original','Expanded')
    box(axesHandle,'on')
    xlabel(axesHandle,'X Position')
    ylabel(axesHandle,'Y Position')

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


