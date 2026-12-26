function expandedPolytopes  = fcn_MapGen_polytopesExpandEvenly( polytopes, expansionDistance, figNum, options)
% fcn_MapGen_polytopesExpandEvenly
% Expands an obstacle out by expansionDistance on all sides: every edge
% moves outward by that distance, and the corners are where the moved edges
% meet. The corners keep their number and order. This function works as
% intended with convex polytopes.
%
% NOTE: a very sharp corner moves by much more than expansionDistance, since
% its two edges then meet far away.
% fcn_MapGen_polytopesExpandEvenlyForConcave cuts such corners off.
%
% NOTE: There can be counterintuitive behavior with non-convex polytopes
% that can be avoided by using fcn_MapGen_polytopesExpandEvenlyForConcave
% which implements MATLAB's polyshape object and polybuffer method (object
% function).
%
% FORMAT:
%
%     expandedPolytopes  = fcn_MapGen_polytopesExpandEvenly( polytopes, expansionDistance,(FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     polytopes: an array 'polytopes' type that stores the
%     polytopes to be expanded. Each polytope's fields are defined in
%     fcn_MapGen_polytopeFillEmptyPoly 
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
%     expandedPolytopes: an array of expanded polytopes, in same structure
%     style as input. Each polytope keeps its cost and its parent_poly_id
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopesFillFieldsFromVertices
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_polytopesExpandEvenly
% for a full test suite.
%
% This function was written on 2018_11_17, Adjusted example code on 2021_04_28 by Seth Tau, Rebased on 2021_06_26 by S. Brennan by Seth Tau
% Questions or comments? contact sbrennan@psu.edu and sat5340@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2018_11_17, Seth Tau
% - first write of script
% 
% 2021_04_28, Seth Tau
% - Adjusted example code ,
% 
% 2021_06_26 by Sean Brennan, sbrennan@psu.edu
% - Rebased code
% - Rewrote for clarity
% 
% 2021_07_06 by Sean Brennan, sbrennan@psu.edu
% - Vectorized plotting into array structure, to better support legends
%   % (rather than plotting all polytopes individually)
% 
% 2024_02_14 S.J. Harnett
% - Updated docstring comment to point to fcn_MapGen_polytopesExpandEvenlyForConcave
%    for non-convex obstacles
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% - fixed call to fcn_MapGen_polytopesFillFieldsFromVertices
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
% - Fixed bug where the polytope was scaled about its center, so that the
%   % sides of a long polytope moved by much less than expansionDistance.
%   % Every edge now moves outward by the whole distance (B015)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs without DebugTools: with MATLAB's own functions, and
%   % fcn_MapGen_checkPolytopes
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The obstacles keep their cost (B040, fixed in
%   % fcn_MapGen_polytopesFillFieldsFromVertices)
% - Expands every polytope of a column array; before, only the first
% - Accepts polytopes that lack some of the fields, such as stored map 8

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
    error('MapGen:polytopesExpandEvenly:bothForms', ...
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
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesExpandEvenly');

        % Check the expansionDistance input: one number, zero or more
        if ~isnumeric(expansionDistance) || ~isscalar(expansionDistance) || isnan(expansionDistance) || expansionDistance<0
            error('MapGen:polytopesExpandEvenly:badExpansionDistance', ...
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

expandedPolytopes = polytopes; % both structures will be the same size

for ith_poly = 1:numel(polytopes) % check each obstacle

    % Move every edge outward by the expansion distance
    expandedPolytopes(ith_poly).vertices = ...
        fcn_INTERNAL_moveEdgesOutward(polytopes(ith_poly).vertices, expansionDistance);

end

% fill in other fields from the vertices field, all polytopes at once: some
% may get fields that they did not have
expandedPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(expandedPolytopes,[], -1);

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

    % LineWidth = 2;
    % fcn_MapGen_OLD_plotPolytopes(polytopes,figNum,'r-',LineWidth);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (figNum)); 
    set(h_plot,'DisplayName','polytopes')

    % fcn_MapGen_OLD_plotPolytopes(expandedPolytopes,figNum,'b-',LineWidth,'square');
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(expandedPolytopes, (plotFormat), (fillFormat), (figNum)); 
    set(h_plot,'DisplayName','expandedPolytopes')

    legend(axesHandle,'Original','Expanded')
    box(axesHandle,'on')
    xlabel(axesHandle,'X Position')
    ylabel(axesHandle,'Y Position')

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

%% fcn_INTERNAL_moveEdgesOutward
function newVertices = fcn_INTERNAL_moveEdgesOutward(vertices, distance)
% Moves every edge of a polytope outward by the given distance, and returns
% the corners where the moved edges meet. The corners keep their number and
% their order; the first one is repeated at the end, as in the input.

corners = vertices(1:end-1,:);

% The direction of the edge that leaves each corner, with length 1. An edge
% of zero length (a corner listed twice) has no direction, so it takes that
% of the edge before it.
edgesOut = vertices(2:end,:) - corners;
edgeLengths = sqrt(sum(edgesOut.^2,2));
Ncorners = size(corners,1);
hasLength = edgeLengths>0;
if ~any(hasLength)
    error('MapGen:polytopesExpandEvenly:noSize','A polytope whose corners are all the same point cannot be expanded.');
end
directionsOut = edgesOut./edgeLengths;
lastGood = find(hasLength,1,'last');
for ith_corner = 1:Ncorners
    if hasLength(ith_corner)
        lastGood = ith_corner;
    else
        directionsOut(ith_corner,:) = directionsOut(lastGood,:);
    end
end

% The outward direction is to the right of each edge if the corners are
% listed counter-clockwise (positive area), and to the left if clockwise
doubleArea = sum(corners(:,1).*vertices(2:end,2) - vertices(2:end,1).*corners(:,2));
turnSign = 1;
if doubleArea<0
    turnSign = -1;
end
outwardAfter  = turnSign*[directionsOut(:,2) -directionsOut(:,1)]; % of the edge after each corner
outwardBefore = outwardAfter([end 1:end-1],:);                     % of the edge before it

% Two edges, each moved outward by the distance, meet at this new corner
cornerMoves = distance*(outwardBefore+outwardAfter)./(1+sum(outwardBefore.*outwardAfter,2));
newCorners = corners + cornerMoves;
newVertices = [newCorners; newCorners(1,:)];
end % Ends fcn_INTERNAL_moveEdgesOutward

