function [shrunkPolytope, newVertices, newProjectionVectors, cutDistance] = ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    oldInput3,...
    oldInput4,...
    oldInput5,...
    oldInput6,...
    options)
% fcn_MapGen_polytopeShrinkEvenly cuts edges off the polytopes
% Each edge is cut so that the entire polytope is trimmed exactly the same
% amount from each edge. Uses the vertex skeleton method.
%
% This is implemented in three steps:
% 1. Calculate the polytope skeleton, or use the skeleton if the user
% provides this as inputs.
%
% 2. Using the cut distance, find the template that is less than or equal
% to the cut distance. If less, then calculate the additional cut and
% project the verticies to their new points based on residual cut.
%
% 3. Convert the resulting verticies into the standard polytope form.
%
% The skeleton comes from the VertexSkeleton library, in one of two ways
% (see SkeletonMethod below).
%
% FORMAT:
%
% [shrunkPolytope, (newVertices, newProjectionVectors, cutDistance)] = ...
%     fcn_MapGen_polytopeShrinkEvenly(...
%     unshrunkPolytope,...
%     edgeCut,...
%     (SkeletonMethod=skeletonMethod),...
%     (PrecalcVertices=precalcVertices),...
%     (PrecalcProjectionVectors=precalcProjectionVectors),...
%     (PrecalcCutDistance=precalcCutDistance),...
%     (FigNum=figNum))
%
% The older form, with the options by position, still works. It is kept for
% existing code, and will be removed some day. Its allowed calls are:
%     (unshrunkPolytope, edgeCut)
%     (unshrunkPolytope, edgeCut, figNum)
%     (unshrunkPolytope, edgeCut, precalcVertices, precalcProjectionVectors, precalcCutDistance)
%     (unshrunkPolytope, edgeCut, precalcVertices, precalcProjectionVectors, precalcCutDistance, figNum)
%
% INPUTS:
%
%     unshrunkPolytope: one polytope, with fields as defined in
%     fcn_MapGen_polytopeFillEmptyPoly
%
%     edgeCut: desired cut distance from each edge, zero or more
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%    SkeletonMethod: which skeleton to use, as text:
%
%      'convex' (default): for convex polytopes only. Always gives exactly
%      one polytope back. If the cut is so deep that nothing is left, or
%      only a line, its corners are NaN and its area is 0. Repeated corners
%      and extra corners on a straight side are left out, and corners listed
%      clockwise are turned around. A polytope with an inward corner is an
%      error, MapGen:polytopeShrinkEvenly:notConvex: use 'nonconvex'.
%
%      'nonconvex': for any simple outline, also with inward corners, for
%      which it is several times slower. NOTE that the number of polytopes
%      given back can change:
%        - SPLIT: where a narrow part closes, one polytope becomes two or
%          more. They are given back as a 1-by-N structure array.
%        - VANISH: if nothing is left, the result is a 1-by-0 structure
%          array (check it with isempty), not a polytope of NaN values.
%        - HOLES: MapGen's polytopes cannot hold a hole. If unshrunkPolytope
%          has a field holes (see fcn_VSkel_polytopeShrinkFromEdges_fast),
%          the holes are used in the shrinking. If any piece that is left
%          still has a hole, this is an error, so that no hole is lost
%          silently. An unshrunkPolytope without holes never gives one.
%        - ALMOST SYMMETRIC: for a few outlines that are symmetric to about
%          1e-11 of their size, the library finds no skeleton. The corners
%          are then moved by 1e-9 of the size, and it is tried again, so the
%          result is right to about that much. This needs VertexSkeleton
%          release VSkel_2026_12_26 or newer: older ones can run forever.
%
%    PrecalcVertices, PrecalcProjectionVectors, PrecalcCutDistance: the
%    skeleton, which is the 2nd, 3rd and 4th output of an earlier call for
%    the same polytope and the same SkeletonMethod. Used to speed up code,
%    since the skeleton is by far the slowest part and only needs to be
%    calculated once per polytope. If PrecalcVertices is empty, the skeleton
%    is calculated.
%
%    FigNum: a figure number to plot results. If set to -1, skips any
%    input checking or debugging, no figures will be generated, and sets
%    up code to maximize speed. Default is [] (no figure).
%
% OUTPUTS:
%
%    shrunkPolytope: a shrunken version of the input polytope, where the
%    shrinkage is equally cut from all sides of the polytope. Note: the
%    number of vertices may change due to the cutting process. For
%    'nonconvex' there can be several polytopes, or none: see above. Fields
%    that MapGen does not know are copied from the input to each, and so are
%    its cost and parent_poly_id. Only a polytope without a cost gets a
%    random one; for the others, no random numbers are used.
%
%    [newVertices, newProjectionVectors, cutDistance]: the skeleton, to be
%    given back in on the next call for the same polytope.
%
%      For 'convex', with M depths:
%        newVertices: a 1-by-M cell array with the corners at each depth,
%        the first corner repeated at the end
%        newProjectionVectors: a 1-by-M cell array with how far, and in
%        which direction, each of these corners moves for a cut of 1
%        cutDistance: an M-by-1 list of the depths, starting at 0. The last
%        one is the depth where nothing is left: a point, or a line. (For a
%        line, the last two depths are the same: first the line, then its
%        middle.)
%
%      For 'nonconvex':
%        newVertices: the structure vertexSkeleton of the VertexSkeleton
%        library (see fcn_VSkel_polytopeFindVertexSkeleton). For a convex
%        polytope, the fields that are there for debugging only are zeros
%        newProjectionVectors: empty, since that structure holds them
%        cutDistance: an M-by-1 list of the depths, starting at 0
%
% DEPENDENCIES:
%
%     fcn_VSkel_polytopeFindVertexSkeleton_2DConvex (VertexSkeleton library)
%     fcn_VSkel_polytopeFindVertexSkeleton          (VertexSkeleton library)
%     fcn_VSkel_polytopeShrinkFromEdges_fast        (VertexSkeleton library)
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopesFillFieldsFromVertices
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
%     % A bar with a narrow middle splits in two
%     bar = fcn_MapGen_polytopeFillEmptyPoly(-1);
%     bar.vertices = [0 0; 2 0; 2 0.8; 3 0.8; 3 0; 5 0; 5 2; 3 2; 3 1.2; 2 1.2; 2 2; 0 2; 0 0];
%     bar = fcn_MapGen_polytopesFillFieldsFromVertices(bar, 1, -1);
%     pieces = fcn_MapGen_polytopeShrinkEvenly(bar, 0.3, SkeletonMethod='nonconvex');
%
% For additional examples, see: script_test_fcn_MapGen_polytopeShrinkEvenly
%
% This function was written on 2021_08_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2021_08_02 by Sean Brennan, sbrennan@psu.edu
% - first write of code
%
% 2022_02_13 by Sean Brennan, sbrennan@psu.edu
% - supress MATLAB's warning about flags
%
% 2023_01_15 by Sean Brennan, sbrennan@psu.edu
% - clean up comments
%
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
%
% 2025_07_29 by Sean Brennan, sbrennan@psu.edu
% - added test script
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
% - Fixed bug where preallocation of polytope structure was producing
%   % dissimilar structure fields
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Header names VertexSkeleton as the maintained version of this code
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The skeleton now comes from the VertexSkeleton library, not from
%   % MapGen's older copy. The results are the same
% - New option SkeletonMethod: 'nonconvex' also shrinks polytopes with
%   % inward corners, which can split
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In the 'convex' method (B038, B042)
%   % * extra corners on a side, repeated corners and clockwise corners work
%   % * a shape that shrinks to a line is gone at that depth. Before, the
%   %   % line went on shrinking, and the last depth was too large
%   % * an inward corner, or an outline that crosses itself, gives an error
%   %   % that says what to do
% - In both methods
%   % * right angles in a turned polytope no longer stop the function at
%   %   % random, because of rounding ('convex' only)
%   % * polytopes that are very small, very large, or far from the origin
%   %   % (such as UTM meters) work. Some gave errors, wrong shapes, or ran
%   %   % forever
%   % * an outline without its first corner repeated at the end works
%   % * a cut given as a whole-number type (int8, ...) no longer rounds the
%   %   % corners
% - 'nonconvex' leaves out pieces with practically no area, and uses the
%   % skeleton of the 'convex' method for convex polytopes, since the
%   % library's other one can run forever for almost regular shapes
% - The cost and parent_poly_id of the polytope are kept (B040), and no
%   % random numbers are used if it has a cost
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 'nonconvex' no longer runs forever for almost symmetric outlines, with
%   % VertexSkeleton release VSkel_2026_12_26 (B055). Where that release stops
%   % with an error instead, the corners are moved a tiny bit for a second try

% TO-DO:
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    unshrunkPolytope
    edgeCut
    oldInput3 = []                         % OLD positional form: figNum (3 inputs) or precalcVertices (5 or 6)
    oldInput4 = []                         % OLD positional form: precalcProjectionVectors
    oldInput5 = []                         % OLD positional form: precalcCutDistance
    oldInput6 = []                         % OLD positional form: figNum (6 inputs)
    options.SkeletonMethod = 'convex'      % 'convex' or 'nonconvex'
    options.PrecalcVertices = []           % Skeleton of an earlier call, its 2nd output
    options.PrecalcProjectionVectors = []  % Skeleton of an earlier call, its 3rd output
    options.PrecalcCutDistance = []        % Skeleton of an earlier call, its 4th output
    options.FigNum = []                    % Figure to plot in; [] for none, -1 for fast mode
end

% Read the older form. What the 3rd input means depends on how many inputs
% there are. (nargin counts only the inputs given by position.)
figNum = [];
precalcVertices = [];
precalcProjectionVectors = [];
precalcCutDistance = [];
switch nargin
    case 3
        figNum = oldInput3;
    case 4
        error('MapGen:polytopeShrinkEvenly:badNumberOfInputs', ...
            'Incorrect number of input arguments: a skeleton given by position needs all three of its parts.');
    case 5
        precalcVertices = oldInput3;
        precalcProjectionVectors = oldInput4;
        precalcCutDistance = oldInput5;
    case 6
        precalcVertices = oldInput3;
        precalcProjectionVectors = oldInput4;
        precalcCutDistance = oldInput5;
        figNum = oldInput6;
end

% Merge the two forms: use whichever was given. Giving both is an error
figNum                   = fcn_INTERNAL_mergeInput(figNum,                   options.FigNum,                   'FigNum');
precalcVertices          = fcn_INTERNAL_mergeInput(precalcVertices,          options.PrecalcVertices,          'PrecalcVertices');
precalcProjectionVectors = fcn_INTERNAL_mergeInput(precalcProjectionVectors, options.PrecalcProjectionVectors, 'PrecalcProjectionVectors');
precalcCutDistance       = fcn_INTERNAL_mergeInput(precalcCutDistance,       options.PrecalcCutDistance,       'PrecalcCutDistance');

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0;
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

        % Check the unshrunkPolytope input
        fcn_MapGen_checkPolytopes(unshrunkPolytope, 'polytopeShrinkEvenly');

        % Check the edgeCut input: 1 number, zero or more
        if ~isnumeric(edgeCut) || ~isscalar(edgeCut) || ~isreal(edgeCut) || isnan(edgeCut) || edgeCut<0
            error('MapGen:polytopeShrinkEvenly:badEdgeCut', ...
                'edgeCut must be 1 number, zero or more.');
        end

    end
end

% A cut of a whole-number type would round the corners
edgeCut = double(edgeCut);

% The checks below also run in fast mode, since they take almost no time
if ~isscalar(unshrunkPolytope)
    error('MapGen:polytopeShrinkEvenly:badUnshrunkPolytope', ...
        'unshrunkPolytope must be 1 polytope, but there are %.0f. Was polytopeShrinkEvenly called when polytopesShrinkEvenly was intended?', numel(unshrunkPolytope));
end

% Which skeleton?
if strcmpi(options.SkeletonMethod,'convex')
    flagUseConvexMethod = true;
elseif strcmpi(options.SkeletonMethod,'nonconvex')
    flagUseConvexMethod = false;
else
    error('MapGen:polytopeShrinkEvenly:badSkeletonMethod', ...
        'SkeletonMethod must be ''convex'' or ''nonconvex''.');
end

% Does user want to input skeleton values?
flag_use_user_skeleton = ~isempty(precalcVertices);
if flag_use_user_skeleton
    fcn_INTERNAL_checkSkeleton(precalcVertices, precalcProjectionVectors, precalcCutDistance, flagUseConvexMethod);
elseif ~isempty(options.PrecalcProjectionVectors) || ~isempty(options.PrecalcCutDistance)
    error('MapGen:polytopeShrinkEvenly:badSkeleton', ...
        'Part of a skeleton was given, but not PrecalcVertices.');
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is no plotting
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flagUseConvexMethod

    %% STEP 1. Calculate the polytope skeleton,
    % or use the skeleton if the user provides this as inputs.
    if flag_use_user_skeleton
        newVertices          = precalcVertices;
        newProjectionVectors = precalcProjectionVectors;
        cutDistance          = precalcCutDistance;
    else
        [newVertices, newProjectionVectors, cutDistance] = ...
            fcn_INTERNAL_findConvexSkeleton(unshrunkPolytope.vertices);
    end

    %% STEP 2. Using the cut distance, find the template
    % We want to use the one that is less than or equal to the cut distance. If
    % less, then calculate the additional cut and project the verticies to
    % their new points based on residual cut.

    % Find the shape that is less than or equal to the cut, within the
    % rounding of the depths and of the coordinates
    roundoff = max(1e-13*cutDistance(end), 10*eps(max(abs(newVertices{1}),[],'all')));
    shape_index = find(cutDistance<=edgeCut+roundoff,1,'last');

    % Grab vertices to start from, cut to start from
    template_vertices = newVertices{shape_index};
    template_start_cut = cutDistance(shape_index);

    if shape_index==numel(newVertices)
        % At the last depth nothing is left, and nothing moves any more
        final_vertices = template_vertices;
    else
        % Calculate projection distance
        additional_cutDistance = max(0, edgeCut - template_start_cut);

        % Determine final vertices
        final_vertices = template_vertices + newProjectionVectors{shape_index}*additional_cutDistance;

        % If the cut ends just as corners meet, the same corner can be there
        % twice, which would make all corners NaN below
        final_vertices = fcn_INTERNAL_mergeMetCorners(final_vertices);
    end

    %% STEP 3. Convert the resulting verticies into the standard polytope form
    shrunkPolytope = unshrunkPolytope;
    shrunkPolytope.vertices = final_vertices;

    % fill in other fields from the vertices field
    shrunkPolytope = fcn_INTERNAL_fillFields(shrunkPolytope, []);

else

    % STEP 1. Calculate the polytope skeleton, if it is not given
    if ~flag_use_user_skeleton
        [precalcCutDistance, precalcVertices] = fcn_INTERNAL_findNonconvexSkeleton(unshrunkPolytope);
    end

    % STEP 2 is done by the VertexSkeleton library, which gives back only
    % the corners of each piece
    [pieces, cutDistance, newVertices] = fcn_VSkel_polytopeShrinkFromEdges_fast(...
        unshrunkPolytope, edgeCut, CutDistance=precalcCutDistance, VertexSkeleton=precalcVertices);
    newProjectionVectors = [];

    % A polytope has no place for a hole, and its area would be wrong
    if isfield(pieces,'holes') && any(~cellfun(@isempty,{pieces.holes}))
        error('MapGen:polytopeShrinkEvenly:pieceHasHoles', ...
            ['After this cut, %.0f of the %.0f pieces have a hole, which a MapGen polytope cannot hold. ' ...
            'Use fcn_VSkel_polytopeShrinkFromEdges_fast, which gives the holes back.'], ...
            sum(~cellfun(@isempty,{pieces.holes})), numel(pieces));
    end

    % Where a cut ends just as corners meet, a piece has the same corner
    % twice. Merge these, since a repeated corner would make all its corners
    % NaN below. A piece with fewer than 3 corners left, or with practically
    % no area, has vanished.
    pieces = fcn_INTERNAL_mergeRepeatedCorners(pieces, unshrunkPolytope.vertices);

    % STEP 3. Convert each piece into the standard polytope form, starting
    % from a copy of the input
    shrunkPolytope = repmat(unshrunkPolytope, 1, max(1,numel(pieces)));
    if isempty(pieces)
        % Nothing is left: a triangle stands in while the fields are filled,
        % so that an empty result has the same fields as any other
        shrunkPolytope.vertices = [0 0; 1 0; 0 1; 0 0];
    else
        [shrunkPolytope.vertices] = pieces.vertices;
    end
    if isfield(shrunkPolytope,'holes')
        [shrunkPolytope.holes] = deal({}); % the input's holes are now part of the outline
    end

    % fill in other fields from the vertices field. The 1 says that inward
    % corners are allowed
    shrunkPolytope = fcn_INTERNAL_fillFields(shrunkPolytope, 1);
    shrunkPolytope = shrunkPolytope(1,1:numel(pieces));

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
    % Add to what is in the figure, so that repeated cuts can be compared
    figHandle = figure(figNum);
    axesHandle = figHandle.CurrentAxes;
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    grid(axesHandle,'on');
    hold(axesHandle,'on');
    axis(axesHandle,'equal');

    % Plot the input unshrunkPolytope in red
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(unshrunkPolytope, (plotFormat), (fillFormat), (figNum));
    set(h_plot,'DisplayName','Input: unshrunkPolytope');

    % plot the output polytopes, if any are left, in blue
    if ~isempty(shrunkPolytope)
        plotFormat.Color = [0 0 1];
        h_plot = fcn_MapGen_plotPolytopes(shrunkPolytope, (plotFormat), (fillFormat), (figNum));
        set(h_plot,'DisplayName','Output: shrunkPolytope');
    end

    legend(axesHandle,'Interpreter','none','Location','best');

end % Ends the flag_do_plots if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends function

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

%% fcn_INTERNAL_mergeInput
function mergedValue = fcn_INTERNAL_mergeInput(valueByPosition, valueByName, optionName)
% Merges an input given by position (the older form) with the same input
% given by name. An empty one counts as not given.
if isempty(valueByPosition)
    mergedValue = valueByName;
elseif isempty(valueByName)
    mergedValue = valueByPosition;
else
    error('MapGen:polytopeShrinkEvenly:bothForms', ...
        '%s was given twice, by position and as %s=... Give it once, as %s=...', optionName, optionName, optionName);
end
end % Ends fcn_INTERNAL_mergeInput

%% fcn_INTERNAL_fillFields
function polytopes = fcn_INTERNAL_fillFields(polytopes, isNonconvex)
% Fills in the fields that follow from the vertices. The filling function
% makes a random number for each polytope, also if it has a cost. A seed
% leaves MATLAB's own random numbers alone; the costs are then put back.
if isfield(polytopes,'cost') && ~any(cellfun(@isempty,{polytopes.cost}))
    costs = {polytopes.cost};
    polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, isNonconvex, -1, CostSeed=0);
    [polytopes.cost] = costs{:};
else
    polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, isNonconvex, -1);
end
end % Ends fcn_INTERNAL_fillFields

%% fcn_INTERNAL_findConvexSkeleton
function [newVertices, newProjectionVectors, cutDistance, flagIsConvex] = fcn_INTERNAL_findConvexSkeleton(vertices)
% Calculates the skeleton of a convex polytope with the VertexSkeleton
% library, after cleaning the corners, since the library expects each corner
% to be a real one, with all of them counter-clockwise. If the polytope is
% not convex, this is an error, unless flagIsConvex is asked for: that is
% then false, and there is no skeleton.
flagIsConvex = true;

if any(isinf(vertices),'all')
    error('MapGen:polytopeShrinkEvenly:badVertices', ...
        'A corner of the polytope is infinite.');
end

[corners, flagChanged] = fcn_INTERNAL_cleanCorners(vertices);
if size(corners,1)<3
    % Nothing to shrink: NaN corners, a point, or a line
    middle = mean(corners,1);
    newVertices = {[middle; middle]};
    newProjectionVectors = {zeros(2,2)};
    cutDistance = 0;
    return
end

% Is it convex? Then every corner turns left, and all the turns together are
% one full turn. (An outline that crosses itself, like a five-pointed star,
% can turn left at every corner too, but it turns around more than once.)
[turnCross, turnDot] = fcn_INTERNAL_cornerTurns(corners);
if any(turnCross<=0) || sum(atan2(turnCross,turnDot))>3*pi
    if nargout>3
        flagIsConvex = false;
        newVertices = {}; newProjectionVectors = {}; cutDistance = [];
        return
    end
    error('MapGen:polytopeShrinkEvenly:notConvex', ...
        ['The polytope is not convex: it has a corner that points inward, or its outline crosses itself. ' ...
        'The default SkeletonMethod=''convex'' cannot shrink it. Use SkeletonMethod=''nonconvex''.']);
end

% With clean corners, use the outline as it was given, to the last digit
if flagChanged
    outline = [corners; corners(1,:)];
else
    outline = vertices;
end

% The library compares lengths with fixed numbers, about 2e-11. For a
% polytope that is very small, or has large coordinates (whose rounding is
% larger than that), it can merge the wrong corners, or stop. Such a polytope
% is moved to the origin and scaled to a size of 1
polytopeSize = max(max(corners,[],1) - min(corners,[],1));
flagScale = polytopeSize<1e-3 || max(abs(corners),[],'all')>50;
if flagScale
    origin = outline(1,:);
    scaledOutline = (outline-origin)/polytopeSize;
else
    scaledOutline = outline;
end
[newVertices, newProjectionVectors, cutDistance, flagTurned] = fcn_INTERNAL_callConvexLibrary(scaledOutline);

% A shape that shrinks to a line (3 rows: both ends, and the first again) is
% gone at that depth. The library lets the line go on shrinking to its
% middle, as if that took more cutting. (VertexSkeleton release
% VSkel_2026_12_16b; with a later release that does not, this changes nothing)
if numel(newVertices)>1 && size(newVertices{end-1},1)==3
    cutDistance(end) = cutDistance(end-1);
    newProjectionVectors{end-1} = zeros(3,2);
end

% Back to the size and place of the polytope
if flagScale
    newVertices = cellfun(@(rows) rows*polytopeSize+origin, newVertices, 'UniformOutput',false);
    cutDistance = cutDistance*polytopeSize;
end
if flagTurned || flagScale
    newVertices{1} = outline; % without the rounding
end
end % Ends fcn_INTERNAL_findConvexSkeleton

%% fcn_INTERNAL_callConvexLibrary
function [newVertices, newProjectionVectors, cutDistance, flagTurned] = fcn_INTERNAL_callConvexLibrary(outline)
% Calls the VertexSkeleton library for a convex outline with clean corners.
%
% The library finds the angle of a corner with asin and acos. At a right
% angle, or a nearly straight corner, rounding can make their input a little
% larger than 1. The angle is then a complex number, and the library stops,
% or gives complex corners. Whether that happens depends on how the outline
% is turned. So, if it does, the outline is turned about the origin, and the
% result is turned back. (VertexSkeleton release VSkel_2026_12_16b)
%
% It can also stop if corners that should meet at one depth do not, because
% the rounding of the coordinates is large (UTM meters). For the library,
% "at one depth" is within 2e-11, so after every 10 tries the outline is also
% made 10 times smaller, which makes that a larger part of its size.
Ntries = 50;
for ith_try = 0:Ntries
    turnAngle = 0.7*ith_try; % radians. No two of these turn it the same way
    resize = 10^-floor(ith_try/10);
    rotation = resize*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)];
    flagTurned = ith_try>0;
    turnedOutline = outline;
    if flagTurned
        turnedOutline = outline*rotation;
    end

    % Will it happen at the first corners? The same steps as in the library
    sides = diff(turnedOutline,1,1);
    sides = sides./(sum(sides.^2,2).^0.5);
    sidesBefore = sides([end 1:end-1],:);
    if any(abs(sidesBefore(:,1).*sides(:,2)-sidesBefore(:,2).*sides(:,1))>1) || any(abs(dot(sidesBefore,sides,2))>1)
        lastError = MException('MapGen:polytopeShrinkEvenly:noSkeleton','The skeleton could not be calculated.');
        continue
    end

    % It can also happen at a deeper depth. Any error here is one of rounding,
    % since the outline was checked before
    try
        [newVertices, newProjectionVectors, cutDistance] = ...
            fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(turnedOutline, -1);
    catch ME
        lastError = ME;
        continue
    end
    if isreal(cutDistance) && all(cellfun(@isreal,newVertices)) && all(cellfun(@isreal,newProjectionVectors))
        if flagTurned
            newVertices          = cellfun(@(rows) rows*rotation'/resize^2, newVertices, 'UniformOutput',false);
            newProjectionVectors = cellfun(@(rows) rows*rotation'/resize, newProjectionVectors, 'UniformOutput',false);
            cutDistance          = cutDistance/resize;
        end
        return
    end
    lastError = MException('MapGen:polytopeShrinkEvenly:noSkeleton','The skeleton could not be calculated.');
end
rethrow(lastError);
end % Ends fcn_INTERNAL_callConvexLibrary

%% fcn_INTERNAL_findNonconvexSkeleton
function [cutDistance, vertexSkeleton] = fcn_INTERNAL_findNonconvexSkeleton(polytope)
% Calculates the skeleton of any simple outline, with its holes if it has
% the field holes, with the VertexSkeleton library.
flagHasHoles = isfield(polytope,'holes') && ~isempty(polytope.holes);

% Convex outlines do not need the library's function for any outline, which is
% slower, and which can fail for almost regular shapes (see below)
if ~flagHasHoles
    [corners, directions, cutDistance, flagIsConvex] = fcn_INTERNAL_findConvexSkeleton(polytope.vertices);
    if flagIsConvex
        vertexSkeleton = fcn_INTERNAL_convertSkeleton(corners, directions, cutDistance);
        return
    end
end

% The others are moved to the origin and scaled to a size of 1000
outline = polytope.vertices;
origin = outline(1,:);
scale = max(max(outline,[],1) - min(outline,[],1))/1000;
if all(abs(outline(end,:)-origin)<=max(1e-9*scale, 10*eps(max(abs(outline),[],'all'))))
    outline(end,:) = [];
end
outline = [outline; origin]; % closed, also if the first corner was not repeated
loops = (outline-origin)/scale;
if flagHasHoles
    loops = [{loops} cellfun(@(hole) (hole-origin)/scale, reshape(polytope.holes,1,[]), 'UniformOutput',false)];
end
[cutDistance, vertexSkeleton] = fcn_INTERNAL_callNonconvexLibrary(loops);

% Back to the size and place of the polytope
cutDistance = cutDistance*scale;
for ith_depth = 1:numel(vertexSkeleton)
    for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
        piece = vertexSkeleton(ith_depth).polytope(ith_piece);
        piece.Vertices            = piece.Vertices*scale+origin;
        piece.intersection_points = piece.intersection_points*scale+origin;
        piece.min_cut             = piece.min_cut*scale;
        vertexSkeleton(ith_depth).polytope(ith_piece) = piece;
    end
end
end % Ends fcn_INTERNAL_findNonconvexSkeleton

%% fcn_INTERNAL_callNonconvexLibrary
function [cutDistance, vertexSkeleton] = fcn_INTERNAL_callNonconvexLibrary(loops)
% Calls the VertexSkeleton library for outlines of size 1000. In an outline
% that is symmetric to about 1e-11 of its size, corners that should meet at
% one depth meet at almost the same one. For a few of these, the library
% (release VSkel_2026_12_26) finds no next event, and says so with an error.
% Turning or resizing the outline does not help. Moving the corners by 1e-9 of
% its size does: it cured all 264 of these cases in a test of 3600 outlines.
% The pattern of the moves is fixed, so the same outline always gives the same
% result, and no random numbers are used.
try
    [cutDistance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, -1);
    return
catch ME
    lastError = ME;
end

if ~iscell(loops)
    loops = {loops};
end
for thisMove = [1e-6 1e-5 1e-4] % 1e-9, 1e-8 and 1e-7 of the size
    if ~any(strcmp(lastError.identifier,{'VSkel:noNextEvent','VSkel:tooManyEvents'}))
        break
    end
    movedLoops = loops;
    for ith_loop = 1:numel(loops)
        cornerNumbers = (1:size(loops{ith_loop},1)-1)' + 100*(ith_loop-1);
        moves = thisMove*[sin(12.9898*cornerNumbers) sin(78.233*cornerNumbers)];
        movedLoops{ith_loop} = loops{ith_loop} + moves([1:end 1],:); % still closed
    end
    try
        [cutDistance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(movedLoops, -1);
        return
    catch ME
        lastError = ME;
    end
end
rethrow(lastError);
end % Ends fcn_INTERNAL_callNonconvexLibrary

%% fcn_INTERNAL_convertSkeleton
function vertexSkeleton = fcn_INTERNAL_convertSkeleton(corners, directions, cutDistance)
% Turns the skeleton of the convex method (cell arrays) into the structure
% that fcn_VSkel_polytopeFindVertexSkeleton gives: at each depth one piece,
% with each corner once, and its sides as pairs of corner numbers
vertexSkeleton = struct('polytope',cell(1,numel(cutDistance)));
for ith_depth = 1:numel(cutDistance)
    Ncorners = size(corners{ith_depth},1)-1;
    if Ncorners>1
        faces = [(1:Ncorners)' [2:Ncorners 1]'];
    else
        faces = zeros(0,2); % a point has no sides
    end
    piece.Vertices = corners{ith_depth}(1:Ncorners,:);
    piece.Faces    = faces;
    piece.vector_direction_of_unit_cut   = directions{ith_depth}(1:Ncorners,:);

    % For debugging only. These are in the closed form, one row more
    piece.unit_vertex_projection_vectors = zeros(Ncorners+1,2);
    piece.flag_vertexIsNonConvex         = zeros(Ncorners+1,1);
    piece.boundaries                     = {[(1:Ncorners+1)'; 1]};
    piece.boundaryEngagedAtMinCut        = zeros(Ncorners+1,1);
    piece.indices_repeated               = zeros(Ncorners+1,1);
    piece.intersection_points            = zeros(Ncorners+1,2);

    % How much further this piece can be cut before it changes
    piece.min_cut = cutDistance(min(ith_depth+1,end)) - cutDistance(ith_depth);
    vertexSkeleton(ith_depth).polytope = piece;
end
end % Ends fcn_INTERNAL_convertSkeleton

%% fcn_INTERNAL_cornerTurns
function [turnCross, turnDot, sideLength] = fcn_INTERNAL_cornerTurns(corners)
% For each corner: the cross and dot product of the side before it and the
% side after it, and the length of the side after it
after = corners([2:end 1],:) - corners;
before = after([end 1:end-1],:);
turnCross = before(:,1).*after(:,2) - before(:,2).*after(:,1);
turnDot   = sum(before.*after,2);
sideLength = sqrt(sum(after.^2,2));
end % Ends fcn_INTERNAL_cornerTurns

%% fcn_INTERNAL_cleanCorners
function [corners, flagChanged] = fcn_INTERNAL_cleanCorners(vertices)
% Gives the corners of an outline, once each, without repeated corners or
% corners on a straight side, counter-clockwise. Fewer than 3 corners means
% that the outline has no area. "The same place" is 1e-12 times the size of
% the polytope, or, far from the origin, the rounding of its coordinates.
corners = vertices;
flagChanged = true;
if any(isnan(corners),'all')
    corners = [NaN NaN];
    return
end
if size(corners,1)<2
    return
end
polytopeSize = max(max(corners,[],1) - min(corners,[],1));
tolerance = max(1e-12*polytopeSize, 10*eps(max(abs(corners),[],'all')));
if all(abs(corners(1,:)-corners(end,:))<=tolerance)
    corners(end,:) = [];
    flagChanged = false;
end
if size(corners,1)<3
    return
end

% Leave out one corner at a time, since that can make its neighbor one to
% leave out as well
while size(corners,1)>=3
    [turnCross, turnDot, sideLength] = fcn_INTERNAL_cornerTurns(corners);
    neighborDistance = sqrt(sum((corners([2:end 1],:) - corners([end 1:end-1],:)).^2,2));
    flagIsExtra = sideLength<=tolerance | (abs(turnCross)<=tolerance*neighborDistance & turnDot>0);
    firstExtra = find(flagIsExtra,1);
    if isempty(firstExtra)
        break
    end
    corners(firstExtra,:) = [];
    flagChanged = true;
end
if size(corners,1)<3
    return
end

% No area, although there are 3 corners or more: a line
relative = corners - corners(1,:);
next = relative([2:end 1],:);
signedArea = sum(relative(:,1).*next(:,2) - relative(:,2).*next(:,1))/2;
if all(abs(turnCross)<=tolerance*sideLength)
    [~, farthest] = max(sum(relative.^2,2));
    corners = corners([1 farthest],:);
    flagChanged = true;
elseif signedArea<0
    corners = corners([1 end:-1:2],:);
    flagChanged = true;
end
end % Ends fcn_INTERNAL_cleanCorners

%% fcn_INTERNAL_mergeMetCorners
function vertices = fcn_INTERNAL_mergeMetCorners(vertices)
% Merges corners of a shrunk outline (first corner repeated at the end) that
% have met, to the rounding of their coordinates. If fewer than 3 are left,
% nothing is left: the result is a point, given twice.
tolerance = 10*eps(max(abs(vertices),[],'all'));
flagMet = all(abs(diff(vertices,1,1))<=tolerance,2);
if any(flagMet)
    corners = vertices([~flagMet; false],:);
    if size(corners,1)<3
        corners = vertices(1,:);
    end
    vertices = [corners; corners(1,:)];
end
end % Ends fcn_INTERNAL_mergeMetCorners

%% fcn_INTERNAL_mergeRepeatedCorners
function pieces = fcn_INTERNAL_mergeRepeatedCorners(pieces, originalVertices)
% Merges corners of a piece that follow each other at the same place, within
% rounding, and leaves out pieces with fewer than 3 different corners, or
% thinner than this rounding. "The same place" is 1e-10 times the size of
% the original polytope, or, for a polytope far from the origin, the rounding
% of its coordinates.
polytopeSize = max(max(originalVertices,[],1) - min(originalVertices,[],1));
tolerance = max(1e-10*polytopeSize, 10*eps(max(abs(originalVertices),[],'all')));

flagKeepPiece = true(1,numel(pieces));
for ith_piece = 1:numel(pieces)
    corners = pieces(ith_piece).vertices(1:end-1,:); % without the repeated first corner
    flagIsNew = true(size(corners,1),1);
    lastCorner = corners(end,:);
    for ith_corner = 1:size(corners,1)
        if max(abs(corners(ith_corner,:)-lastCorner)) <= tolerance
            flagIsNew(ith_corner) = false;
        else
            lastCorner = corners(ith_corner,:);
        end
    end
    corners = corners(flagIsNew,:);
    if size(corners,1)<3
        flagKeepPiece(ith_piece) = false;
    else
        pieces(ith_piece).vertices = [corners; corners(1,:)];

        % The width of a thin shape is about 2*area/perimeter
        relative = corners-corners(1,:);
        next = relative([2:end 1],:);
        twiceArea = abs(sum(relative(:,1).*next(:,2)-relative(:,2).*next(:,1)));
        perimeter = sum(sqrt(sum((next-relative).^2,2)));
        flagKeepPiece(ith_piece) = twiceArea>2*tolerance*perimeter;
    end
end
pieces = pieces(flagKeepPiece);
end % Ends fcn_INTERNAL_mergeRepeatedCorners

%% fcn_INTERNAL_checkSkeleton
function fcn_INTERNAL_checkSkeleton(precalcVertices, precalcProjectionVectors, precalcCutDistance, flagUseConvexMethod)
% Stops with an error if the skeleton given was made by the other method, or
% if a part of it is missing. The two methods store it differently.
flagIsFromConvex    = iscell(precalcVertices);
flagIsFromNonconvex = isstruct(precalcVertices) && isfield(precalcVertices,'polytope');
if flagUseConvexMethod && flagIsFromNonconvex
    error('MapGen:polytopeShrinkEvenly:wrongSkeleton', ...
        'The skeleton given was made with SkeletonMethod=''nonconvex''. Add SkeletonMethod=''nonconvex'' to this call too, or leave out the skeleton.');
elseif ~flagUseConvexMethod && flagIsFromConvex
    error('MapGen:polytopeShrinkEvenly:wrongSkeleton', ...
        'The skeleton given was made with SkeletonMethod=''convex''. Leave out SkeletonMethod=''nonconvex'', or leave out the skeleton.');
elseif ~flagIsFromConvex && ~flagIsFromNonconvex
    error('MapGen:polytopeShrinkEvenly:badSkeleton', ...
        'The skeleton given is not one: use the 2nd, 3rd and 4th output of an earlier call.');
elseif isempty(precalcCutDistance) || (flagUseConvexMethod && isempty(precalcProjectionVectors))
    error('MapGen:polytopeShrinkEvenly:badSkeleton', ...
        'A part of the skeleton is missing: give the 2nd, 3rd and 4th output of an earlier call.');
end
end % Ends fcn_INTERNAL_checkSkeleton
