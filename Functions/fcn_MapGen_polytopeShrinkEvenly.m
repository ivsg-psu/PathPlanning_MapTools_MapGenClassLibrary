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
%      'convex' (default): for convex polytopes only, with their corners
%      counter-clockwise. Always gives exactly one polytope back. If the cut
%      is so deep that nothing is left, its corners are NaN and its area is
%      0. A polytope with an inward corner, a repeated corner, or its
%      corners clockwise is an error. An extra corner on a straight side
%      gives NaN corners.
%
%      'nonconvex': for any simple outline, also with inward corners. It is
%      several times slower. NOTE that the number of polytopes given back
%      can change:
%        - SPLIT: where a narrow part closes, one polytope becomes two or
%          more. They are given back as a 1-by-N structure array.
%        - VANISH: if nothing is left, the result is a 1-by-0 structure
%          array (check it with isempty), not a polytope of NaN values. A
%          cut within rounding of the last depth can instead leave one
%          polytope with practically no area.
%        - HOLES: MapGen's polytopes cannot hold a hole. If unshrunkPolytope
%          has a field holes (see fcn_VSkel_polytopeShrinkFromEdges_fast),
%          the holes are used in the shrinking. If any piece that is left
%          still has a hole, this is an error, so that no hole is lost
%          silently. An unshrunkPolytope without holes never gives one.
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
%    that MapGen does not know are copied from the input to each. The cost
%    is a new random number, and parent_poly_id is empty (see
%    fcn_MapGen_polytopesFillFieldsFromVertices).
%
%    [newVertices, newProjectionVectors, cutDistance]: the skeleton, to be
%    given back in on the next call for the same polytope.
%
%      For 'convex', with M depths:
%        newVertices: a 1-by-M cell array with the corners at each depth,
%        the first corner repeated at the end
%        newProjectionVectors: a 1-by-M cell array with how far, and in
%        which direction, each of these corners moves for a cut of 1
%        cutDistance: an M-by-1 list of the depths, starting at 0
%
%      For 'nonconvex':
%        newVertices: the structure vertexSkeleton of the VertexSkeleton
%        library (see fcn_VSkel_polytopeFindVertexSkeleton)
%        newProjectionVectors: empty, since that structure holds them
%        cutDistance: an M-by-1 list of the depths, starting at 0
%
% DEPENDENCIES:
%
%     fcn_VSkel_polytopeFindVertexSkeleton_2DConvex (VertexSkeleton library)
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
        if ~isnumeric(edgeCut) || ~isscalar(edgeCut) || isnan(edgeCut) || edgeCut<0
            error('MapGen:polytopeShrinkEvenly:badEdgeCut', ...
                'edgeCut must be 1 number, zero or more.');
        end

    end
end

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
            fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(unshrunkPolytope.vertices, -1);
    end

    %% STEP 2. Using the cut distance, find the template
    % We want to use the one that is less than or equal to the cut distance. If
    % less, then calculate the additional cut and project the verticies to
    % their new points based on residual cut.

    % Find the shape that is less than or equal to the cut
    shape_index = find(cutDistance<=edgeCut,1,'last');

    % Grab vertices to start from, cut to start from
    template_vertices = newVertices{shape_index};
    template_start_cut = cutDistance(shape_index);

    % Calculate projection distance
    additional_cutDistance = edgeCut - template_start_cut;

    % Determine final vertices
    final_vertices = template_vertices + newProjectionVectors{shape_index}*additional_cutDistance;

    %% STEP 3. Convert the resulting verticies into the standard polytope form
    shrunkPolytope = unshrunkPolytope;
    shrunkPolytope.vertices = final_vertices;

    % fill in other fields from the vertices field
    shrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(shrunkPolytope, [], -1);

else

    % STEPS 1 and 2 are done by the VertexSkeleton library, which gives
    % back only the corners of each piece. If no skeleton is given (both
    % options are empty), it is calculated there.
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
    % NaN below. A piece with fewer than 3 corners left has vanished.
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
    shrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(shrunkPolytope, 1, -1);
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

%% fcn_INTERNAL_mergeRepeatedCorners
function pieces = fcn_INTERNAL_mergeRepeatedCorners(pieces, originalVertices)
% Merges corners of a piece that follow each other at the same place, within
% rounding, and leaves out pieces with fewer than 3 different corners.
% "The same place" is 1e-10 times the size of the original polytope, or, for
% a polytope far from the origin, the rounding of its coordinates.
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
    if sum(flagIsNew)<3
        flagKeepPiece(ith_piece) = false;
    elseif ~all(flagIsNew)
        corners = corners(flagIsNew,:);
        pieces(ith_piece).vertices = [corners; corners(1,:)];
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
