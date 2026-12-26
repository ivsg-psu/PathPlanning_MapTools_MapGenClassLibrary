function shrunkPolytopes  = fcn_MapGen_polytopesShrinkEvenly( unshrunkPolytopes, cutDistance, figNum, options)
% fcn_MapGen_polytopesShrinkEvenly shrinks all polytopes in a a polytope array
%
% Loops through polytopes, shrinking each by the same cutDistance on all sides.
%
% NOTE: polytopes with a corner that points inward need
% SkeletonMethod='nonconvex', see below.
%
% FORMAT:
%
%     shrunkPolytopes  = fcn_MapGen_polytopesShrinkEvenly( unshrunkPolytopes, cutDistance,...
%         (SkeletonMethod=skeletonMethod), (FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     unshrunkPolytopes: an array 'polytopes' type that stores the
%     polytopes to be shrunk. Each polytope's fields are defined in
%     fcn_MapGen_polytopeFillEmptyPoly
%
%     cutDistance: distance to shrink the polytopes. This is the "cut"
%     taken from each side of each polytope
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     SkeletonMethod: how each polytope is shrunk, as text (details in
%     fcn_MapGen_polytopeShrinkEvenly):
%
%       'convex' (default): for convex polytopes only. The output has as
%       many polytopes as the input, in the same order. If a polytope is
%       cut until nothing is left, it stays in the list with NaN corners and
%       area 0. One polytope that is not convex stops the whole call; the
%       error says which one.
%
%       'nonconvex': also for polytopes with inward corners. It is several
%       times slower. NOTE that THE NUMBER OF POLYTOPES CAN CHANGE: a
%       polytope that splits gives several, and one that is cut until
%       nothing is left gives none. If nothing at all is left, the output is
%       a 1-by-0 structure array (check it with isempty). The pieces are in
%       the order of the polytopes they came from, and the field
%       parent_poly_id of each piece is the index of that polytope in
%       unshrunkPolytopes. (A parent_poly_id of the input is replaced.)
%
%     With both methods, a polytope whose corners are already NaN is kept in
%     the list, not shrunk.
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     shrunkPolytopes: 1-by-N structure array of shrunk polytopes. With
%     'nonconvex', there can be more or fewer than in the input: see above.
%     No polytopes in gives a 1-by-0 structure array. Each polytope keeps its
%     cost, also the pieces of one that splits. Random numbers are used only
%     for polytopes without a cost.
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopeShrinkEvenly
%     fcn_MapGen_polytopeFillEmptyPoly
%     fcn_MapGen_polytopesFillFieldsFromVertices
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_polytopesShrinkEvenly
% for a full test suite.
%
% This function was written on 2025_07_29
% Questions or comments? contact sbrennan@psu.edu and sat5340@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2025_07_29 by Sean Brennan, sbrennan@psu.edu
% - first write of script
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
% - New option SkeletonMethod: 'nonconvex' also shrinks polytopes with
%   % inward corners. The number of polytopes can then change
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - With 'convex', these work too: polytopes that lack some fields, such as
%   % those of stored map 8, a map without polytopes, polytopes of NaN
%   % corners, and polytopes in a column, of which only the first was
%   % shrunk (B039)
% - The error for a polytope that is not convex says which one it is
% - Header names SkeletonMethod='nonconvex', not a function that does not
%   % exist (B041)

% TO-DO:
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.



% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    unshrunkPolytopes
    cutDistance
    figNum = []                        % OLD positional last input, kept for existing callers
    options.SkeletonMethod = 'convex'  % 'convex' or 'nonconvex'
    options.FigNum = []                % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesShrinkEvenly:bothForms', ...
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

        % Check the unshrunkPolytopes input
        fcn_MapGen_checkPolytopes(unshrunkPolytopes, 'polytopesShrinkEvenly');

        % Check the cutDistance input: one number, zero or more
        if ~isnumeric(cutDistance) || ~isscalar(cutDistance) || ~isreal(cutDistance) || isnan(cutDistance) || cutDistance<0
            error('MapGen:polytopesShrinkEvenly:badCutDistance', ...
                'cutDistance must be one number, zero or more.');
        end

    end
end

% Which method? This is checked in fast mode too, since it takes no time
if strcmpi(options.SkeletonMethod,'convex')
    skeletonMethod = 'convex';
elseif strcmpi(options.SkeletonMethod,'nonconvex')
    skeletonMethod = 'nonconvex';
else
    error('MapGen:polytopesShrinkEvenly:badSkeletonMethod', ...
        'SkeletonMethod must be ''convex'' or ''nonconvex''.');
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

Npolytopes = numel(unshrunkPolytopes);
results = cell(1,Npolytopes); % what is left of each: with 'nonconvex' none, one or several
flagIsKept = false(1,Npolytopes);
for ith_poly = 1:Npolytopes
    if any(isnan(unshrunkPolytopes(ith_poly).vertices),'all')
        % Degenerate: there is nothing to shrink, so it is kept as it is
        flagIsKept(ith_poly) = true;
        pieces = unshrunkPolytopes(ith_poly);
    else
        try
            pieces = fcn_MapGen_polytopeShrinkEvenly(unshrunkPolytopes(ith_poly), ...
                cutDistance, SkeletonMethod=skeletonMethod, FigNum=-1);
        catch ME
            if ~strcmp(ME.identifier,'MapGen:polytopeShrinkEvenly:notConvex')
                rethrow(ME);
            end
            error(ME.identifier,'Polytope %.0f of %.0f: %s', ith_poly, Npolytopes, ME.message);
        end
    end
    if strcmp(skeletonMethod,'nonconvex') && ~isempty(pieces)
        [pieces.parent_poly_id] = deal(ith_poly);
    end
    results{ith_poly} = pieces;
end

% Shrinking fills in fields that a polytope lacks. Those that were kept need
% the same fields, empty, to fit into one list with the others
if Npolytopes==0 || any(flagIsKept)
    template = fcn_INTERNAL_shrunkTemplate(unshrunkPolytopes);
    for ith_poly = find(flagIsKept)
        for missingField = setdiff(fieldnames(template), fieldnames(results{ith_poly}))'
            results{ith_poly}.(missingField{1}) = [];
        end
        results{ith_poly} = orderfields(results{ith_poly}, template);
    end
    results = [{template(1,[])} results];
end
shrunkPolytopes = [results{:}];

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

    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    if ~isempty(unshrunkPolytopes)
        % (:)' makes a row: a column would be drawn only in part
        h_plot = fcn_MapGen_plotPolytopes(unshrunkPolytopes(:)', (plotFormat), (fillFormat), (figNum));
        set(h_plot,'DisplayName','unshrunkPolytopes')
    end

    if ~isempty(shrunkPolytopes) % 'nonconvex' can leave nothing to plot
        plotFormat.LineWidth = 2;
        plotFormat.MarkerSize = 10;
        plotFormat.LineStyle = '-';
        plotFormat.Color = [0 0 1];
        fillFormat = [];
        h_plot = fcn_MapGen_plotPolytopes(shrunkPolytopes, (plotFormat), (fillFormat), (figNum));
        set(h_plot,'DisplayName','shrunkPolytopes')
    end

    if ~isempty(unshrunkPolytopes)
        legend(axesHandle,'Interpreter','none','Location','best');
    end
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

%% fcn_INTERNAL_shrunkTemplate
function template = fcn_INTERNAL_shrunkTemplate(unshrunkPolytopes)
% One polytope with the fields that a shrunk polytope of this map has: a
% triangle in place of the first polytope. A map without polytopes keeps its
% own fields, and gets those that are filled in.
if isempty(unshrunkPolytopes)
    if isstruct(unshrunkPolytopes)
        names = fieldnames(unshrunkPolytopes)';
        template = cell2struct(cell(numel(names),1), names, 1);
    else
        template = fcn_MapGen_polytopeFillEmptyPoly(-1);
    end
else
    template = unshrunkPolytopes(1);
end
template.vertices = [0 0; 1 0; 0 1; 0 0];
template = fcn_MapGen_polytopesFillFieldsFromVertices(template, 1, -1, CostSeed=0); % the seed: uses no random numbers
end % Ends fcn_INTERNAL_shrunkTemplate

