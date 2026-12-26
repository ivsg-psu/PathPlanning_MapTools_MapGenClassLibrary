% script_test_fcn_MapGen_polytopesShrinkToGapSize.m
% tests fcn_MapGen_polytopesShrinkToGapSize.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
% - B005 fixed: the DEMO calls pass figNum; BUG case 90001 became TEST case
%   % 20003
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs
%   % that are not allowed
% - Checks each case's own figure, not the current one
% - Added TEST cases 20007 to 20010, for the option SkeletonMethod
% - Added TEST cases 20011 and 20012: maps that 'convex' could not shrink,
%   % also in debug mode (B039), and the cost (B040)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - fill in to-do items here.


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Shrink a Halton field to leave gaps between polytopes
figNum = 10001;
titleString = sprintf('DEMO case: Shrink a Halton field to leave gaps between polytopes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A field of polytopes from Halton points 1 to 100 in the unit square,
% keeping only those inside the square
seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [1 100];
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));
trimmedPolytopes = fcn_MapGen_polytopesDeleteByAABB(polytopes, [0 0 1 1], -1);

% The gap to open up between neighboring polytopes
des_gap_size = 0.02;

% The call, exactly as you would type it:
%   polytopes    - the polytopes to shrink
%   des_gap_size - the gap to add between them
%   FigNum       - the figure to plot into (omit it for no plot)
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(trimmedPolytopes, des_gap_size, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunkPolytopes));
assert(isfield(shrunkPolytopes,'vertices'));
assert(isfield(shrunkPolytopes,'xv'));
assert(isfield(shrunkPolytopes,'yv'));
assert(isfield(shrunkPolytopes,'area'));
assert(isfield(shrunkPolytopes,'max_radius'));

% Check variable sizes
assert(length(shrunkPolytopes)==length(trimmedPolytopes));

% Check variable values: every polytope got smaller
assert(all([shrunkPolytopes.area] < [trimmedPolytopes.area]));
assert(all([shrunkPolytopes.max_radius] < [trimmedPolytopes.max_radius]));

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% DEMO case: Two touching squares end up exactly des_gap_size apart
figNum = 10002;
titleString = sprintf('DEMO case: Two touching squares end up exactly des_gap_size apart');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two unit squares side by side, touching along x = 1
polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes(2) = polytopes(1);
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes(2).vertices = [1 0; 2 0; 2 1; 1 1; 1 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The gap to open up between them
des_gap_size = 0.2;

% The call, exactly as you would type it:
%   polytopes    - the polytopes to shrink
%   des_gap_size - the gap to add between them
%   FigNum       - the figure to plot into (omit it for no plot)
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(polytopes, des_gap_size, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunkPolytopes));

% Check variable sizes
assert(length(shrunkPolytopes)==2);

% Check variable values: each edge moved in by des_gap_size/2 = 0.1
gapBetween = min(shrunkPolytopes(2).vertices(:,1)) - max(shrunkPolytopes(1).vertices(:,1));
assert(abs(gapBetween - des_gap_size) < 1e-10);

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Touching unit squares give exact vertices
figNum = 20001;
titleString = sprintf('TEST case: Touching unit squares give exact vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2, []);

assert(max(abs(shrunkPolytopes(1).vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);
assert(max(abs(shrunkPolytopes(2).vertices - [1.1 0.1; 1.9 0.1; 1.9 0.9; 1.1 0.9; 1.1 0.1]),[],'all') < 1e-10);
assert(max(abs([shrunkPolytopes.area] - [0.64 0.64])) < 1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: The gap is added to any gap already there
figNum = 20002;
titleString = sprintf('TEST case: The gap is added to any gap already there');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Squares already 0.1 apart; adding 0.2 gives 0.3
squares = fcn_INTERNAL_makeSquares([0 0; 1.1 0], 1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2, []);

gapBetween = min(shrunkPolytopes(2).vertices(:,1)) - max(shrunkPolytopes(1).vertices(:,1));
assert(abs(gapBetween - 0.3) < 1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: A figure number draws the input and shrunk polytopes
% Was BUG case 90001 (B005): a figure number made every call error, from a
% leftover old-style plotting call, fixed 2026_12_11.
figNum = 20003;
titleString = sprintf('TEST case: A figure number draws the input and shrunk polytopes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2, figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable values: the same answer as without a figure
assert(max(abs(shrunkPolytopes(1).vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);

% Make sure the plot opened up with two line sets: input red, shrunk blue
plottedLines = findobj(findall(groot,'Type','figure','Number',figNum),'Type','line');
assert(length(plottedLines)==2);
assert(any(arrayfun(@(h) isequal(h.Color,[1 0 0]), plottedLines)));
assert(any(arrayfun(@(h) isequal(h.Color,[0 0 1]), plottedLines)));


%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20004;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The random numbers start the same before each call: some functions use them
rng(1);
[outByName{1:1}] = fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.2, FigNum=figNum);
NdrawnByName = numel(findobj(figHandle,'Type','line'));

clf(figHandle);
rng(1);
[outByPosition{1:1}] = fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.2, figNum);
NdrawnByPosition = numel(findobj(figHandle,'Type','line'));

assert(isequaln(outByPosition,outByName));
assert(isequal(NdrawnByPosition,NdrawnByName));
assert(NdrawnByName>0);

% Without a plot, and in fast mode, the results are the same too
for noPlot = {[], -1}
    rng(1);
    [outNoPlotByName{1:1}] = fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.2, FigNum=noPlot{1});
    rng(1);
    [outNoPlotByPosition{1:1}] = fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.2, noPlot{1});
    assert(isequaln(outNoPlotByName,outByName));
    assert(isequaln(outNoPlotByPosition,outByName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20005;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.2, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesShrinkToGapSize:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20006;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
goodInputs = {polytopes, 0.2};

% Which input is wrong, the wrong values to try, and the end of the error ID
wrongInputs = {
    1, {[], 5, 'text', struct()}, 'badPolytopes';
    2, {[], [1 1], [1; 1], NaN, -1, 'a', true, {1}, struct()}, 'badDesGapSize'};
for ith_row = 1:size(wrongInputs,1)
    wrongValues = wrongInputs{ith_row,2};
    for ith_value = 1:numel(wrongValues)
        theseInputs = goodInputs;
        theseInputs{wrongInputs{ith_row,1}} = wrongValues{ith_value};
        errorID = '';
        try
            fcn_MapGen_polytopesShrinkToGapSize(theseInputs{:});
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,['MapGen:polytopesShrinkToGapSize:' wrongInputs{ith_row,3}]), ...
            'input %.0f, value %.0f: error ID "%s"', wrongInputs{ith_row,1}, ith_value, errorID);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: both methods agree on convex polytopes, and one with an inward corner splits
figNum = 20007;
titleString = sprintf('TEST case: both methods agree on convex polytopes, and one with an inward corner splits');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 60], [0 0 1 1], [1 1], -1);
convexResult    = fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.01);
nonconvexResult = fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.01, SkeletonMethod='nonconvex');
assert(isequal([nonconvexResult.parent_poly_id],1:numel(polytopes)));
assert(max(abs([nonconvexResult.area]-[convexResult.area]))<1e-10);

% A bar with a narrow middle, 0.4 high, and a square: a gap of 0.6 cuts 0.3
% from each side
polytopes = struct('vertices',{...
    [0 0; 2 0; 2 0.8; 3 0.8; 3 0; 5 0; 5 2; 3 2; 3 1.2; 2 1.2; 2 2; 0 2; 0 0], ...
    [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, -1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.6, SkeletonMethod='nonconvex', FigNum=figNum);
assert(isequal([shrunkPolytopes.parent_poly_id],[1 1 2]));
assert(max(abs([shrunkPolytopes.area]-1.96))<1e-10);
assert(~isempty(findobj(figHandle,'Type','line')));

%% TEST case: nothing left, also in debug mode
figNum = 20008;
titleString = sprintf('TEST case: nothing left, also in debug mode');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

squares = fcn_INTERNAL_makeSquares([0 0; 1 0; 0 1; 1 1], 1);

% For automatic testing only: turn debug mode on, which also calculates
% statistics, and turn it back afterwards
oldFlags = {getenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS'), getenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG')};
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS','1');
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG','1');
caughtError = [];
try
    printedText = evalc('shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 4, SkeletonMethod=''nonconvex'', FigNum=figNum);');
catch caughtError
end
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS',oldFlags{1});
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG',oldFlags{2});
if ~isempty(caughtError), rethrow(caughtError); end

assert(contains(printedText,'no polytopes are left'));
assert(isequal(size(shrunkPolytopes),[1 0]));
assert(isequal(fieldnames(shrunkPolytopes),fieldnames(squares)));
assert(isscalar(findobj(figHandle,'Type','line'))); % only the input is drawn

%% TEST case: a polytope of NaN corners is kept by both methods
figNum = 20009;
titleString = sprintf('TEST case: a polytope of NaN corners is kept by both methods');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
squares(2).vertices = nan(5,2);
for thisMethod = {'convex','nonconvex'}
    shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2, SkeletonMethod=thisMethod{1});
    assert(numel(shrunkPolytopes)==2);
    assert(abs(shrunkPolytopes(1).area-0.64)<1e-10);
    assert(isequaln(rmfield(shrunkPolytopes(2),'parent_poly_id'),rmfield(squares(2),'parent_poly_id')));
end

%% TEST case: a method that does not exist is refused, also in fast mode
figNum = 20010;
titleString = sprintf('TEST case: a method that does not exist is refused, also in fast mode');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
for thisFigNum = {[], -1}
    errorID = '';
    try
        fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2, SkeletonMethod='concave', FigNum=thisFigNum{1});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesShrinkToGapSize:badSkeletonMethod'), 'error ID "%s"', errorID);
end

%% TEST case: missing fields, a first polytope of NaN corners, and no polytopes, also in debug mode
figNum = 20011;
titleString = sprintf('TEST case: missing fields, a first polytope of NaN corners, and no polytopes, also in debug mode');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% For automatic testing only: debug mode is turned on for half of the cases,
% and turned back afterwards (B039)
squares = fcn_INTERNAL_makeSquares([0 0; 1 0; 2 0], 1);
nanFirst = squares;
nanFirst(1).vertices = nan(5,2);
map8 = fcn_MapGen_loadTestMap(8, 0, -1); % has no field radii, among others
maps = {map8, nanFirst, squares', squares(1,[]), squares([])};
expectedSize = {[1 numel(map8)], [1 3], [1 3], [1 0], [1 0]};
oldFlags = {getenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS'), getenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG')};
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS','1');
caughtError = [];
try
    for debugMode = {'0','1'}
        setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG',debugMode{1});
        for thisMethod = {'convex','nonconvex'}
            for ith_map = 1:numel(maps)
                [~, shrunkPolytopes] = evalc('fcn_MapGen_polytopesShrinkToGapSize(maps{ith_map}, 0.2, SkeletonMethod=thisMethod{1}, FigNum=figNum)');
                assert(isequal(size(shrunkPolytopes),expectedSize{ith_map}), 'map %.0f, %s, debug %s', ith_map, thisMethod{1}, debugMode{1});
                if ith_map==2
                    assert(max(abs([shrunkPolytopes(2:3).area]-0.64))<1e-12);
                elseif ith_map==3
                    assert(max(abs([shrunkPolytopes.area]-0.64))<1e-12);
                end
            end
        end
    end
catch caughtError
end
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS',oldFlags{1});
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG',oldFlags{2});
if ~isempty(caughtError), rethrow(caughtError); end

%% TEST case: each polytope keeps its cost, and no random numbers are used
figNum = 20012;
titleString = sprintf('TEST case: each polytope keeps its cost, and no random numbers are used');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The bar of TEST case 20007 splits in two at a gap of 0.6 (B040)
polytopes = struct('vertices',{...
    [0 0; 2 0; 2 0.8; 3 0.8; 3 0; 5 0; 5 2; 3 2; 3 1.2; 2 1.2; 2 2; 0 2; 0 0], ...
    [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, -1);
[polytopes.cost] = deal(0.2, 0.4);
squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
[squares.cost] = deal(0.3, 0.6);
rng(1); expectedNext = rand;
rng(1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(polytopes, 0.6, SkeletonMethod='nonconvex');
assert(isequal([shrunkPolytopes.cost],[0.2 0.2 0.4]));
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2);
assert(isequal([shrunkPolytopes.cost],[0.3 0.6]));
assert(rand==expectedNext); % the random numbers go on where they were

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2, []);

assert(max(abs(shrunkPolytopes(1).vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2, -1);

assert(max(abs(shrunkPolytopes(1).vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG
% (none open. BUG case 90001, a figure number made every call error, was
% fixed 2026_12_11 (B005) and is now TEST case 20003.)

%% Fail conditions
if 1==0

    %% Fails because des_gap_size is negative
    squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
    fcn_MapGen_polytopesShrinkToGapSize(squares, -0.2);

    %% Fails because des_gap_size is missing (too few inputs)
    squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
    fcn_MapGen_polytopesShrinkToGapSize(squares);

end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% fcn_INTERNAL_makeSquares
function polytopes = fcn_INTERNAL_makeSquares(lowerLeftCorners, sideLength)
% Makes one square polytope for each row of lowerLeftCorners ([x y] of the
% lower-left corner), each side sideLength long, with all fields filled in
emptyPolytope = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes = repmat(emptyPolytope, 1, size(lowerLeftCorners,1));
for ith_poly = 1:size(lowerLeftCorners,1)
    polytopes(ith_poly).vertices = lowerLeftCorners(ith_poly,:) + sideLength*[0 0; 1 0; 1 1; 0 1; 0 0];
end
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
end % Ends fcn_INTERNAL_makeSquares
