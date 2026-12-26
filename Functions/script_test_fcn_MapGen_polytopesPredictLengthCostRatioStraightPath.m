% script_test_fcn_MapGen_polytopesPredictLengthCostRatioStraightPath.m
% tests fcn_MapGen_polytopesPredictLengthCostRatioStraightPath.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
% - B004 fixed (in fcn_MapGen_polytopesPredictUnoccupancyRatio): BUG cases
%   % 90001 and 90002 became DEMO case 10001, TEST case 20001 and FAST
%   % cases 80001-80002
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases, up to figure 20007: see the titles

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The answer changes from run to run: it depends on
%   % experimental_linear_density_mean, which fcn_MapGen_statsPolytopes
%   % finds from 10 randomly placed sample lines. The tests fix the seed
%   % with rng(1). The older test expected 1.2382 for this kind of field
%   % (shrunk with the removed fcn_MapGen_polytopesShrinkFromEdges).
% - An older, unfinished test is in
%   % Functions\SCRIPTS_comeBackLater\script_test_fcn_MapGen_polytopesPredictLengthCostStraight.m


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

%% DEMO case: Cost ratio of a straight path across a shrunk Halton field
figNum = 10001;
titleString = sprintf('DEMO case: Cost ratio of a straight path across a shrunk Halton field');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A field of polytopes from Halton points 1 to 20 in the unit square
seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [1 20];
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[pre_shrink_polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));

% The same field, shrunk to leave gaps of 0.05 between polytopes
des_gap_size = 0.05;
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, des_gap_size, -1);

% The call, exactly as you would type it:
%   pre_shrink_polytopes - the fully tiled field, before shrinking
%   polytopes            - the field after shrinking
%   des_gap_size         - the gap size used for the shrinking
%   0, 0.5               - start point (x, y): left edge, half way up
%   1, 0.5               - finish point (x, y): right edge, half way up
%   FigNum               - the figure to plot into (omit it for no plot)
r_lc_straight_through = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, des_gap_size, 0, 0.5, 1, 0.5, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(r_lc_straight_through));
assert(isscalar(r_lc_straight_through));

% Check variable values: driving around polytopes costs extra, so the ratio
% is at least 1
assert(r_lc_straight_through >= 1);

% Make sure the figure opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));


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

%% TEST case: The same random seed gives the same ratio, between 1 and 2
% The answer depends on random sample lines drawn in
% fcn_MapGen_statsPolytopes, so the seed is fixed before each call.
figNum = 20001;
titleString = sprintf('TEST case: The same random seed gives the same ratio, between 1 and 2');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 20], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.05, -1);
rng(1); % for automatic testing only: repeatable random sample lines
r_lc_first = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.05, 0, 0.5, 1, 0.5, []);
rng(1); % for automatic testing only
r_lc_second = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.05, 0, 0.5, 1, 0.5, []);

% Check variable values
assert(isequal(r_lc_first, r_lc_second));
assert(r_lc_first >= 1 && r_lc_first <= 2);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));


%% TEST case: the older form, with the options by position, gives the same
figNum = 20002;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 10], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
clear byName byNameFast byPosition byPositionFast
rng(1); % the same random numbers for each call
[byName{1:1}] = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.02, 0, 0.5, 1, 0.5, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:1}] = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.02, 0, 0.5, 1, 0.5, figNum);
rng(1);
[byNameFast{1:1}] = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.02, 0, 0.5, 1, 0.5, FigNum=-1);
rng(1);
[byPositionFast{1:1}] = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.02, 0, 0.5, 1, 0.5, -1);
assert(isequaln(byPosition,byName));
assert(isequaln(byNameFast,byName));
assert(isequaln(byPositionFast,byName));

%% TEST case: the figure number given both ways is an error
figNum = 20003;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 10], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.02, 0, 0.5, 1, 0.5, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesPredictLengthCostRatioStraightPath:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: inputs that are not allowed are errors
figNum = 20004;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 10], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
badCalls = {
    {5, polytopes, 0.02, 0, 0.5, 1, 0.5}, 'badPreShrinkPolytopes'; % the first is not a structure
    {pre_shrink_polytopes, 5, 0.02, 0, 0.5, 1, 0.5}, 'badPolytopes'; % the second is not a structure
    {pre_shrink_polytopes, polytopes, [], 0, 0.5, 1, 0.5}, 'badGapSize'; % no gap size
    {pre_shrink_polytopes, polytopes, 0.02, [0 1], 0.5, 1, 0.5}, 'badStartOrFinish'; % two start_x
    {pre_shrink_polytopes, polytopes, 0.02, 0, 0.5, 1, []}, 'badStartOrFinish'; % no finish_y
    };
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:polytopesPredictLengthCostRatioStraightPath:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: a start equal to the finish, columns, and an empty map
figNum = 20005;
titleString = sprintf('TEST case: a start equal to the finish, columns, and an empty map');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 10], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
rng(1);
expected = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.02, 0, 0.5, 1, 0.5);
rng(1); % the ratio comes from the whole field, not from the path
r_lc = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.02, 0.5, 0.5, 0.5, 0.5);
assert(abs(r_lc-expected) < 1e-12);
rng(1);
r_lc = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes', polytopes', 0.02, 0, 0.5, 1, 0.5);
assert(isequal(r_lc, expected));

% Nothing to cross costs nothing extra
r_lc = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes([]), 0.02, 0, 0.5, 1, 0.5);
assert(isequal(r_lc,1));

%% TEST case: the ratio is worked out from the cost, for a map of any size
figNum = 20006;
titleString = sprintf('TEST case: the ratio is worked out from the cost, for a map of any size');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% One square with a cost of 0.4: a line always crosses it once. The function
% takes it as a circle with a radius of min_radius*sin(90/2) = 0.5 widths,
% so with an average width of pi/4 of the map: 1 + 0.4*pi/4
for mapSize = [0.01 1 50]
    square = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',mapSize*[0 0; 1 0; 1 1; 0 1; 0 0]), 0, -1);
    square.cost = 0.4;
    r_lc = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(square, square, 0, 0, 0, 1, 1);
    assert(abs(r_lc - (1+0.4*pi/4)) < 1e-9);
end

% A polytope without a cost is an error that says so
errorID = '';
try
    fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(square, rmfield(square,'cost'), 0, 0, 0, 1, 1);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:polytopesPredictLengthCostRatioStraightPath:noCost'));

%% TEST case: the figure shows the polytopes and the path
figNum = 20007;
titleString = sprintf('TEST case: the figure shows the polytopes and the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

square = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[0 0; 1 0; 1 1; 0 1; 0 0]), 0, -1);
fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(square, square, 0, -1, 0.5, 2, 0.5, FigNum=figNum);
pathLines = findobj(findall(groot,'Type','figure','Number',figNum),'Type','line','Color',[0 0 1]);
assert(isscalar(pathLines) && isequal(pathLines.XData,[-1 2]));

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

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 20], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.05, -1);
r_lc_straight_through = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.05, 0, 0.5, 1, 0.5, []);

assert(isscalar(r_lc_straight_through));
assert(r_lc_straight_through >= 1);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 20], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.05, -1);
rng(1); % for automatic testing only: repeatable random sample lines
r_lc_straight_through = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.05, 0, 0.5, 1, 0.5, []);
rng(1); % for automatic testing only
r_lc_straight_throughFast = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, polytopes, 0.05, 0, 0.5, 1, 0.5, -1);

% Fast mode gives the same answer as the normal mode, for the same seed
assert(isequal(r_lc_straight_throughFast, r_lc_straight_through));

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
% (none open. BUG cases 90001 and 90002, every call errored on the field
% linear_density_mean, were fixed 2026_12_11 (B004) and are now DEMO case
% 10001 and FAST cases 80001-80002.)

%% Fail conditions
if 1==0

    %% Fails because the finish point is missing (too few inputs)
    pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 20], [0 0 1 1], [1 1], -1);
    fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(pre_shrink_polytopes, pre_shrink_polytopes, 0.05, 0, 0.5);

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

% (none)
