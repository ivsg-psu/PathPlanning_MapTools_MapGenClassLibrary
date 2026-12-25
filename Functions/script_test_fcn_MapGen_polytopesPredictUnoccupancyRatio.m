% script_test_fcn_MapGen_polytopesPredictUnoccupancyRatio.m
% tests fcn_MapGen_polytopesPredictUnoccupancyRatio.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
% - B004 fixed: BUG cases 90001 and 90002 became DEMO case 10001, TEST case
%   % 20001 and FAST cases 80001-80002
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Some estimates change from run to run: they use
%   % experimental_linear_density_mean, which fcn_MapGen_statsPolytopes
%   % finds from 10 randomly placed sample lines. FAST case 80002 fixes
%   % the seed with rng(1) to compare the modes.
% - With a figure number the function also opens two unnumbered histogram
%   % figures (figure; with no number), and only clears figure figNum.
% - An older, unfinished test is in
%   % Functions\SCRIPTS_comeBackLater\script_test_fcn_MapGen_polytopesPredictUnoccupancyRatio.m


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

%% DEMO case: Predict the unoccupancy of a shrunk Halton field
figNum = 10001;
titleString = sprintf('DEMO case: Predict the unoccupancy of a shrunk Halton field');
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

% The same field, shrunk to leave gaps of 0.02 between polytopes
des_gap_size = 0.02;
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, des_gap_size, -1);

% The call, exactly as you would type it:
%   pre_shrink_polytopes - the fully tiled field, before shrinking
%   polytopes            - the field after shrinking
%   des_gap_size         - the gap size used for the shrinking
%   FigNum               - the figure to plot into (omit it for no plot)
unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, des_gap_size, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types
assert(isstruct(unocc_ests));

% Check variable values: the measured area unoccupancy is a ratio between
% 0 and 1
assert(unocc_ests.A_unocc_meas > 0 && unocc_ests.A_unocc_meas < 1);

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

%% TEST case: Estimates are numbers close to the measured unoccupancy
figNum = 20001;
titleString = sprintf('TEST case: Estimates are numbers close to the measured unoccupancy');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 20], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, []);

% Check variable types and sizes: every estimate is one number
estimateNames = fieldnames(unocc_ests);
for ith_name = 1:length(estimateNames)
    assert(isnumeric(unocc_ests.(estimateNames{ith_name})));
    assert(isscalar(unocc_ests.(estimateNames{ith_name})));
end

% Check variable values: the perimeter estimate is within a quarter of the
% measured area unoccupancy (measured 0.1790, estimate 0.1708 on
% 2026_12_11)
assert(abs(unocc_ests.A_unocc_est_perim - unocc_ests.A_unocc_meas) < 0.25*unocc_ests.A_unocc_meas);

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
[byName{1:1}] = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:1}] = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, figNum);
rng(1);
[byNameFast{1:1}] = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, FigNum=-1);
rng(1);
[byPositionFast{1:1}] = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, -1);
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
        fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesPredictUnoccupancyRatio:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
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
    {5, polytopes, 0.02}, 'badPreShrinkPolytopes'; % the first is not a structure
    {pre_shrink_polytopes, 5, 0.02}, 'badPolytopes'; % the second is not a structure
    {pre_shrink_polytopes, rmfield(polytopes,'area'), 0.02}, 'badPolytopes'; % no areas
    {pre_shrink_polytopes, polytopes, [0.02 0.03]}, 'badGapSize'; % two gap sizes
    };
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_polytopesPredictUnoccupancyRatio(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:polytopesPredictUnoccupancyRatio:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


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
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, []);

assert(isstruct(unocc_ests));
assert(unocc_ests.A_unocc_meas > 0 && unocc_ests.A_unocc_meas < 1);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 20], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
rng(1); % for automatic testing only: repeatable random sample lines
unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, []);
rng(1); % for automatic testing only
unocc_estsFast = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, -1);

% Fast mode gives the same answers as the normal mode, for the same seed
assert(isequaln(unocc_estsFast, unocc_ests));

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

    %% Fails because des_gap_size is missing (too few inputs)
    pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 20], [0 0 1 1], [1 1], -1);
    fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, pre_shrink_polytopes);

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
