% script_test_fcn_MapGen_polytopesRadiusDistributions.m
% tests fcn_MapGen_polytopesRadiusDistributions.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
% - B004 fixed: BUG cases 90002 and 90003 became FAST cases 80001-80002,
%   % plus DEMO case 10001 and TEST case 20001 without a figure. BUG case
%   % 90001 (a figure number) still errors, now from B008
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B008 fixed: BUG case 90001 is now TEST case 20002, and the DEMO case
%   % gives a figure number. TEST case 20003 checks a square against sums
%   % worked out here
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases, up to figure 20009: see the titles

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)% - An older, unfinished test is in
%   % Functions\SCRIPTS_comeBackLater\script_test_fcn_MapGen_polytopesRadiusDistributions.m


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

%% DEMO case: Size statistics of a Halton field
figNum = 10001;
titleString = sprintf('DEMO case: Size statistics of a Halton field');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A field of polytopes from Halton points 20 to 40 in the unit square
seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [20 40];
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));

% The call, exactly as you would type it:
%   polytopes - the polytope field to analyze, made above
%   FigNum    - the figure to plot into (omit it for no plot)
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, FigNum=figNum);
% For automatic testing only: check the results
% Check variable types
assert(isstruct(poly_size_stats));

% Check variable sizes: one expected radius per polytope
assert(length(poly_size_stats.expected_radii)==length(polytopes));

% Check variable values: the mean effective depth is positive
assert(poly_size_stats.mean_d_eff_scalar > 0);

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

%% TEST case: The same random seed gives the same statistics
% Part of the answer depends on random sample lines drawn in
% fcn_MapGen_statsPolytopes, so the seed is fixed before each call.
figNum = 20001;
titleString = sprintf('TEST case: The same random seed gives the same statistics');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [20 40], [0 0 1 1], [1 1], -1);
rng(1); % for automatic testing only: repeatable random sample lines
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, []);
rng(1); % for automatic testing only
poly_size_statsAgain = fcn_MapGen_polytopesRadiusDistributions(polytopes, []);

% Check variable values: repeatable, and every expected radius is positive
assert(isequaln(poly_size_stats, poly_size_statsAgain));
assert(all(poly_size_stats.expected_radii > 0));
assert(poly_size_stats.mean_d_eff_scalar > 0);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: A figure number changes no answers, prints nothing, writes no files
figNum = 20002;
titleString = sprintf('TEST case: A figure number changes no answers, prints nothing, writes no files');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% For automatic testing only: work in a temporary folder, to see any files
startFolder = cd(tempdir);
restoreFolder = onCleanup(@() cd(startFolder));
Nfiles = length(dir('d_eff_*.fig'));

polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [20 40], [0 0 1 1], [1 1], -1);
rng(1);
expected_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, -1);
rng(1);
printedText = evalc('poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, figNum);');

assert(isequaln(poly_size_stats, expected_stats));
assert(isempty(strtrim(printedText)));
assert(length(dir('d_eff_*.fig'))==Nfiles);
clear restoreFolder

%% TEST case: The effective depths of a square match a step-by-step sum
figNum = 20003;
titleString = sprintf('TEST case: The effective depths of a square match a step-by-step sum');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A square 0.05 wide. The function works in thousandths, so 50 wide there
clear polytopes
polytopes(1).vertices = 0.05*[0 0; 1 0; 1 1; 0 1; 0 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, -1);

% For each offset, add up the chance that the space is occupied over all
% depths, one step at a time, comparing each distance with every bin
binCenters = poly_size_stats.bin_edges_all_polys;
chanceOccupied = poly_size_stats.N_all_polys;
offsets = poly_size_stats.offsets;
farthest = 1000*polytopes.max_radius;
for ith_offset = 1:10:length(offsets)
    thisDepth = 0;
    if offsets(ith_offset) <= farthest
        for depth = 0:0.1:sqrt(farthest^2-offsets(ith_offset)^2)
            [~, closest] = min(abs(binCenters - sqrt(depth^2+offsets(ith_offset)^2)));
            thisDepth = thisDepth + chanceOccupied(closest)*0.1;
        end
    else
        [~, closest] = min(abs(binCenters - offsets(ith_offset)));
        thisDepth = chanceOccupied(closest)*0.1;
    end
    assert(abs(thisDepth - poly_size_stats.effective_depths(ith_offset)) < 0.11);
end


%% TEST case: the older form, with the options by position, gives the same
figNum = 20004;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 10], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
clear byName byNameFast byPosition byPositionFast
rng(1); % the same random numbers for each call
[byName{1:1}] = fcn_MapGen_polytopesRadiusDistributions(polytopes, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:1}] = fcn_MapGen_polytopesRadiusDistributions(polytopes, figNum);
rng(1);
[byNameFast{1:1}] = fcn_MapGen_polytopesRadiusDistributions(polytopes, FigNum=-1);
rng(1);
[byPositionFast{1:1}] = fcn_MapGen_polytopesRadiusDistributions(polytopes, -1);
assert(isequaln(byPosition,byName));
assert(isequaln(byNameFast,byName));
assert(isequaln(byPositionFast,byName));

%% TEST case: the figure number given both ways is an error
figNum = 20005;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 10], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopesRadiusDistributions(polytopes, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesRadiusDistributions:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: inputs that are not allowed are errors
figNum = 20006;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 10], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
badCalls = {
    {5}, 'badPolytopes'; % not a structure
    {[]}, 'badPolytopes'; % nothing
    {rmfield(polytopes,'area')}, 'badPolytopes'; % no areas
    };
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_polytopesRadiusDistributions(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:polytopesRadiusDistributions:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: the chance of occupation is right for shapes of all kinds
figNum = 20007;
titleString = sprintf('TEST case: the chance of occupation is right for shapes of all kinds');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A square (upright sides), an L and a C (corners that point inward; the
% center of the C is outside it), each both ways around, very small and
% large ones. The answer is compared with points in 360 directions
shapes = {0.1*[0 0; 1 0; 1 1; 0 1; 0 0], 0.05*[0 0; 3 0; 3 1; 1 1; 1 3; 0 3; 0 0], ...
    0.05*[0 0; 3 0; 3 1; 1 1; 1 2; 3 2; 3 3; 0 3; 0 0], 1e-5*[0 0; 2 0; 1 1; 0 0], 40*[0 0; 2 0; 1 1; 0 0]};
for ith_shape = 1:length(shapes)
    for isClockwise = 0:1
        polytope = struct('vertices',shapes{ith_shape});
        if isClockwise
            polytope.vertices = flipud(polytope.vertices);
        end
        polytope = fcn_MapGen_polytopesFillFieldsFromVertices(polytope, 1, -1);
        poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytope, -1);
        Nbins = length(poly_size_stats.bin_edges_all_polys);
        for ith_bin = round(linspace(1,Nbins,20))
            radius = poly_size_stats.bin_edges_all_polys(ith_bin)/1000;
            pointsX = polytope.mean(1)+radius*cosd(0.5:359.5);
            pointsY = polytope.mean(2)+radius*sind(0.5:359.5);
            expected = mean(inpolygon(pointsX, pointsY, polytope.xv, polytope.yv));
            assert(abs(poly_size_stats.N_all_polys(ith_bin)-expected) < 0.06, ...
                'shape %.0f, clockwise %.0f, radius %g: %.3f, not %.3f', ith_shape, isClockwise, radius, poly_size_stats.N_all_polys(ith_bin), expected);
        end
    end
end

%% TEST case: the expected radius of a square, worked out by hand
figNum = 20008;
titleString = sprintf('TEST case: the expected radius of a square, worked out by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The mean distance from the center of a square of width w to its edge is
% the mean of (w/2)/cos(angle) from -45 to 45 degrees: w*log(1+sqrt(2))*2/pi
width = 0.1;
square = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',width*[0 0; 1 0; 1 1; 0 1; 0 0]), 0, -1);
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(square, -1);
expected = 1000*width*log(1+sqrt(2))*2/pi;
assert(abs(poly_size_stats.expected_radii-expected) < 0.01*expected);

%% TEST case: polytopes without an area are left out, and columns are read whole
figNum = 20009;
titleString = sprintf('TEST case: polytopes without an area are left out, and columns are read whole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 10], [0 0 1 1], [1 1], -1);
polytopes = fcn_MapGen_polytopesShrinkEvenly(pre_shrink_polytopes, 0.01, -1);
rng(1);
expected = fcn_MapGen_polytopesRadiusDistributions(polytopes, -1);
vanished = polytopes(1);
vanished.vertices = nan(4,2); vanished.xv = nan(1,3); vanished.yv = nan(1,3); vanished.area = 0;
rng(1);
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions([polytopes vanished]', -1);
assert(isequaln(poly_size_stats, expected));
errorID = '';
try
    fcn_MapGen_polytopesRadiusDistributions(vanished);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:polytopesRadiusDistributions:noPolytopes'));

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

polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [20 40], [0 0 1 1], [1 1], -1);
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, []);

assert(isstruct(poly_size_stats));
assert(length(poly_size_stats.expected_radii)==length(polytopes));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [20 40], [0 0 1 1], [1 1], -1);
rng(1); % for automatic testing only: repeatable random sample lines
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, []);
rng(1); % for automatic testing only
poly_size_statsFast = fcn_MapGen_polytopesRadiusDistributions(polytopes, -1);

% Fast mode gives the same answers as the normal mode, for the same seed
assert(isequaln(poly_size_statsFast, poly_size_stats));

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
% (none open)

%% Fail conditions
if 1==0

    %% Fails because there are no inputs
    fcn_MapGen_polytopesRadiusDistributions();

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
