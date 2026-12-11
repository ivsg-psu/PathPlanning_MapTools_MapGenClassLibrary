% script_test_fcn_MapGen_polytopesRadiusDistributions.m
% tests fcn_MapGen_polytopesRadiusDistributions.m
%
% IVSG template: test script v1.1 (2026-12-10)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
% - B004 fixed: BUG cases 90002 and 90003 became FAST cases 80001-80002,
%   % plus DEMO case 10001 and TEST case 20001 without a figure. BUG case
%   % 90001 (a figure number) still errors, now from B008

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Slow: each call takes about 2 minutes for 21 polytopes, so this script
%   % takes about 12 minutes (hidden run, 2026_12_11). The cases should
%   % print a "this takes about 2 minutes" line (style SHOULD 9), or the
%   % function's loop at lines 362-385 should be made faster (B008).
% - With a figure number the function errors (B008, BUG case 90001), so
%   % the DEMO case leaves the figure number out. When fixed, give the DEMO
%   % call a figure number.
% - When plotting, the function calls savefig(sprintf('d_eff_%d',i)) six
%   % times (line 434), which writes .fig files into the current folder.
%   % A test run with a figure number would leave those files behind.
% - An older, unfinished test is in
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
% (A figure number, as a second input, errors for now: see BUG case 90001)
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes);

% For automatic testing only: check the results
% Check variable types
assert(isstruct(poly_size_stats));

% Check variable sizes: one expected radius per polytope
assert(length(poly_size_stats.expected_radii)==length(polytopes));

% Check variable values: the mean effective depth is positive
assert(poly_size_stats.mean_d_eff_scalar > 0);

% Make sure plot did NOT open up (no figure number was given)
assert(isempty(findall(groot,'Type','figure','Number',figNum)));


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
% Found 2026_12_11 (W006). The case below errors on valid inputs, so it is
% kept inside "if 1==0" until the function is fixed. (Cases 90002 and
% 90003, the field linear_density_mean, were fixed 2026_12_11 (B004) and
% are now FAST cases 80001-80002.)
if 1==0

    % BUG case 90001: a call with a figure number (B008)
    % Error: Index in position 1 exceeds array bounds. Index must not
    % exceed 21. (fcn_MapGen_polytopesRadiusDistributions line 433, in its
    % plotting code). Before erroring it prints histogram objects to the
    % screen and writes d_eff_*.fig files into the current folder (see
    % TO-DO).
    figNum = 90001;
    figure(figNum); clf;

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
    %   figNum    - the figure to plot into (omit it for no plot)
    poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, figNum);

    % Expected once fixed: one expected radius per polytope
    assert(isstruct(poly_size_stats));
    assert(length(poly_size_stats.expected_radii)==length(polytopes));

end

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
