% script_test_fcn_MapGen_polytopesPredictUnoccupancyRatio.m
% tests fcn_MapGen_polytopesPredictUnoccupancyRatio.m
%
% IVSG template: test script v1.1 (2026-12-10)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Every call to the function errors (see the BUG section): it reads the
%   % field linear_density_mean, which fcn_MapGen_statsPolytopes does not
%   % make (it makes linear_density). When fixed, move BUG case 90001 up
%   % into a DEMO case, and add TEST and FAST cases (figNum [] and -1).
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

%% DEMO cases
% (none yet: every call errors; the call a student would type is BUG case
% 90001 below)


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

%% TEST cases
% (none yet: every call errors; see the BUG section)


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

%% FAST mode
% (none yet: figNum [] and -1 both error; see BUG case 90002)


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
% Found 2026_12_11 (W006). Each case below errors on valid inputs, so it is
% kept inside "if 1==0" until the function is fixed.
if 1==0

    % BUG case 90001: the basic call, as a student would type it
    % Error: Unrecognized field name "linear_density_mean".
    % (fcn_MapGen_polytopesPredictUnoccupancyRatio line 156, and again at
    % line 223: fcn_MapGen_statsPolytopes returns linear_density, not
    % linear_density_mean)
    figNum = 90001;
    figure(figNum); clf;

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
    %   figNum               - the figure to plot into (omit it for no plot)
    unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, des_gap_size, figNum);

    % Expected once fixed: a structure of estimates. The measured area
    % unoccupancy is a ratio between 0 and 1.
    assert(isstruct(unocc_ests));
    assert(unocc_ests.A_unocc_meas > 0 && unocc_ests.A_unocc_meas < 1);

    % BUG case 90002: fast mode (figNum = -1) errors the same way
    % Error: Unrecognized field name "linear_density_mean". (line 156)
    figNum = 90002;
    pre_shrink_polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 20], [0 0 1 1], [1 1], -1);
    polytopes = fcn_MapGen_polytopesShrinkToGapSize(pre_shrink_polytopes, 0.02, -1);
    unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes, polytopes, 0.02, -1);

end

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
