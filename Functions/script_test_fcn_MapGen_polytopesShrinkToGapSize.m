% script_test_fcn_MapGen_polytopesShrinkToGapSize.m
% tests fcn_MapGen_polytopesShrinkToGapSize.m
%
% IVSG template: test script v1.1 (2026-12-10)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - A call with a figure number errors (BUG case 90001), so the DEMO
%   % cases leave figNum out and draw the result themselves. When fixed,
%   % give the DEMO calls figNum and drop their own drawing.
% - Found by reading, not run: in debug mode (MATLABFLAG_MAPGEN_FLAG_DO_DEBUG
%   % = 1) line 190 plots into fig_for_debug, which is never defined, so
%   % debug mode would also error.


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
figure(figNum); clf;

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
%   trimmedPolytopes - the polytope field, made above
%   des_gap_size     - the gap to add between neighbors (added to any gap
%                      that is already there)
% (A figure number, as a third input, errors for now: see BUG case 90001)
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(trimmedPolytopes, des_gap_size);

% Show the result: input in red, shrunk polytopes in blue
fcn_MapGen_plotPolytopes(trimmedPolytopes, [1 0 0], [], figNum);
fcn_MapGen_plotPolytopes(shrunkPolytopes, [0 0 1], [], figNum);

sgtitle(titleString, 'Interpreter','none');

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
figure(figNum); clf;

% Two unit squares side by side, touching along x = 1
polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes(2) = polytopes(1);
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes(2).vertices = [1 0; 2 0; 2 1; 1 1; 1 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The gap to open up between them
des_gap_size = 0.2;

% The call, exactly as you would type it:
%   polytopes    - the two squares, made above
%   des_gap_size - the gap to open up between them
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(polytopes, des_gap_size);

% Show the result: input in red, shrunk polytopes in blue
fcn_MapGen_plotPolytopes(polytopes, [1 0 0], [], figNum);
fcn_MapGen_plotPolytopes(shrunkPolytopes, [0 0 1], [], figNum);

sgtitle(titleString, 'Interpreter','none');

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
% Found 2026_12_11 (W006). The case below errors on valid inputs, so it is
% kept inside "if 1==0" until the function is fixed.
if 1==0

    % BUG case 90001: any call with a figure number
    % Error: Error setting property 'Color' of class 'Line':
    %        Invalid RGB triplet. Specify a three-element vector of values
    %        between 0 and 1.
    % (in fcn_MapGen_plotPolytopes line 344. Line 255 of
    % fcn_MapGen_polytopesShrinkToGapSize still uses the old plotting call
    % fcn_MapGen_plotPolytopes(shrunkPolytopes,figNum,'b',2), so the figure
    % number is taken as a color.)
    figNum = 90001;
    figure(figNum); clf;
    squares = fcn_INTERNAL_makeSquares([0 0; 1 0], 1);
    shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(squares, 0.2, figNum);

end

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
