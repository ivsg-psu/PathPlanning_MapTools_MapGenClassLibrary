% script_test_fcn_MapGen_polytopesFlattenMap.m
% tests fcn_MapGen_polytopesFlattenMap.m
%
% IVSG template: test script v1.1 (2026-12-10)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The function works only when the polytopes do not overlap AND a
%   % figure number is given. Every other call errors: see the BUG
%   % section. When fixed, move the BUG cases up into DEMO, TEST and FAST
%   % cases (the old demo, DemoScripts\script_demo_fcn_MapGen_polytopesFlattenMap.m,
%   % expected 23 polytopes from overlapped_real_world_polys and 12 from
%   % the first two polytopes of bound_entire_map).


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

%% DEMO case: Polytopes that do not overlap come back unchanged
figNum = 10001;
titleString = sprintf('DEMO case: Polytopes that do not overlap come back unchanged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Two unit squares, 2 apart, so they do not overlap or touch
polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes(2) = polytopes(1);
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes(2).vertices = [3 0; 4 0; 4 1; 3 1; 3 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The call, exactly as you would type it:
%   polytopes - the polytope field, made above
%   figNum    - the figure to plot into. (For now it must be given: the
%               call without it errors, see the BUG section.)
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, figNum);

sgtitle(titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(flattened_polytopes));
assert(isfield(flattened_polytopes,'vertices'));
assert(isfield(flattened_polytopes,'area'));
assert(isfield(flattened_polytopes,'cost'));

% Check variable sizes
assert(length(flattened_polytopes)==2);

% Check variable values: nothing to flatten, so the same polytopes
assert(isequal(flattened_polytopes(1).vertices, polytopes(1).vertices));
assert(isequal(flattened_polytopes(2).vertices, polytopes(2).vertices));
assert(all([flattened_polytopes.area] >= 1e-10));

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
%
% NOTE: every working call needs a figure number for now (see the BUG
% section), so these TEST cases plot.

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Three separate squares keep their areas and costs
figNum = 20001;
titleString = sprintf('TEST case: Three separate squares keep their areas and costs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0; 0 3], [1 2 0.5]);
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, figNum);

assert(length(flattened_polytopes)==3);
assert(max(abs([flattened_polytopes.area] - [1 4 0.25])) < 1e-10);
assert(isequal([flattened_polytopes.cost], [polytopes.cost]));

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% TEST case: A single polytope comes back unchanged
figNum = 20002;
titleString = sprintf('TEST case: A single polytope comes back unchanged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

polytopes = fcn_INTERNAL_makeSquares([5 5], 2);
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, figNum);

assert(length(flattened_polytopes)==1);
assert(isequal(flattened_polytopes.vertices, polytopes.vertices));

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));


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
% (none yet: figNum [] and -1 both error; see BUG cases 90002 and 90003)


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

    % BUG case 90001: no figure number given
    % Error: Unrecognized function or variable 'figNum'.
    % (fcn_MapGen_polytopesFlattenMap line 145: "if ~isempty(figNum)" runs
    % before figNum is ever set when the input is left out)
    figNum = 90001;
    polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0], [1 1]);
    flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes);

    % BUG case 90002: figNum given as [] (no plot)
    % Error: Unrecognized function or variable 'figNum'. (same line 145)
    figNum = 90002;
    polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0], [1 1]);
    flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, []);

    % BUG case 90003: figNum given as -1 (fast mode)
    % Error: Unrecognized function or variable 'figNum'. (same line 145)
    figNum = 90003;
    polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0], [1 1]);
    flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, -1);

    % BUG case 90004: two overlapping squares, with a figure number
    % Error: Error setting property 'FaceAlpha' of class 'Patch':
    %        Value must be numeric
    % (in fcn_MapGen_plotPolytopes line 333, while plotting the new
    % triangles; their cost is set by the DEPRECATED function
    % fcn_polytope_editing_set_all_costs, which also warns). Even with the
    % plot fixed, the recursive call at line 290 passes no figNum, so it
    % would then hit BUG case 90001.
    figNum = 90004;
    figure(figNum); clf;
    polytopes = fcn_INTERNAL_makeSquares([0 0; 0.5 0.5], [1 1]);
    flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, figNum);

    % BUG case 90005: the test fixture of overlapping real-world polytopes
    % Error: Number of fields in structure arrays being concatenated do not
    %        match. Concatenation of structure arrays requires that these
    %        arrays have the same set of fields.
    % (fcn_MapGen_polytopesFlattenMap line 237: the new triangles have
    % different fields from the loaded polytopes)
    figNum = 90005;
    figure(figNum); clf;
    load('overlapped_real_world_polys.mat','polytopes'); % in testFixtures
    flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, figNum);
    % Expected once fixed (old demo script): 23 polytopes, none with area
    % below 1e-10
    assert(length(flattened_polytopes)==23);

end

%% Fail conditions
if 1==0

    %% Fails because there are no inputs
    fcn_MapGen_polytopesFlattenMap();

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
function polytopes = fcn_INTERNAL_makeSquares(lowerLeftCorners, sideLengths)
% Makes one square polytope for each row of lowerLeftCorners ([x y] of the
% lower-left corner), the ith one with sides sideLengths(ith) long, with
% all fields filled in
emptyPolytope = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes = repmat(emptyPolytope, 1, size(lowerLeftCorners,1));
for ith_poly = 1:size(lowerLeftCorners,1)
    polytopes(ith_poly).vertices = lowerLeftCorners(ith_poly,:) + sideLengths(ith_poly)*[0 0; 1 0; 1 1; 0 1; 0 0];
end
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
end % Ends fcn_INTERNAL_makeSquares
