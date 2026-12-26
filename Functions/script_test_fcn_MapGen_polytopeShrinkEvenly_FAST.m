% script_test_fcn_MapGen_polytopeShrinkEvenly_FAST.m
% tests fcn_MapGen_polytopeShrinkEvenly_FAST.m
%
% IVSG template: test script v1.1 (2026-12-10)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20004 and 20005: the warning to use the VertexSkeleton
%   % library instead, and refused inputs
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST case 20006: the same corners as fcn_MapGen_polytopeShrinkEvenly
%   % for the shapes that used to go wrong (B038, B042)

% TO-DO:
%
% (none)

% The function warns that it is kept only for existing code. That warning is
% tested in TEST case 20004, and is off in all other cases
warning('off','MapGen:polytopeShrinkEvenly_FAST:useVertexSkeleton');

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

%% DEMO case: Basic demo, cut every edge in by the same distance
figNum = 10001;
titleString = sprintf('DEMO case: Basic demo, cut every edge in by the same distance');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% One polytope: fill in its vertices (first point repeated at the end),
% then let MapGen fill in the other fields
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
    ];
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

% How far to pull each edge in
edgeCut = 0.02;

% The call, exactly as you would type it:
%   unshrunkPolytope - the polytope to shrink, made above
%   edgeCut          - the distance to cut in from every edge
%   figNum           - the figure to plot into (omit it for no plot)
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance] = fcn_MapGen_polytopeShrinkEvenly_FAST(unshrunkPolytope, edgeCut, figNum);

sgtitle(titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types: for speed, only the vertices field is filled in
assert(isstruct(shrunkPolytope));
assert(isequal(fieldnames(shrunkPolytope),{'vertices'}));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(size(shrunkPolytope.vertices,2)==2);
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values: same vertices as the full (slower) version
shrunkBySlowVersion = fcn_MapGen_polytopeShrinkEvenly(unshrunkPolytope, edgeCut, -1);
assert(max(abs(shrunkPolytope.vertices - shrunkBySlowVersion.vertices),[],'all') < 1e-10);

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% DEMO case: Reusing a skeleton that was already calculated
figNum = 10002;
titleString = sprintf('DEMO case: Reusing a skeleton that was already calculated');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% A square polytope, 5 by 5
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [0 0; 5 0; 5 5; 0 5; 0 0];
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

% The skeleton is the slow part. A first call (here with a small cut, in
% fast mode) returns it, so later calls can reuse it.
[~, skeletonVertices, skeletonProjectionVectors, skeletonCutDistance] = fcn_MapGen_polytopeShrinkEvenly_FAST(unshrunkPolytope, 0.1, -1);

% How far to pull each edge in
edgeCut = 1;

% The call, exactly as you would type it:
%   unshrunkPolytope          - the polytope to shrink, made above
%   edgeCut                   - the distance to cut in from every edge
%   skeletonVertices          - the skeleton's vertices, from the first call
%   skeletonProjectionVectors - the skeleton's projection vectors
%   skeletonCutDistance       - the skeleton's cut distances
%   figNum                    - the figure to plot into (omit it for no plot)
shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unshrunkPolytope, edgeCut, skeletonVertices, skeletonProjectionVectors, skeletonCutDistance, figNum);

sgtitle(titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));

% Check variable sizes
assert(size(shrunkPolytope.vertices,2)==2);

% Check variable values: the 5 by 5 square, cut in by 1, is the square
% from 1 to 4 in x and y
assert(abs(min(shrunkPolytope.vertices(:,1))-1)<1e-10);
assert(abs(max(shrunkPolytope.vertices(:,1))-4)<1e-10);
assert(abs(min(shrunkPolytope.vertices(:,2))-1)<1e-10);
assert(abs(max(shrunkPolytope.vertices(:,2))-4)<1e-10);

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

%% TEST case: Unit square cut in by 0.1
figNum = 20001;
titleString = sprintf('TEST case: Unit square cut in by 0.1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, []);

assert(isequal(size(shrunkPolytope.vertices),[5 2]));
assert(max(abs(shrunkPolytope.vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: Skeleton given, no figure number (five inputs)
figNum = 20002;
titleString = sprintf('TEST case: Skeleton given, no figure number (five inputs)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
[~, skeletonVertices, skeletonProjectionVectors, skeletonCutDistance] = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.05, -1);
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance] = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, skeletonVertices, skeletonProjectionVectors, skeletonCutDistance);

% Same answer as without the skeleton
assert(max(abs(shrunkPolytope.vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);

% The skeleton given is returned unchanged
assert(isequal(newVertices, skeletonVertices));
assert(isequal(newProjectionVectors, skeletonProjectionVectors));
assert(isequal(cutDistance, skeletonCutDistance));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: A square away from the origin shrinks about its own center
figNum = 20003;
titleString = sprintf('TEST case: A square away from the origin shrinks about its own center');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

unitSquare = fcn_INTERNAL_makeSquare([2 3], 1);
shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.25, []);

assert(abs(min(shrunkPolytope.vertices(:,1))-2.25)<1e-10);
assert(abs(max(shrunkPolytope.vertices(:,1))-2.75)<1e-10);
assert(abs(min(shrunkPolytope.vertices(:,2))-3.25)<1e-10);
assert(abs(max(shrunkPolytope.vertices(:,2))-3.75)<1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: the first call warns, and names the function to use instead
figNum = 20004;
titleString = sprintf('TEST case: the first call warns, and names the function to use instead');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
warningID = 'MapGen:polytopeShrinkEvenly_FAST:useVertexSkeleton';
clear fcn_MapGen_polytopeShrinkEvenly_FAST % so that the next call is a first call
warning('on',warningID);
lastwarn('');
fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, -1);
[warningText, foundID] = lastwarn;
assert(strcmp(foundID,warningID));
assert(contains(warningText,'fcn_VSkel_polytopeShrinkFromEdges_fast'));
assert(contains(warningText,'[shrunk_polytopes, cut_distance, vertexSkeleton]'));

% Only the first call warns
lastwarn('');
fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, -1);
assert(isempty(lastwarn));
warning('off',warningID);

% The function it names gives the same shape (its first corner can be another)
shrunkHere  = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, -1);
shrunkThere = fcn_VSkel_polytopeShrinkFromEdges_fast(unitSquare, 0.1);
assert(isscalar(shrunkThere));
assert(max(abs(sortrows(round(shrunkHere.vertices(1:end-1,:),9)) - sortrows(round(shrunkThere.vertices(1:end-1,:),9))),[],'all')<1e-8);

%% TEST case: inputs that are not allowed
figNum = 20005;
titleString = sprintf('TEST case: inputs that are not allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
badInputs = {
    5,                         0.1,       'badPolytopes';
    rmfield(unitSquare,'xv'),  0.1,       'badPolytopes';
    unitSquare,                -0.1,      'badEdgeCut';
    unitSquare,                NaN,       'badEdgeCut';
    unitSquare,                [0.1 0.2], 'badEdgeCut';
    unitSquare,                [],        'badEdgeCut';
    unitSquare,                'a',       'badEdgeCut'};
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_polytopeShrinkEvenly_FAST(badInputs{ith_case,1}, badInputs{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:polytopeShrinkEvenly_FAST:' badInputs{ith_case,3}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: the same corners as the full function, for difficult shapes
figNum = 20006;
titleString = sprintf('TEST case: the same corners as the full function, for difficult shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Extra, repeated and clockwise corners, a turned rectangle, a far one, and a
% tiny one. The number is a cut that leaves some of the shape (B038)
turned = [0 0; 2 0; 2 1; 0 1; 0 0]*[cos(1) sin(1); -sin(1) cos(1)];
difficult = {
    [0 0; 0.5 0; 1 0; 1 1; 0 1; 0 0], 0.1;
    [0 0; 1 0; 1 0; 1 1; 0 1; 0 0],   0.1;
    [0 0; 0 1; 1 1; 1 0; 0 0],        0.1;
    turned,                           0.1;
    turned+[5e5 4e6],                 0.1;
    turned*1e-7,                      1e-8};
polytope = fcn_INTERNAL_makeSquare([0 0], 1);
rng(1); expectedNext = rand;
rng(1);
for ith_case = 1:size(difficult,1)
    polytope.vertices = difficult{ith_case,1};
    result   = fcn_MapGen_polytopeShrinkEvenly_FAST(polytope, difficult{ith_case,2}, -1);
    expected = fcn_MapGen_polytopeShrinkEvenly(polytope, difficult{ith_case,2}, -1);
    assert(isequal(result.vertices,expected.vertices), 'case %.0f', ith_case);
    assert(all(isfinite(result.vertices),'all'), 'case %.0f', ith_case);
end
assert(rand==expectedNext); % no random numbers are used

% A 2 by 1 rectangle is flat at a cut of 0.5: one point is left, given twice
% (B042)
polytope.vertices = [0 0; 2 0; 2 1; 0 1; 0 0];
for edgeCut = [0.5 0.7 3]
    result = fcn_MapGen_polytopeShrinkEvenly_FAST(polytope, edgeCut, -1);
    assert(max(abs(result.vertices-[1 0.5; 1 0.5]),[],'all')<1e-12, 'cut %.1f', edgeCut);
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

unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, []);

assert(max(abs(shrunkPolytope.vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, -1);

assert(max(abs(shrunkPolytope.vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Fast mode with the skeleton given - NO FIGURE, FAST MODE, six inputs
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode, skeleton given, figNum=-1\n',figNum);
figure(figNum); close(figNum);

unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
[~, skeletonVertices, skeletonProjectionVectors, skeletonCutDistance] = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.05, -1);
shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, skeletonVertices, skeletonProjectionVectors, skeletonCutDistance, -1);

assert(max(abs(shrunkPolytope.vertices - [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.1 0.1]),[],'all') < 1e-10);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Compare speeds of normal mode, fast mode, and fast mode with the skeleton given
figNum = 80004;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
    ];
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));
edgeCut = 0.02;
[~, skeletonVertices, skeletonProjectionVectors, skeletonCutDistance] = fcn_MapGen_polytopeShrinkEvenly_FAST(unshrunkPolytope, edgeCut, -1);

fprintf(1,'Timing %.0f calls in each of three modes (a few seconds)...\n', Niterations);

% Normal mode
tic;
for ith_test = 1:Niterations
    shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unshrunkPolytope, edgeCut, []);
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unshrunkPolytope, edgeCut, -1);
end
fast_method = toc;

% Fast mode with the skeleton given
tic;
for ith_test = 1:Niterations
    shrunkPolytope = fcn_MapGen_polytopeShrinkEvenly_FAST(unshrunkPolytope, edgeCut, skeletonVertices, skeletonProjectionVectors, skeletonCutDistance, -1);
end
skeleton_method = toc;

fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f, fast mode with skeleton given %.3f\n', ...
    [slow_method fast_method skeleton_method]*1000/Niterations);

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
% (none yet)

%% Turn the warning back on
warning('on','MapGen:polytopeShrinkEvenly_FAST:useVertexSkeleton');

%% Fail conditions
if 1==0

    %% Fails because four inputs is neither form of the call
    unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
    fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, 0.1, {}, {});

    %% Fails because edgeCut is negative
    unitSquare = fcn_INTERNAL_makeSquare([0 0], 1);
    fcn_MapGen_polytopeShrinkEvenly_FAST(unitSquare, -0.1);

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

% fcn_INTERNAL_makeSquare
function polytope = fcn_INTERNAL_makeSquare(lowerLeftCorner, sideLength)
% Makes one square polytope with its lower-left corner at lowerLeftCorner
% ([x y]) and each side sideLength long, with all fields filled in
polytope = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytope.vertices = lowerLeftCorner + sideLength*[0 0; 1 0; 1 1; 0 1; 0 0];
polytope = fcn_MapGen_polytopesFillFieldsFromVertices(polytope, [], -1);
end % Ends fcn_INTERNAL_makeSquare
