% script_test_fcn_MapGen_generateVoronoiDiagramBetweenPolytopes.m
% tests fcn_MapGen_generateVoronoiDiagramBetweenPolytopes.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B007 fixed: DEMO case 10001 checks that the figure holds the diagram,
%   % and TEST case 20003 that nothing is drawn unless asked for
% - Added TEST case 20004: the lines between two different polytopes cross
%   % no polytope (B017)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases, up to figure 20010: see the titles

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - (fill in items here)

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

%% DEMO case: Voronoi diagram between convex polytopes
figNum = 10001;
titleString = sprintf('DEMO case: Voronoi diagram between convex polytopes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Make a field of convex polytopes from Halton points 200 to 301 in the
% unit square, keep only those inside the square, and shrink them so there
% is a gap of 0.025 between neighbors
seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [200 301];
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));
trimmedPolytopes = fcn_MapGen_polytopesDeleteByAABB(polytopes, [0 0 1 1], -1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(trimmedPolytopes, 0.025, -1);

% The call, exactly as you would type it:
%   shrunkPolytopes - the polytope field, made above
%   isNonconvex     - 0 because every polytope here is convex (the
%                     vertices themselves are used as Voronoi seed points)
%   FigNum          - the figure to plot into (omit it for no plot)
isNonconvex = 0;
[vx, vy, h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(shrunkPolytopes, isNonconvex, FigNum=figNum);

% For automatic testing only: the figure holds the diagram, and the
% handles in h belong to it
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','line')));
assert(all(isgraphics(h)));
assert(isequal(ancestor(h(1),'figure'), figHandle));

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isnumeric(vx));
assert(isnumeric(vy));

% Check variable sizes: one column per Voronoi edge, start and end rows
assert(size(vx,1)==2);
assert(isequal(size(vx),size(vy)));
assert(size(vx,2)>0);
assert(numel(h)==2);

% Check variable values: same as MATLAB's voronoi on the vertices
[vxExpected, vyExpected] = voronoi([shrunkPolytopes.xv],[shrunkPolytopes.yv]);
assert(isequal(vx,vxExpected));
assert(isequal(vy,vyExpected));

%% DEMO case: Voronoi diagram between nonconvex polytopes
figNum = 10002;
titleString = sprintf('DEMO case: Voronoi diagram between nonconvex polytopes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A field of nonconvex polytopes, saved in the testFixtures folder
load('flood_plain_4.mat','flood_plain_4');
nonconvexPolytopes = flood_plain_4;

% The call, exactly as you would type it:
%   nonconvexPolytopes - the polytope field, loaded above
%   isNonconvex        - 1 because some polytopes are nonconvex: extra
%                        seed points are added along every side
%   FigNum             - the figure to plot into (omit it for no plot)
% (MATLAB's voronoi warns about duplicate points here; that is expected.)
isNonconvex = 1;
[vx, vy, h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(nonconvexPolytopes, isNonconvex, FigNum=figNum);

% For automatic testing only: make sure the figure opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));

% Show the result: polytopes in blue, Voronoi edges in red
fcn_MapGen_plotPolytopes(nonconvexPolytopes, [0 0 1], [], figNum);
axesHandle = get(findall(groot,'Type','figure','Number',figNum),'CurrentAxes');
plot(axesHandle, vx, vy, 'r-');

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isnumeric(vx));
assert(isnumeric(vy));

% Check variable sizes
assert(size(vx,1)==2);
assert(isequal(size(vx),size(vy)));
assert(numel(h)==2);

% Check variable values: the extra seed points along the sides give more
% Voronoi edges than the vertices alone would
[vxVerticesOnly, ~] = voronoi([nonconvexPolytopes.xv],[nonconvexPolytopes.yv]);
assert(size(vx,2) > size(vxVerticesOnly,2));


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

%% TEST case: Two convex squares give the Voronoi diagram of their 8 corners
figNum = 20001;
titleString = sprintf('TEST case: Two convex squares give the Voronoi diagram of their 8 corners');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
[vx, vy, h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares, 0, []);

assert(size(vx,1)==2);
assert(numel(h)==2);
[vxExpected, vyExpected] = voronoi([0 1 1 0 3 4 4 3],[0 0 1 1 0 0 1 1]);
assert(isequal(vx,vxExpected));
assert(isequal(vy,vyExpected));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: The nonconvex option adds seed points, so more edges
figNum = 20002;
titleString = sprintf('TEST case: The nonconvex option adds seed points, so more edges');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
vxConvex = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares, 0, []);
[vxNonconvex, vyNonconvex] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares, 1, []);

assert(size(vxNonconvex,1)==2);
assert(isequal(size(vxNonconvex),size(vyNonconvex)));
assert(size(vxNonconvex,2) > size(vxConvex,2));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: Without a figure number, nothing is drawn unless asked for
figNum = 20003;
titleString = sprintf('TEST case: Without a figure number, nothing is drawn unless asked for');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
close all;

squares = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
[vx, vy] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares, 0); % no plot handles asked for
assert(isequal(size(vx),size(vy)));
assert(isempty(findall(groot,'Type','figure')));

[~, ~, h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares, 0, -1); % fast mode never plots
assert(isempty(h));
assert(isempty(findall(groot,'Type','figure')));

[~, ~, h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares, 0); % asked for: drawn, as voronoi does
assert(all(isgraphics(h)));
close all;

%% TEST case: Lines between different polytopes cross no polytope (B017)
figNum = 20004;
titleString = sprintf('TEST case: Lines between different polytopes cross no polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A square above the sharp tip of a triangle, as in the demo
% script_demo_MapGen_voronoiBetweenObstacles, where a line between two
% points of the triangle cut through its tip
clear polytopes
polytopes(1).vertices = [4.2 0.8; 6.4 1.2; 5.6 2.8; 4.2 0.8];
polytopes(2).vertices = [4.6 4; 6.2 3.8; 6.6 5.2; 5.2 5.8; 4.6 4];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);

% Points along the edges, each once, and the polytope each belongs to
edgePoints = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.2, -1);
pointOwner = [];
for ith_poly = 1:2
    thesePoints = uniquetol([polytopes(ith_poly).vertices; edgePoints(ith_poly).vertices], 1e-9, 'ByRows', true);
    edgePoints(ith_poly).xv = thesePoints(:,1)';
    edgePoints(ith_poly).yv = thesePoints(:,2)';
    pointOwner = [pointOwner repmat(ith_poly, 1, size(thesePoints,1))]; %#ok<AGROW>
end
[vx, vy] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(edgePoints, 0, -1);

% The two points nearest to the middle of each line are those it separates
[~, nearestPoints] = mink(hypot(mean(vx)'-[edgePoints.xv], mean(vy)'-[edgePoints.yv]), 2, 2);
isBetween = pointOwner(nearestPoints(:,1)) ~= pointOwner(nearestPoints(:,2));
assert(any(isBetween));
assert(any(~isBetween));
for ith_line = find(isBetween)
    for ith_poly = 1:2
        insidePart = intersect(polyshape(polytopes(ith_poly).vertices(1:end-1,:)), [vx(:,ith_line) vy(:,ith_line)]);
        assert(isempty(insidePart));
    end
end


%% TEST case: the older form, with the options by position, gives the same
figNum = 20005;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
clear byName byNameFast byPosition byPositionFast
rng(1); % the same random numbers for each call
[byName{1:2}] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes, 1, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:2}] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes, 1, figNum);
rng(1);
[byNameFast{1:2}] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes, 1, FigNum=-1);
rng(1);
[byPositionFast{1:2}] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes, 1, -1);
assert(isequaln(byPosition,byName));
assert(isequaln(byNameFast,byName));
assert(isequaln(byPositionFast,byName));

%% TEST case: the figure number given both ways is an error
figNum = 20006;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes, 1, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:generateVoronoiDiagramBetweenPolytopes:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: inputs that are not allowed are errors
figNum = 20007;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
badCalls = {
    {5, 0}, 'badPolytopes'; % not a structure
    {rmfield(polytopes,'xv'), 0}, 'badPolytopes'; % no corners
    {polytopes, {1}}, 'badIsNonconvex'; % a cell array
    };
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:generateVoronoiDiagramBetweenPolytopes:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: an empty map, a column, and polytopes that vanished
figNum = 20008;
titleString = sprintf('TEST case: an empty map, a column, and polytopes that vanished');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

makeSquare = @(x,y) fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[x y; x+1 y; x+1 y+1; x y+1; x y]), 0, -1);
polytopes = [makeSquare(0,0) makeSquare(3,1) makeSquare(1,4)];
vanished = polytopes(1);
vanished.vertices = nan(4,2); vanished.xv = nan(1,3); vanished.yv = nan(1,3); vanished.area = 0;
for isNonconvex = 0:1
    [vx,vy] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes, isNonconvex);
    [vx2,vy2] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes([polytopes vanished]', isNonconvex);
    assert(isequal(vx,vx2) && isequal(vy,vy2));
    [vx,vy,h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes([]), isNonconvex, FigNum=figNum);
    assert(isequal(size(vx),[2 0]) && isequal(size(vy),[2 0]) && isempty(h));
end

%% TEST case: every side is cut in half, also the last one
figNum = 20009;
titleString = sprintf('TEST case: every side is cut in half, also the last one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The side from the last corner to the first is by far the shortest, 0.2.
% With the next longest, 3, half of it would be too long a step. Listing the
% same corners from another start must give the same diagram
corners = [0 0; 3 0; 3 3; 0 3; 0 0.2];
polytopeA = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',corners([1:5 1],:)), 1, -1);
polytopeB = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',corners([4 5 1 2 3 4],:)), 1, -1);
[vxA,vyA] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopeA, 1);
[vxB,vyB] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopeB, 1);
Nexpected = 2*3/0.1; % at least this many points on the two longest sides
assert(size(vxA,2) > Nexpected && size(vxB,2) > Nexpected);
assert(abs(size(vxA,2)-size(vxB,2)) < 0.1*size(vxA,2));

%% TEST case: polytopes that touch, and small maps far from the origin
figNum = 20010;
titleString = sprintf('TEST case: polytopes that touch, and small maps far from the origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Touching squares share corners; no warning may come from that
makeSquare = @(x,y) fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[x y; x+1 y; x+1 y+1; x y+1; x y]), 0, -1);
polytopes = [makeSquare(0,0) makeSquare(1,0) makeSquare(0,1)];
lastwarn('');
for isNonconvex = 0:1
    [vx,~] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(polytopes, isNonconvex);
    assert(~isempty(vx) && isempty(lastwarn));
end

% A map 0.4 wide, in UTM meters: the lines are those of the same map near
% (0,0), moved. The numbers there are about 1e-9 apart
place = [500000 4500000];
small = [makeSquare(0,0) makeSquare(3,1) makeSquare(1,3)];
near = small; far = small;
for ith_poly = 1:3
    near(ith_poly) = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',0.1*small(ith_poly).vertices), 0, -1);
    near(ith_poly).cost = 0;
    far(ith_poly) = near(ith_poly);
    far(ith_poly).vertices = near(ith_poly).vertices + place;
    far(ith_poly).xv = near(ith_poly).xv + place(1);
    far(ith_poly).yv = near(ith_poly).yv + place(2);
end
[vxNear,vyNear] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(near, 0);
[vxFar,vyFar,h] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(far, 0, FigNum=figNum);
isInside = @(x,y) all(abs(x)<1 & abs(y)<1, 1); % the lines that end near the map
linesNear = isInside(vxNear,vyNear); linesFar = isInside(vxFar-place(1),vyFar-place(2));
lengthNear = sum(hypot(diff(vxNear(:,linesNear)),diff(vyNear(:,linesNear))));
lengthFar  = sum(hypot(diff(vxFar(:,linesFar)),diff(vyFar(:,linesFar))));
assert(abs(lengthNear-lengthFar) < 1e-5);
allX = get(h(1),'XData');
assert(min(abs(allX-place(1))) < 1); % the drawn lines are at the place too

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

squares = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
[vx, vy] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares, 0, []);

[vxExpected, vyExpected] = voronoi([0 1 1 0 3 4 4 3],[0 0 1 1 0 0 1 1]);
assert(isequal(vx,vxExpected));
assert(isequal(vy,vyExpected));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
[vx, vy] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares, 0, -1);

[vxExpected, vyExpected] = voronoi([0 1 1 0 3 4 4 3],[0 0 1 1 0 0 1 1]);
assert(isequal(vx,vxExpected));
assert(isequal(vy,vyExpected));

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

    %% Fails because is_nonconvex is missing (too few inputs)
    squares = fcn_INTERNAL_makeSquares([0 0; 3 0], 1);
    fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(squares);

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
