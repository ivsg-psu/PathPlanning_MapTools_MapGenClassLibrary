% script_test_fcn_MapGen_statsPolytopes
% Tests: fcn_MapGen_statsPolytopes
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_07_12 by Sean Brennan, sbrennan@psu.edu
% - first write of script
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20001 to 20003: maps where sample lines miss every
%   % polytope (B010)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed
% - Added TEST cases 20007 and 20008: every stored map (B029), and debug
%   % mode (B030)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST case 20007 checks the angles too, and TEST case 20009 the same
%   % polytopes in both directions (B034)
% - DEMO case 10003, shrinking from the edges, runs again

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: statistics on Halton set [200 220]
figNum = 10001;
titleString = sprintf('DEMO case: statistics on Halton set [200 220]');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_loadExampleData([200 220]);

% Call the function
polyMapStats = fcn_MapGen_statsPolytopes(polytopes, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polyMapStats));

% Check variable sizes
% Too many

% Check variable values
% Too many

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% DEMO case: statistics on Halton set [200 220] with radial shrinkage
figNum = 10002;
titleString = sprintf('DEMO case: statistics on Halton set [200 220] with shrinkage');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_loadExampleData([200 220]);

shrinkage = 0.1;
% Shrink all polytopes by a gap using radial shrinking
shrunkPolytopes = polytopes;
for ith_poly = 1:length(polytopes)
    orig_radius = polytopes(ith_poly).max_radius;
    des_rad = orig_radius - shrinkage;

    shrunkPolytopes(ith_poly) =...
        fcn_MapGen_polytopeShrinkToRadius(...
        polytopes(ith_poly),des_rad, -1);
end

% Call the function
polyMapStats = fcn_MapGen_statsPolytopes(shrunkPolytopes, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polyMapStats));

% Check variable sizes
% Too many

% Check variable values
% Too many

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: statistics on Halton set [200 301] with shrinkage from edge
figNum = 10003;
titleString = sprintf('DEMO case: statistics on Halton set [200 220] with shrinkage');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_loadExampleData([200 301]);

% Cut the same distance off every side of every polytope
shrinkage = 0.001;
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes, shrinkage, -1);

% Call the function
polyMapStats = fcn_MapGen_statsPolytopes(shrunkPolytopes, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polyMapStats));

% Check variable values: the polytopes got smaller
assert(polyMapStats.occupied_area < sum([polytopes.area]));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: one flat polytope, every seed (B010)
figNum = 20001;
titleString = sprintf('TEST case: one flat polytope, every seed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear polytopes
polytopes(1).vertices = [0 0; 4 0; 4 1; 0 1; 0 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);

% The function picks its sample lines at random, so try many seeds. Before
% the fix, all 40 calls stopped with an error.
for seed = 1:40
    rng(seed);
    polyMapStats = fcn_MapGen_statsPolytopes(polytopes, (-1));

    % Every line inside this map crosses the one polytope
    assert(isequal(polyMapStats.experimental_linear_density,ones(10,1)));
    assert(isequal(polyMapStats.experimental_linear_density_mean,1));
end

%% TEST case: a line that misses every polytope counts as 0 (B010)
figNum = 20002;
titleString = sprintf('TEST case: a line that misses every polytope counts as 0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Two unit squares, with an empty band between them from y = 1 to y = 9
clear polytopes
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes(2).vertices = [0 9; 1 9; 1 10; 0 10; 0 9];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);

for seed = 1:40
    rng(seed);
    polyMapStats = fcn_MapGen_statsPolytopes(polytopes, (-1));

    % All the density lines are in the empty band: the margin is 2 radii,
    % 1.41, at the top and the bottom
    assert(all(polyMapStats.experimental_linear_density_ySampling>1));
    assert(all(polyMapStats.experimental_linear_density_ySampling<9));
    assert(isequal(polyMapStats.experimental_linear_density,zeros(10,1)));

    % No line hits a polytope, so no path width can be found
    assert(all(polyMapStats.ratio_overlaps==0));
    assert(isnan(polyMapStats.maxSimilarPathWidth));
end

%% TEST case: some lines hit, some miss (B010)
figNum = 20003;
titleString = sprintf('TEST case: some lines hit, some miss');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% As above, with a third square in the middle, from y = 4 to y = 6
clear polytopes
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes(2).vertices = [0 9; 1 9; 1 10; 0 10; 0 9];
polytopes(3).vertices = [0 4; 2 4; 2 6; 0 6; 0 4];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);

for seed = 1:40
    rng(seed);
    polyMapStats = fcn_MapGen_statsPolytopes(polytopes, (-1));

    % Work out the right answer for each line from its y value
    yLines = polyMapStats.experimental_linear_density_ySampling;
    expectedHits = double(yLines<=1) + double(yLines>=9) + double(yLines>=4 & yLines<=6);
    assert(any(expectedHits==0) && any(expectedHits==1));
    assert(isequal(polyMapStats.experimental_linear_density,expectedHits));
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
[byName{1:1}] = fcn_MapGen_statsPolytopes(polytopes, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:1}] = fcn_MapGen_statsPolytopes(polytopes, figNum);
rng(1);
[byNameFast{1:1}] = fcn_MapGen_statsPolytopes(polytopes, FigNum=-1);
rng(1);
[byPositionFast{1:1}] = fcn_MapGen_statsPolytopes(polytopes, -1);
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
        fcn_MapGen_statsPolytopes(polytopes, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:statsPolytopes:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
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
        fcn_MapGen_statsPolytopes(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:statsPolytopes:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: every stored map has statistics (B029)
% Before the fix, maps 2 to 5 stopped (they have polytopes with more than 20
% vertices), and map 8 (it has no fields radii and mean_radius)
figNum = 20007;
titleString = sprintf('TEST case: every stored map has statistics');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for mapIndex = 1:9
    polytopes = fcn_MapGen_loadTestMap(mapIndex, [], -1);
    polyMapStats = fcn_MapGen_statsPolytopes(polytopes, FigNum=-1);

    % The same numbers, worked out from the vertices alone
    Nvertices = 0;
    perimeter = 0;
    lowestY   = zeros(1,numel(polytopes));
    highestY  = zeros(1,numel(polytopes));
    for ith_poly = 1:numel(polytopes)
        sides = diff(polytopes(ith_poly).vertices);
        Nvertices = Nvertices + size(sides,1);
        perimeter = perimeter + sum(sqrt(sum(sides.^2,2)));
        lowestY(ith_poly)  = min(polytopes(ith_poly).vertices(:,2));
        highestY(ith_poly) = max(polytopes(ith_poly).vertices(:,2));
    end
    assert(isequal(polyMapStats.NtotalVertices,Nvertices), 'map %.0f', mapIndex);
    assert(isequal(polyMapStats.Nangles,Nvertices), 'map %.0f', mapIndex);
    assert(abs(polyMapStats.total_perimeter-perimeter)<1e-6*perimeter, 'map %.0f', mapIndex);

    % A level line crosses a polytope if it is between its lowest and its
    % highest vertex
    yLines = polyMapStats.experimental_linear_density_ySampling;
    expectedHits = sum(yLines>=lowestY & yLines<=highestY, 2);
    assert(isequal(polyMapStats.experimental_linear_density,expectedHits), 'map %.0f', mapIndex);

    % The inside angles of N corners add up to (N-2)*180 degrees, whichever
    % way the corners run (B034). Each one also agrees with MATLAB's
    % polyshape: a point just inside the corner's middle direction is
    % inside the polytope
    insideAngles = polyMapStats.angle_column_no_nan;
    neededSum = (Nvertices-2*numel(polytopes))*180;
    assert(abs(polyMapStats.average_vertex_angle-neededSum/Nvertices)<1e-6, 'map %.0f', mapIndex);
    ith_angle = 0;
    for ith_poly = 1:numel(polytopes)
        corners = polytopes(ith_poly).vertices(1:end-1,:);
        for ith_corner = 1:size(corners,1)
            ith_angle = ith_angle+1;
            toNext     = corners(mod(ith_corner,end)+1,:)-corners(ith_corner,:);
            toPrevious = corners(mod(ith_corner-2,end)+1,:)-corners(ith_corner,:);
            % The angle between the two sides, 0 to 180 degrees
            between = 2*atan2(norm(toNext/norm(toNext)-toPrevious/norm(toPrevious)),norm(toNext/norm(toNext)+toPrevious/norm(toPrevious)));
            assert(min(abs(insideAngles(ith_angle)-[between 2*pi-between]))<1e-6, 'map %.0f', mapIndex);
        end
    end
end

%% TEST case: the direction of the corners makes no difference (B034)
figNum = 20009;
titleString = sprintf('TEST case: the direction of the corners makes no difference');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A square, and an L shape with a corner that points inward, far from the
% origin. The fields of the clockwise ones are filled in by hand, since
% fcn_MapGen_polytopesFillFieldsFromVertices would turn the square around
clear polytopes
polytopes(1).vertices = [500 500] + [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes(2).vertices = [500 500] + [3 0; 5 0; 5 1; 4 1; 4 2; 3 2; 3 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, -1);
clockwise = polytopes;
for ith_poly = 1:2
    clockwise(ith_poly).vertices  = flipud(polytopes(ith_poly).vertices);
    clockwise(ith_poly).xv        = clockwise(ith_poly).vertices(1:end-1,1)';
    clockwise(ith_poly).yv        = clockwise(ith_poly).vertices(1:end-1,2)';
    clockwise(ith_poly).distances = flipud(polytopes(ith_poly).distances);
end
rng(1); stats = fcn_MapGen_statsPolytopes(polytopes, FigNum=-1);
rng(1); clockwiseStats = fcn_MapGen_statsPolytopes(clockwise, FigNum=-1);

% 9 angles of 90 degrees and one of 270
assert(abs(stats.average_vertex_angle-108)<1e-9);
assert(max(abs(sort(stats.angle_column_no_nan)-[ones(9,1); 3]*pi/2))<1e-9);

% Every statistic is the same, but for the order of the lists
for thisField = fieldnames(stats)'
    oneWay   = sort(stats.(thisField{1})(:));
    otherWay = sort(clockwiseStats.(thisField{1})(:));
    assert(max(abs(oneWay-otherWay))<1e-9, 'field %s', thisField{1});
end

%% TEST case: no polytopes at all is a clear error
figNum = 20010;
titleString = sprintf('TEST case: no polytopes at all is a clear error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

errorID = '';
try
    fcn_MapGen_statsPolytopes(repmat(fcn_MapGen_polytopeFillEmptyPoly(-1),1,0));
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:statsPolytopes:noPolytopes'), 'error ID "%s"', errorID);

%% TEST case: debug mode runs to its end (B030)
figNum = 20008;
titleString = sprintf('TEST case: debug mode runs to its end');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_loadExampleData([1 5]);
rng(1);
normalStats = fcn_MapGen_statsPolytopes(polytopes, FigNum=-1);

% Debug mode is set from outside, and put back also if the call fails
oldFlags = {getenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS'), getenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG')};
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS','1');
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG','1');
debugError = [];
rng(1);
try
    debugStats = fcn_MapGen_statsPolytopes(polytopes, FigNum=figNum);
catch debugError
end
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS',oldFlags{1});
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG',oldFlags{2});
if ~isempty(debugError)
    rethrow(debugError);
end
assert(isequaln(debugStats,normalStats));

% Its three debug figures have something in them
for debugNumber = 999978:999980
    debugHandle = findall(groot,'Type','figure','Number',debugNumber);
    assert(isscalar(debugHandle) && ~isempty(findobj(debugHandle,'Type','axes')));
    close(debugHandle);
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

polytopes = fcn_INTERNAL_loadExampleData([200 220]);

% Call the function
polyMapStats = fcn_MapGen_statsPolytopes(polytopes, ([]));

% Check variable types
assert(isstruct(polyMapStats));

% Check variable sizes
% Too many

% Check variable values
% Too many

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

polytopes = fcn_INTERNAL_loadExampleData([200 220]);

% Call the function
polyMapStats = fcn_MapGen_statsPolytopes(polytopes, (-1));

% Check variable types
assert(isstruct(polyMapStats));

% Check variable sizes
% Too many

% Check variable values
% Too many

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

polytopes = fcn_INTERNAL_loadExampleData([200 220]);

Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    polyMapStats = fcn_MapGen_statsPolytopes(polytopes, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    polyMapStats = fcn_MapGen_statsPolytopes(polytopes, (-1));
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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

%% Fail conditions
if 1==0
    %

end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§


%% fcn_INTERNAL_loadExampleData
function polytopes = fcn_INTERNAL_loadExampleData(range)
seedGeneratorNames = 'haltonset';
seedGeneratorRanges = range;
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));
end % Ends fcn_INTERNAL_loadExampleData