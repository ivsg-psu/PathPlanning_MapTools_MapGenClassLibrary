% script_test_fcn_MapGen_polytopesFillFieldsFromVertices
% Tests: fcn_MapGen_polytopesFillFieldsFromVertices
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_07_02 by Sean Brennan, sbrennan@psu.edu
% - first write of script
% 
% 2023_01_15 by Sean Brennan, sbrennan@psu.edu
% - added figure number
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added DEMO case 10003 and TEST cases 20001 and 20002 for the 'CostSeed'
%   % option
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20003 to 20005: corners listed clockwise, and a single
%   % repeated point (B016)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with options by name
% - Added TEST cases 20006 to 20009: the older form, both forms at once, and
%   % inputs that are refused
% - Checks each case's own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20010 to 20013: which costs are kept (B040), and no polytopes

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

%% DEMO case: basic demo
figNum = 10001;
titleString = sprintf('DEMO case: basic demo');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];

% The call, exactly as you would type it:
%   polytopes - the polytopes, defined above, with only their corners
%   FigNum    - the figure to plot into (omit it for no plot)
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(1,length(polytopes))); 

% Check variable values
assert(isequal(polytopes.vertices,[0,0;4,2;2,4;0,0]));
assert(isequal(polytopes.xv,[0,4,2]));
assert(isequal(polytopes.yv,[0,2,4]));
assert(isequal(round(polytopes.distances,4),[4.4721;2.8284;4.4721]));
assert(isequal(polytopes.mean,[2,2]));
assert(isequal(polytopes.area,6));
assert(isequal(round(polytopes.max_radius,4),2.8284));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: two sets of vertices
figNum = 10002;
titleString = sprintf('DEMO case: two sets of vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(2).vertices = [10 10; 14 21; 12 41; 10 10];

% The call, exactly as you would type it:
%   IsNonconvex - 0 means that no polytope has an inward corner (this is
%                 also the default)
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, IsNonconvex=0, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(2,length(polytopes))); 

% Check variable values
assert(isequal(polytopes(1).vertices,[0,0;4,2;2,4;0,0]));
assert(isequal(polytopes(1).xv,[0,4,2]));
assert(isequal(polytopes(1).yv,[0,2,4]));
assert(isequal(round(polytopes(1).distances,4),[4.4721;2.8284;4.4721]));
assert(isequal(polytopes(1).mean,[2,2]));
assert(isequal(polytopes(1).area,6));
assert(isequal(round(polytopes(1).max_radius,4),2.8284));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: the same random costs each time, using CostSeed
figNum = 10003;
titleString = sprintf('DEMO case: the same random costs each time, using CostSeed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(2).vertices = [10 10; 14 21; 12 41; 10 10];

costSeed = 5;     % any whole number, 0 or larger: the same number gives the same costs

% Call the function twice
firstPolytopes  = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, CostSeed=costSeed, FigNum=figNum);
secondPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, CostSeed=costSeed, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable values: the same costs both times, from 0 to 1, and not
% the same for both polytopes
assert(isequal([firstPolytopes.cost],[secondPolytopes.cost]));
assert(all([firstPolytopes.cost]>=0 & [firstPolytopes.cost]<=1));
assert(firstPolytopes(1).cost~=firstPolytopes(2).cost);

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

%% TEST case: CostSeed after any number of the older inputs
figNum = 20001;
titleString = sprintf('TEST case: CostSeed after any number of the older inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(2).vertices = [10 10; 14 21; 12 41; 10 10];

result1 = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 'CostSeed', 5);
result2 = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, 'CostSeed', 5);
result3 = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, [], 'CostSeed', 5);
result4 = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1, 'CostSeed', 5);
assert(isequal(result1,result2));
assert(isequal(result1,result3));
assert(isequal(result1,result4));

% Another seed gives other costs
otherSeed = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1, 'CostSeed', 6);
assert(~isequal([result1.cost],[otherSeed.cost]));

%% TEST case: CostSeed leaves MATLAB's own random numbers alone
figNum = 20002;
titleString = sprintf('TEST case: CostSeed leaves MATLAB''s own random numbers alone');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(2).vertices = [10 10; 14 21; 12 41; 10 10];

stateBefore = rng;
fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1, 'CostSeed', 5);
assert(isequal(stateBefore,rng));

% Without CostSeed, or with an empty one, the costs come from MATLAB's own
% random numbers, one per polytope in order, as in earlier releases
rng(1); expectedCosts = [rand rand];
rng(1); noSeed    = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);
rng(1); emptySeed = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1, 'CostSeed', []);
assert(isequal(expectedCosts,[noSeed.cost]));
assert(isequal(expectedCosts,[emptySeed.cost]));

%% TEST case: corners listed clockwise give the same polytope (B016)
figNum = 20003;
titleString = sprintf('TEST case: corners listed clockwise give the same polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear counterClockwise clockwise
counterClockwise.vertices = [0 0; 4 0; 4 1; 0 3; 0 0];
clockwise.vertices = flipud(counterClockwise.vertices);

for is_nonconvex = [0 1]
    expected = fcn_MapGen_polytopesFillFieldsFromVertices(counterClockwise, is_nonconvex, -1, 'CostSeed', 5);
    result   = fcn_MapGen_polytopesFillFieldsFromVertices(clockwise,        is_nonconvex, -1, 'CostSeed', 5);

    % The corners are turned around, and every field agrees with them
    assert(isequal(result,expected));
    assert(isequal([result.xv' result.yv'],result.vertices(1:end-1,:)));

    % The center of this trapezoid, by hand
    assert(max(abs(result.mean-[5/3 13/12]))<1e-12);
end

%% TEST case: a shape with an inward corner, listed clockwise (B016)
figNum = 20004;
titleString = sprintf('TEST case: a shape with an inward corner, listed clockwise');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear lShape
lShape.vertices = flipud([0 0; 4 0; 4 1; 1 1; 1 3; 0 3; 0 0]);
result = fcn_MapGen_polytopesFillFieldsFromVertices(lShape, 1, -1);

% The center, by hand, is [1.5 1]: see the test script of
% fcn_MapGen_polytopeCentroidAndArea. The radii are measured from there
assert(max(abs(result.mean-[1.5 1]))<1e-12);
assert(abs(result.area-6)<1e-12);
assert(max(abs(result.radii-sqrt(sum((lShape.vertices(1:end-1,:)-[1.5 1]).^2,2))))<1e-12);

% The corners keep their order, and every field agrees with them
assert(isequal(result.vertices,lShape.vertices));
assert(isequal([result.xv' result.yv'],result.vertices(1:end-1,:)));

%% TEST case: a polytope that is a single repeated point keeps its place
figNum = 20005;
titleString = sprintf('TEST case: a polytope that is a single repeated point keeps its place');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear onePoint
onePoint.vertices = [2 3; 2 3; 2 3; 2 3];
result = fcn_MapGen_polytopesFillFieldsFromVertices(onePoint, 0, -1);
assert(isequal(result.mean,[2 3]));
assert(isequal(result.area,0));
assert(isequal(result.xv,[2 2 2]));
assert(isequal(result.yv,[3 3 3]));

%% TEST case: the older form, by position, gives the same
figNum = 20006;
titleString = sprintf('TEST case: the older form, by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(2).vertices = [10 10; 14 10; 14 11; 11 11; 11 13; 10 13; 10 10]; % with an inward corner

byName = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, IsNonconvex=1, CostSeed=5, FigNum=figNum);
NlinesByName = numel(findobj(figHandle,'Type','line'));
limitsByName = axis(figHandle.CurrentAxes);
clf(figHandle);
byPosition = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, figNum, 'CostSeed', 5);
assert(isequal(byName,byPosition));
assert(isequal(NlinesByName,2)); % the outlines, and the centers
assert(isequal(numel(findobj(figHandle,'Type','line')),NlinesByName));
assert(isequal(axis(figHandle.CurrentAxes),limitsByName));

% Without a plot, and in fast mode
assert(isequal(byName,fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, 'CostSeed', 5)));
assert(isequal(byName,fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, -1, 'CostSeed', 5)));
assert(isequal(byName,fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, IsNonconvex=1, CostSeed=5, FigNum=-1)));

%% TEST case: an option given both ways is an error
figNum = 20007;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytope = struct('vertices',[0 0; 4 2; 2 4; 0 0]);
bothWays = {{0, 'IsNonconvex',0}; {0, -1, 'FigNum',-1}; {[], figNum, 'FigNum',figNum}; {1, -1, 'IsNonconvex',1}};
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopesFillFieldsFromVertices(polytope, bothWays{ith_case}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesFillFieldsFromVertices:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20008;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Polytopes without corners
badPolytopes = {[]; 5; 'text'; struct('xv',[0 1])};
for ith_case = 1:size(badPolytopes,1)
    errorID = '';
    try
        fcn_MapGen_polytopesFillFieldsFromVertices(badPolytopes{ith_case}, FigNum=figNum);
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesFillFieldsFromVertices:badPolytopes'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Cost seeds that are not one whole number from 0 to 2^32-1
polytope = struct('vertices',[0 0; 4 2; 2 4; 0 0]);
badSeeds = {-1; 1.5; [1 2]; NaN; Inf; 2^32; 'a'; {1}; true};
for ith_case = 1:size(badSeeds,1)
    errorID = '';
    try
        fcn_MapGen_polytopesFillFieldsFromVertices(polytope, CostSeed=badSeeds{ith_case}, FigNum=figNum);
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesFillFieldsFromVertices:badCostSeed'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: an inward corner is an error, unless IsNonconvex is 1
figNum = 20009;
titleString = sprintf('TEST case: an inward corner is an error, unless IsNonconvex is 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

lShape = struct('vertices',[0 0; 4 0; 4 1; 1 1; 1 3; 0 3; 0 0]);
result = fcn_MapGen_polytopesFillFieldsFromVertices(lShape, IsNonconvex=1);
assert(abs(result.area-6)<1e-12);

errorMessage = '';
try
    evalc('fcn_MapGen_polytopesFillFieldsFromVertices(lShape);'); % evalc hides the printed corners
catch ME
    errorMessage = ME.message;
end
assert(contains(errorMessage,'counter-clockwise'));


%% TEST case: a polytope that has a cost keeps it (B040)
figNum = 20010;
titleString = sprintf('TEST case: a polytope that has a cost keeps it (B040)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Two obstacles, each with its own cost
polytopes = struct('vertices',{[0 0; 4 0; 4 1; 0 1; 0 0], [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.25;  polytopes(1).parent_poly_id = 7;
polytopes(2).cost = 0.75;  polytopes(2).parent_poly_id = 9;

for figureInput = {[], -1}
    result = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, FigNum=figureInput{1});
    assert(isequal([result.cost],[0.25 0.75]));
    assert(isequal([result.parent_poly_id],[7 9]));
end

% Also a cost of zero, or a large one
polytopes(1).cost = 0;  polytopes(2).cost = 12;
result = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes);
assert(isequal([result.cost],[0 12]));

%% TEST case: only the polytopes without a cost get a random one, and always the same one
figNum = 20011;
titleString = sprintf('TEST case: only the polytopes without a cost get a random one, and always the same one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = struct('vertices',{[0 0; 1 0; 1 1; 0 0], [2 0; 3 0; 3 1; 2 0], [4 0; 5 0; 5 1; 4 0]},'cost',{[],0.5,[]});
rng(3); expectedNumbers = rand(1,4);
rng(3); result = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes);  nextNumber = rand;
assert(isequal([result.cost],[expectedNumbers(1) 0.5 expectedNumbers(3)]));

% Code that uses random numbers after the call gets the same ones as after a
% call with polytopes that have no costs at all
assert(isequal(nextNumber,expectedNumbers(4)));

%% TEST case: CostSeed gives new costs to all, also to those that have one
figNum = 20012;
titleString = sprintf('TEST case: CostSeed gives new costs to all, also to those that have one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Two obstacles, each with its own cost
polytopes = struct('vertices',{[0 0; 4 0; 4 1; 0 1; 0 0], [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.25;  polytopes(1).parent_poly_id = 7;
polytopes(2).cost = 0.75;  polytopes(2).parent_poly_id = 9;

withCosts    = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, CostSeed=5);
withoutCosts = fcn_MapGen_polytopesFillFieldsFromVertices(rmfield(polytopes,'cost'), CostSeed=5);
assert(isequal([withCosts.cost],[withoutCosts.cost]));
assert(~any([withCosts.cost]==[0.25 0.75]));

%% TEST case: no polytopes at all come back with all the fields
figNum = 20013;
titleString = sprintf('TEST case: no polytopes at all come back with all the fields');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

result = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',{}));
assert(isempty(result));
assert(isequal(sort(fieldnames(result)),sort(fieldnames(fcn_MapGen_polytopeFillEmptyPoly(-1)))));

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

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];

% Call the function
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, FigNum=[]);

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(1,length(polytopes))); 

% Check variable values
assert(isequal(polytopes.vertices,[0,0;4,2;2,4;0,0]));
assert(isequal(polytopes.xv,[0,4,2]));
assert(isequal(polytopes.yv,[0,2,4]));
assert(isequal(round(polytopes.distances,4),[4.4721;2.8284;4.4721]));
assert(isequal(polytopes.mean,[2,2]));
assert(isequal(polytopes.area,6));
assert(isequal(round(polytopes.max_radius,4),2.8284));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];

% Call the function
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, FigNum=-1);

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(1,length(polytopes))); 

% Check variable values
assert(isequal(polytopes.vertices,[0,0;4,2;2,4;0,0]));
assert(isequal(polytopes.xv,[0,4,2]));
assert(isequal(polytopes.yv,[0,2,4]));
assert(isequal(round(polytopes.distances,4),[4.4721;2.8284;4.4721]));
assert(isequal(polytopes.mean,[2,2]));
assert(isequal(polytopes.area,6));
assert(isequal(round(polytopes.max_radius,4),2.8284));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];

is_nonconvex = 0;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, IsNonconvex=is_nonconvex, FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, IsNonconvex=is_nonconvex, FigNum=-1);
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

    %% Fails because the structure has no corners
    fcn_MapGen_polytopesFillFieldsFromVertices(struct('xv',[0 1]));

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

