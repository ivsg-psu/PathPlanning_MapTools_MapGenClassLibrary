% script_test_fcn_MapGen_polytopesFillFieldsFromVertices
% Tests: fcn_MapGen_polytopesFillFieldsFromVertices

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
figure(figNum); clf;

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];

is_nonconvex = 0;

% Call the function
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), (figNum));

sgtitle(titleString, 'Interpreter','none');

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

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: two sets of vertices
figNum = 10002;
titleString = sprintf('DEMO case: two sets of vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(2).vertices = [10 10; 14 21; 12 41; 10 10];

is_nonconvex = 0;

% Call the function
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), (figNum));

sgtitle(titleString, 'Interpreter','none');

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

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the same random costs each time, using CostSeed
figNum = 10003;
titleString = sprintf('DEMO case: the same random costs each time, using CostSeed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(2).vertices = [10 10; 14 21; 12 41; 10 10];

is_nonconvex = 0; % 0 means that all the polytopes are convex
costSeed = 5;     % any whole number, 0 or larger: the same number gives the same costs

% Call the function twice
firstPolytopes  = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), (figNum), 'CostSeed', costSeed);
secondPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), (figNum), 'CostSeed', costSeed);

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

is_nonconvex = 0;

% Call the function
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), ([]));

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

is_nonconvex = 0;

% Call the function
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), (-1));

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
    polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, (is_nonconvex), (-1));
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


% %% fcn_INTERNAL_loadExampleData
% function [seed_points, V, C] = fcn_INTERNAL_loadExampleData
%
%
% % pull halton set
% halton_points = haltonset(2);
% points_scrambled = scramble(halton_points,'RR2'); % scramble values
%
% % pick values from halton set
% Halton_range = [1801 1901];
% low_pt = Halton_range(1,1);
% high_pt = Halton_range(1,2);
% seed_points = points_scrambled(low_pt:high_pt,:);
% [V,C] = voronoin(seed_points);
% % V = V.*stretch;
% end % Ends fcn_INTERNAL_loadExampleData