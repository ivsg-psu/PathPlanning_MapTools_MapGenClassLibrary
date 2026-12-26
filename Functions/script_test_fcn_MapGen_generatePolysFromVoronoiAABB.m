% script_test_fcn_MapGen_generatePolysFromVoronoiAABB
% Tests: fcn_MapGen_generatePolysFromVoronoiAABB
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_07_02 by Sean Brennan, sbrennan@psu.edu
% - first write of script
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20001 and 20002: the cells fill the box for any seed
%   % points, also outside the box (B012)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The DEMO cases show the new form of the call, with options by name
% - Added TEST cases: the older form gives the same, both forms at once are
%   % an error, and which inputs are refused
% - Each plotting case checks its own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20006 and 20007: few seed points (B032), and the plot
%   % of a stretched map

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

%% DEMO case: basic demo filling polytopes from tiling
figNum = 10001;
titleString = sprintf('DEMO case: basic demo filling polytopes from tiling');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

[seedPoints, V, C] = fcn_INTERNAL_loadExampleData;

AABB = [0 0 1 1];
stretch = [1 1];

% The call, exactly as you would type it:
%   seedPoints - the scattered points, one [x y] in each row
%   V, C       - their Voronoi cells, from [V,C] = voronoin(seedPoints)
%   AABB       - the box that the map must fill, [xmin ymin xmax ymax]
%   stretch    - how much to stretch the map in x and y
%   FigNum     - the figure to plot into (omit it for no plot)
polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, V, C, AABB, stretch, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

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
Npolytopes = length(seedPoints(:,1));
assert(isequal(Npolytopes,length(polytopes))); 

% Check variable values
% (cannot check - random)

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

%% TEST case: cells fill the box for any seed points (B012)
figNum = 20001;
titleString = sprintf('TEST case: cells fill the box for any seed points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

AABB = [0 0 1 1];
stretch = [1 1];

% Halton points 1 to N stopped with an error for these N
haltonPoints = scramble(haltonset(2),'RR2');
for Nseeds = [5:16 24:27]
    seedPoints = haltonPoints(1:Nseeds,:);
    [V,C] = voronoin(seedPoints);
    polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,AABB, stretch, (-1));
    assert(isequal(Nseeds,length(polytopes)));
    assert(abs(sum([polytopes.area])-1)<1e-6);
end

% So did 162 of 200 random sets of 10 points, and 44 of 200 sets of 100
randomStream = RandStream('mt19937ar','Seed',1);
for Nseeds = [10 25 50 100]
    for ith_set = 1:20
        seedPoints = rand(randomStream,Nseeds,2);
        [V,C] = voronoin(seedPoints);
        polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,AABB, stretch, (-1));
        assert(isequal(Nseeds,length(polytopes)));
        assert(abs(sum([polytopes.area])-1)<1e-6);
    end
end

%% TEST case: seed points outside the box (B012)
figNum = 20002;
titleString = sprintf('TEST case: seed points outside the box');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The cells still fill the box. A cell with no part in the box is left out
AABB = [0.2 0.1 0.9 0.8];
haltonPoints = scramble(haltonset(2),'RR2');
seedPoints = haltonPoints(1:60,:);
[V,C] = voronoin(seedPoints);
polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,AABB, [1 1], (-1));
assert(length(polytopes)<60);
assert(abs(sum([polytopes.area])-0.49)<1e-6); % the box is 0.7 by 0.7

%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20003;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

[seedPoints, V, C] = fcn_INTERNAL_loadExampleData;
rng(1);
[byName, verticesByName] = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,[0 0 1 1], [2 1], FigNum=figNum);
NlinesByName = numel(findobj(figHandle,'Type','line'));
clf(figHandle);
rng(1);
[byPosition, verticesByPosition] = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,[0 0 1 1], [2 1], figNum);
assert(isequaln(byName,byPosition));
assert(isequaln(verticesByName,verticesByPosition));
assert(isequal(NlinesByName,4)); % polytopes, cells, seed points and means
assert(isequal(NlinesByName, numel(findobj(figHandle,'Type','line'))));

%% TEST case: the figure number given both ways is an error
figNum = 20004;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[seedPoints, V, C] = fcn_INTERNAL_loadExampleData;
fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,[0 0 1 1],[1 1],-1,FigNum=-1)}, {'bothForms'});

%% TEST case: inputs that are refused
figNum = 20005;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[seedPoints, V, C] = fcn_INTERNAL_loadExampleData;
badSeedPoints = {[]; 'text'; {0.5 0.5}; [seedPoints seedPoints]; [seedPoints; NaN 0]; seedPoints>0.5};
badStretches  = {[]; 'ab'; {1 1}; [1 1 1]; [1; 1]; [1 NaN]; [true true]; [1 1; 1 1]};
for ith_case = 1:numel(badSeedPoints)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromVoronoiAABB(badSeedPoints{ith_case},V,C,[0 0 1 1],[1 1])}, {'badSeedPoints'});
end
for ith_case = 1:numel(badStretches)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,[0 0 1 1],badStretches{ith_case})}, {'badStretch'});
end

%% TEST case: 1, 2 or 3 seed points, also in one line (B032)
figNum = 20006;
titleString = sprintf('TEST case: 1, 2 or 3 seed points, also in one line (B032)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% voronoin cannot find these cells, so V and C are empty
fewSeedPoints = {[0.3 0.4]; [0.3 0.4; 0.7 0.6]; [0.2 0.3; 0.8 0.4; 0.5 0.9]; ...
    [0.2 0.2; 0.5 0.5; 0.8 0.8]; [0.2 0.5; 0.5 0.5; 0.8 0.5]};
for ith_set = 1:numel(fewSeedPoints)
    seedPoints = fewSeedPoints{ith_set};
    polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, [], {}, [0 0 1 1], [2 3]);
    assert(isequal(numel(polytopes),size(seedPoints,1)));
    assert(abs(sum([polytopes.area])-6)<1e-6, 'set %.0f', ith_set);
end

% A repeated seed point counts once
polytopes = fcn_MapGen_generatePolysFromVoronoiAABB([0.2 0.3; 0.7 0.6; 0.2 0.3], [], {}, [0 0 1 1], [1 1]);
assert(isequal(numel(polytopes),2) && abs(sum([polytopes.area])-1)<1e-6);

%% TEST case: the plot of a stretched map, far from the origin
figNum = 20007;
titleString = sprintf('TEST case: the plot of a stretched map, far from the origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

[seedPoints, V, C] = fcn_INTERNAL_loadExampleData;
polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints+[1000 0], V+[1000 0], C, [1000 0 1001 1], [2 1], FigNum=figNum);
axesHandle = findobj(figHandle,'Type','axes');
limits = axis(axesHandle); % little more than the stretched box, from 2000 to 2002
assert(limits(1)>=1999 && limits(2)<=2003 && limits(3)>=-1 && limits(4)<=2);
seedLine = findobj(axesHandle,'DisplayName','seedPoints');
for ith_poly = 1:numel(polytopes)
    assert(inpolygon(seedLine.XData(ith_poly),seedLine.YData(ith_poly),polytopes(ith_poly).vertices(:,1),polytopes(ith_poly).vertices(:,2)));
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

[seedPoints, V, C] = fcn_INTERNAL_loadExampleData;

AABB = [0 0 1 1];
stretch = [1 1];

% Call the function
polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,AABB, stretch, ([]));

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
Npolytopes = length(seedPoints(:,1));
assert(isequal(Npolytopes,length(polytopes))); 

% Check variable values
% (cannot check - random)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[seedPoints, V, C] = fcn_INTERNAL_loadExampleData;

AABB = [0 0 1 1];
stretch = [1 1];

% Call the function
polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,AABB, stretch, (-1));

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
Npolytopes = length(seedPoints(:,1));
assert(isequal(Npolytopes,length(polytopes))); 

% Check variable values
% (cannot check - random)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

[seedPoints, V, C] = fcn_INTERNAL_loadExampleData;

AABB = [0 0 1 1];
stretch = [1 1];

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,AABB, stretch, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints,V,C,AABB, stretch, (-1));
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
function [seedPoints, V, C] = fcn_INTERNAL_loadExampleData
% pull halton set
halton_points = haltonset(2);
points_scrambled = scramble(halton_points,'RR2'); % scramble values

% pick values from halton set
Halton_range = [1801 1901];
low_pt = Halton_range(1,1);
high_pt = Halton_range(1,2);
seedPoints = points_scrambled(low_pt:high_pt,:);
[V,C] = voronoin(seedPoints);

end % Ends fcn_INTERNAL_loadExampleData

%% fcn_INTERNAL_checkErrors
function fcn_INTERNAL_checkErrors(functionCalls, errorNames)
% Makes each call, and checks that it stops with the error of this name
for ith_call = 1:numel(functionCalls)
    errorID = '(no error)';
    try
        functionCalls{ith_call}();
    catch ME
        errorID = ME.identifier;
    end
    expectedID = ['MapGen:generatePolysFromVoronoiAABB:' errorNames{ith_call}];
    assert(strcmp(errorID,expectedID), 'call %.0f: expected the error "%s", but it was "%s"', ith_call, expectedID, errorID);
end
end % Ends fcn_INTERNAL_checkErrors
