% script_test_fcn_MapGen_generatePolysFromVoronoiAABBWithTiling
% Tests: fcn_MapGen_generatePolysFromVoronoiAABBWithTiling
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2023_03_13 by Sean Brennan, sbrennan@psu.edu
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
% - The DEMO cases show the new form of the call, with options by name
% - Added TEST cases: the older form gives the same, both forms at once are
%   % an error, and which inputs are refused
% - Each plotting case checks its own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20004 to 20008: few seed points (B032), cells with many
%   % corners and widely spread seed points, the plot of a stretched map,
%   % debug mode, and large coordinates (B049)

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

[seedPoints, ~, ~] = fcn_INTERNAL_loadExampleData;

AABB = [0 0 1 1];
stretch = [1 1];

% The call, exactly as you would type it:
%   seedPoints - the scattered points, one [x y] in each row
%   AABB       - the box that is repeated, [xmin ymin xmax ymax]
%   stretch    - how much to stretch the map in x and y
%   FigNum     - the figure to plot into (omit it for no plot)
[polytopes, allVertices] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, AABB, stretch, FigNum=figNum);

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
assert(isnumeric(allVertices));

% Check variable sizes
Npolytopes = length(seedPoints(:,1));
assert(isequal(Npolytopes,length(polytopes))); 
assert(size(allVertices,2)==3);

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

%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20001;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

seedPoints = fcn_INTERNAL_loadExampleData;
rng(1);
[byName, verticesByName] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [0 0 1 1], [2 1], FigNum=figNum);
NlinesByName = numel(findobj(figHandle,'Type','line'));
clf(figHandle);
rng(1);
[byPosition, verticesByPosition] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [0 0 1 1], [2 1], figNum);
assert(isequaln(byName,byPosition));
assert(isequaln(verticesByName,verticesByPosition));
assert(isequal(NlinesByName,4)); % polytopes, cells, seed points and means
assert(isequal(NlinesByName, numel(findobj(figHandle,'Type','line'))));

% The polytopes tile: together they are as large as the box (times stretch)
assert(abs(sum([byName.area])-2)<1e-6);

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

seedPoints = fcn_INTERNAL_loadExampleData;
fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints,[0 0 1 1],[1 1],-1,FigNum=-1)}, {'bothForms'});

%% TEST case: inputs that are refused
figNum = 20003;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

seedPoints = fcn_INTERNAL_loadExampleData;
badSeedPoints = {[]; 'text'; {0.5 0.5}; [seedPoints seedPoints]; [seedPoints; NaN 0]; seedPoints>0.5};
badBoxes      = {[]; 'abcd'; {0 0 1 1}; [0 0 1]; [0; 0; 1; 1]; [0 0 1 NaN]};
badStretches  = {[]; 'ab'; {1 1}; [1 1 1]; [1; 1]; [1 NaN]; [true true]; [1 1; 1 1]};
for ith_case = 1:numel(badSeedPoints)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(badSeedPoints{ith_case},[0 0 1 1],[1 1])}, {'badSeedPoints'});
end
for ith_case = 1:numel(badBoxes)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints,badBoxes{ith_case},[1 1])}, {'badAABB'});
end
for ith_case = 1:numel(badStretches)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints,[0 0 1 1],badStretches{ith_case})}, {'badStretch'});
end

%% TEST case: 1, 2 or 3 seed points, also in one line (B032)
figNum = 20004;
titleString = sprintf('TEST case: 1, 2 or 3 seed points, also in one line (B032)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fewSeedPoints = {[0.3 0.4]; [0.3 0.4; 0.7 0.6]; [0.2 0.3; 0.8 0.4; 0.5 0.9]; ...
    [0.2 0.2; 0.5 0.5; 0.8 0.8]; [0.2 0.5; 0.5 0.5; 0.8 0.5]};
for ith_set = 1:numel(fewSeedPoints)
    seedPoints = fewSeedPoints{ith_set};
    [polytopes, allVertices] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [0 0 1 1], [2 3]);
    assert(isequal(numel(polytopes),size(seedPoints,1)));

    % The polytopes tile: together they are as large as the stretched box
    assert(abs(sum([polytopes.area])-6)<1e-6, 'set %.0f', ith_set);
    assert(isequal(unique(allVertices(~isnan(allVertices(:,1)),1)),(1:size(seedPoints,1))'));

    % Each one knows its own seed point, stretched as it is
    assert(max(abs(vertcat(polytopes.seed_point)-seedPoints.*[2 3]),[],'all')<1e-12);
end

% The cell of a single point is a whole box, with the point in its middle
polytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling([0.3 0.4], [0 0 1 1], [1 1]);
assert(max(abs(polytopes.mean-[0.3 0.4]))<1e-9);
assert(max(abs([min(polytopes.vertices) max(polytopes.vertices)]-[-0.2 -0.1 0.8 0.9]))<1e-9);

%% TEST case: a cell with 30 corners, and seed points spread wider than the box
figNum = 20005;
titleString = sprintf('TEST case: a cell with 30 corners, and seed points spread wider than the box');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The first point has 30 others around it. This stopped with an error,
% since there was room for only 20 corners
angles = (0:29)'*2*pi/30;
seedPoints = [0.5 0.5; 0.5+0.4*cos(angles) 0.5+0.4*sin(angles)];
[polytopes, allVertices] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [0 0 1 1], [1 1]);
assert(isequal(size(polytopes(1).vertices),[31 2]));
assert(abs(sum([polytopes.area])-1)<1e-6);
assert(isequal(sum(allVertices(:,1)==1),31));

% Points spread over 2.5 box widths need more than one copy on each side
randomStream = RandStream('mt19937ar','Seed',1);
for ith_set = 1:20
    seedPoints = rand(randomStream,8,2).*[2.5 1] + [10 20];
    polytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [10 20 11 21], [1 1]);
    assert(abs(sum([polytopes.area])-1)<1e-6, 'set %.0f', ith_set);
end

% A repeated point counts once, and so do points on opposite walls, which
% fall on each other when the map is tiled
polytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling([0.2 0.3; 0.2 0.3; 0.7 0.6; 0.5 0.1], [0 0 1 1], [1 1]);
assert(isequal(numel(polytopes),3) && abs(sum([polytopes.area])-1)<1e-6);
polytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling([0 0; 1 1; 0.4 0.7], [0 0 1 1], [1 1]);
assert(isequal(numel(polytopes),2) && abs(sum([polytopes.area])-1)<1e-6);

%% TEST case: the plot of a stretched map, far from the origin
figNum = 20006;
titleString = sprintf('TEST case: the plot of a stretched map, far from the origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

seedPoints = [1000 50] + [0.2 0.3; 0.8 0.4; 0.5 0.9];
polytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [1000 50 1001 51], [2 1], FigNum=figNum);

% The plot shows little more than the stretched box, from 2000 to 2002, and
% each seed point is inside its own polytope
axesHandle = findobj(figHandle,'Type','axes');
limits = axis(axesHandle);
assert(limits(1)>=1999 && limits(2)<=2003 && limits(3)>=49 && limits(4)<=52);
seedLine = findobj(axesHandle,'DisplayName','seedPoints');
for ith_poly = 1:3
    assert(inpolygon(seedLine.XData(ith_poly),seedLine.YData(ith_poly),polytopes(ith_poly).vertices(:,1),polytopes(ith_poly).vertices(:,2)));
end

%% TEST case: debug mode gives the same and runs to its end
figNum = 20007;
titleString = sprintf('TEST case: debug mode gives the same and runs to its end');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

seedPoints = [0.2 0.3; 0.8 0.4; 0.5 0.9];
rng(1);
normalPolytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [0 0 1 1], [1 1], FigNum=-1);

% Debug mode is set from outside, and put back also if the call fails
oldFlags = {getenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS'), getenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG')};
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS','1');
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG','1');
debugError = [];
rng(1);
try
    debugPolytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [0 0 1 1], [1 1], FigNum=figNum);
catch debugError
end
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS',oldFlags{1});
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG',oldFlags{2});
if ~isempty(debugError)
    rethrow(debugError);
end
assert(isequaln(debugPolytopes,normalPolytopes));
assert(~isempty(findobj(findall(groot,'Type','figure','Number',12345),'Type','line'))); % the debug figure

%% TEST case: every corner is finite and right, also far away (B049)
figNum = 20008;
titleString = sprintf('TEST case: every corner is finite and right, also far away (B049)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Before the fix, boxes at large coordinates stopped with an error, or gave
% wrong corners or corners at infinity. So did very long boxes
boxCases = {[1 1], [0 0], [0 0];       % box size, its lower left corner, seed points moved by
    [1e4 1],     [0 0],         [0 0]; % very long
    [1 1e4],     [0 0],         [0 0]; % very high
    [100 100],   [4.5e5 4.5e6], [0 0]; % UTM meters
    [0.1 0.1],   [4.5e5 4.5e6], [0 0];
    [1 1],       [0 0],         [1e8 3e8]}; % seed points far outside the box
randomStream = RandStream('mt19937ar','Seed',1);
for ith_case = 1:size(boxCases,1)
    boxSize = boxCases{ith_case,1};
    AABB = [boxCases{ith_case,2} boxCases{ith_case,2}+boxSize];
    boxArea = (AABB(3)-AABB(1))*(AABB(4)-AABB(2));
    for Nseeds = [1 2 3 20]
        for ith_layout = 1:2
            places = rand(randomStream,Nseeds,2);
            if 2==ith_layout
                places(:,2) = 0.4 + 1e-9*places(:,2); % very nearly in one line
            end
            seedPoints = places.*boxSize + AABB(1:2) + boxCases{ith_case,3};
            polytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, AABB, [1 1], FigNum=-1);
            message = sprintf('case %.0f, %.0f points, layout %.0f', ith_case, Nseeds, ith_layout);
            assert(isequal(numel(polytopes),Nseeds), message);
            assert(abs(sum([polytopes.area])/boxArea-1)<1e-6, message);
            for ith_poly = 1:Nseeds
                % Each cell fits in one box around its seed point
                fromSeed = (polytopes(ith_poly).vertices-seedPoints(ith_poly,:))./boxSize;
                assert(all(isfinite(fromSeed),'all') && max(abs(fromSeed),[],'all')<0.5+1e-6, message);
            end
        end
    end
end

% The same map at the origin and in UTM meters has the same areas
places = rand(randomStream,30,2)*100;
nearOrigin = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(places, [0 0 100 100], [1 1], FigNum=-1);
farAway    = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(places+[4.5e5 4.5e6], [0 0 100 100]+[4.5e5 4.5e6 4.5e5 4.5e6], [1 1], FigNum=-1);
assert(max(abs([nearOrigin.area]-[farAway.area]))<1e-5);

% A box that is too long for the calculation is refused, also in fast mode
fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromVoronoiAABBWithTiling([0.2 0.3; 5 0.6],[0 0 1e8 1],[1 1],-1)}, {'boxTooLong'});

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

[seedPoints, ~, ~] = fcn_INTERNAL_loadExampleData;

AABB = [0 0 1 1];
stretch = [1 1];

% Call the function
[polytopes, allVertices] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, AABB, stretch, ([]));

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
assert(isnumeric(allVertices));

% Check variable sizes
Npolytopes = length(seedPoints(:,1));
assert(isequal(Npolytopes,length(polytopes))); 
assert(size(allVertices,2)==3);

% Check variable values
% (cannot check - random)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[seedPoints, ~, ~] = fcn_INTERNAL_loadExampleData;

AABB = [0 0 1 1];
stretch = [1 1];

% Call the function
[polytopes, allVertices] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, AABB, stretch, (-1));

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
assert(isnumeric(allVertices));

% Check variable sizes
Npolytopes = length(seedPoints(:,1));
assert(isequal(Npolytopes,length(polytopes))); 
assert(size(allVertices,2)==3);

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

[seedPoints, ~, ~] = fcn_INTERNAL_loadExampleData;

AABB = [0 0 1 1];
stretch = [1 1];

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [polytopes, allVertices] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, AABB, stretch, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [polytopes, allVertices] = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, AABB, stretch, (-1));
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
    expectedID = ['MapGen:generatePolysFromVoronoiAABBWithTiling:' errorNames{ith_call}];
    assert(strcmp(errorID,expectedID), 'call %.0f: expected the error "%s", but it was "%s"', ith_call, expectedID, errorID);
end
end % Ends fcn_INTERNAL_checkErrors
