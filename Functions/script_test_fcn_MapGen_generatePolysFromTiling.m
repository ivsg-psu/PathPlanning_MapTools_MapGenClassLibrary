% script_test_fcn_MapGen_generatePolysFromTiling
% Tests: fcn_MapGen_generatePolysFromTiling
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_07_02 by Sean Brennan, sbrennan@psu.edu
% - first write of script
% 
% 2025_07_07 by Sean Brennan, sbrennan@psu.edu
% - standardized headers on all test scripts
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST case 20001: the polytopes fill the box for any seed points,
%   % also outside the box (B012)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The DEMO cases show the new form of the call, with options by name
% - Added TEST cases: the older form gives the same, both forms at once are
%   % an error, and which inputs are refused
% - Each plotting case checks its own figure, not gcf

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

%% DEMO case: basic call to function
figNum = 10001;
titleString = sprintf('DEMO case: basic call to function');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Fill in seed points, V, and C
[seed_points, V, C] = fcn_INTERNAL_loadExampleData;

% fill polytopes from tiling
AABB = [0 0 1 1];
stretch = [1 1];

% The call, exactly as you would type it:
%   seed_points - the scattered points, one [x y] in each row
%   V, C        - their Voronoi cells, from [V,C] = voronoin(seed_points)
%   AABB        - the box that the map must fill, [xmin ymin xmax ymax]
%   stretch     - how much to stretch the map in x and y
%   FigNum      - the figure to plot into (omit it for no plot)
polytopes = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, AABB, stretch, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));

% Check variable sizes
Npolys = 101;
assert(isequal(Npolys,length(polytopes))); 

% Check variable values
% assert(isequal(2,min(cell_array_of_lap_indices{1})));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: showing use of flag_removeEdgePolytopes
figNum = 10002;
titleString = sprintf('DEMO case: showing use of flag_removeEdgePolytopes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Fill in seed points, V, and C
[seed_points, V, C] = fcn_INTERNAL_loadExampleData;

% fill polytopes from tiling
AABB = [0 0 1 1];
stretch = [1 1];

% The call, exactly as you would type it. FlagRemoveEdgePolytopes=1 leaves
% out the polytopes that cross the edge of the box, instead of cropping them
polytopes = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, AABB, stretch, FlagRemoveEdgePolytopes=1, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));

% Check variable sizes
Npolys = 68;
assert(isequal(Npolys,length(polytopes))); 

% Check variable values
% assert(isequal(2,min(cell_array_of_lap_indices{1})));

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

%% TEST case: polytopes fill the box for any seed points (B012)
figNum = 20001;
titleString = sprintf('TEST case: polytopes fill the box for any seed points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Three boxes: the second leaves some seed points outside, the third is far
% from the origin and not square
haltonPoints = scramble(haltonset(2),'RR2');
randomStream = RandStream('mt19937ar','Seed',1);
boxes = [0 0 1 1; 0.2 0.1 0.9 0.8; 1000 -4720 1030 -4705];
for ith_box = 1:size(boxes,1)
    AABB = boxes(ith_box,:);
    boxArea = (AABB(3)-AABB(1))*(AABB(4)-AABB(2));
    for ith_set = 1:30
        if ith_set<=10
            seed_points = haltonPoints(1:ith_set+4,:);
        else
            seed_points = rand(randomStream,25,2);
        end
        if 3==ith_box
            seed_points = AABB(1:2) + seed_points.*(AABB(3:4)-AABB(1:2));
        end
        [V,C] = voronoin(seed_points);

        % Polytopes cropped to the box: they fill it
        polytopes = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, AABB, [1 1], 0, (-1));
        assert(abs(sum([polytopes.area])/boxArea-1)<1e-6);

        % Edge polytopes removed: what is left is inside the box
        if 25<=size(seed_points,1)
            polytopes = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, AABB, [1 1], 1, (-1));
            assert(sum([polytopes.area])<boxArea);
            assert(all(fcn_MapGen_AABBisWithin(AABB,vertcat(polytopes.vertices),-1)==1));
        end
    end
end

%% TEST case: the older form, with the options by position, gives the same
figNum = 20002;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

[seed_points, V, C] = fcn_INTERNAL_loadExampleData;
for flag_removeEdgePolytopes = [0 1]
    clf(figHandle);
    rng(1);
    [byName, verticesByName] = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, [0 0 1 1], [2 1], ...
        FlagRemoveEdgePolytopes=flag_removeEdgePolytopes, FigNum=figNum);
    NlinesByName = numel(findobj(figHandle,'Type','line'));
    clf(figHandle);
    rng(1);
    [byPosition, verticesByPosition] = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, [0 0 1 1], [2 1], ...
        flag_removeEdgePolytopes, figNum);
    assert(isequaln(byName,byPosition));
    assert(isequaln(verticesByName,verticesByPosition));
    assert(isequal(NlinesByName,4)); % polytopes, cells, seed points and means
    assert(isequal(NlinesByName, numel(findobj(figHandle,'Type','line'))));
end

%% TEST case: an option given both ways is an error
figNum = 20003;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[seed_points, V, C] = fcn_INTERNAL_loadExampleData;
fcn_INTERNAL_checkErrors({
    @() fcn_MapGen_generatePolysFromTiling(seed_points,V,C,[0 0 1 1],[1 1],0,FlagRemoveEdgePolytopes=0);
    @() fcn_MapGen_generatePolysFromTiling(seed_points,V,C,[0 0 1 1],[1 1],[],-1,FigNum=-1)}, {'bothForms'; 'bothForms'});

%% TEST case: inputs that are refused
figNum = 20004;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[seed_points, V, C] = fcn_INTERNAL_loadExampleData;
badSeedPoints = {[]; 'text'; {0.5 0.5}; [seed_points seed_points]; [seed_points; NaN 0]; seed_points>0.5};
badStretches  = {[]; 'ab'; {1 1}; [1 1 1]; [1; 1]; [1 NaN]; [true true]; [1 1; 1 1]};
for ith_case = 1:numel(badSeedPoints)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromTiling(badSeedPoints{ith_case},V,C,[0 0 1 1],[1 1])}, {'badSeedPoints'});
end
for ith_case = 1:numel(badStretches)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_generatePolysFromTiling(seed_points,V,C,[0 0 1 1],badStretches{ith_case})}, {'badStretch'});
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

% Fill in seed points, V, and C
[seed_points, V, C] = fcn_INTERNAL_loadExampleData;

% fill polytopes from tiling
AABB = [0 0 1 1];
stretch = [1 1];
flag_removeEdgePolytopes = 1; % do NOT fill in polytopes to edge

polytopes = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, AABB, stretch, (flag_removeEdgePolytopes), ([]));

% Check variable types
assert(isstruct(polytopes));

% Check variable sizes
Npolys = 68;
assert(isequal(Npolys,length(polytopes))); 

% Check variable values
% assert(isequal(2,min(cell_array_of_lap_indices{1})));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fill in seed points, V, and C
[seed_points, V, C] = fcn_INTERNAL_loadExampleData;

% fill polytopes from tiling
AABB = [0 0 1 1];
stretch = [1 1];
flag_removeEdgePolytopes = 1; % do NOT fill in polytopes to edge

polytopes = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, AABB, stretch, (flag_removeEdgePolytopes), (-1));

% Check variable types
assert(isstruct(polytopes));

% Check variable sizes
Npolys = 68;
assert(isequal(Npolys,length(polytopes))); 

% Check variable values
% assert(isequal(2,min(cell_array_of_lap_indices{1})));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Fill in seed points, V, and C
[seed_points, V, C] = fcn_INTERNAL_loadExampleData;

% fill polytopes from tiling
AABB = [0 0 1 1];
stretch = [1 1];
flag_removeEdgePolytopes = 1; % do NOT fill in polytopes to edge

Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopes = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, AABB, stretch, (flag_removeEdgePolytopes), ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopes = fcn_MapGen_generatePolysFromTiling(seed_points, V, C, AABB, stretch, (flag_removeEdgePolytopes), (-1));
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
function [seed_points, V, C] = fcn_INTERNAL_loadExampleData


% pull halton set
halton_points = haltonset(2);
points_scrambled = scramble(halton_points,'RR2'); % scramble values

% pick values from halton set
Halton_range = [1801 1901];
low_pt = Halton_range(1,1);
high_pt = Halton_range(1,2);
seed_points = points_scrambled(low_pt:high_pt,:);
[V,C] = voronoin(seed_points);
% V = V.*stretch;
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
    expectedID = ['MapGen:generatePolysFromTiling:' errorNames{ith_call}];
    assert(strcmp(errorID,expectedID), 'call %.0f: expected the error "%s", but it was "%s"', ith_call, expectedID, errorID);
end
end % Ends fcn_INTERNAL_checkErrors
