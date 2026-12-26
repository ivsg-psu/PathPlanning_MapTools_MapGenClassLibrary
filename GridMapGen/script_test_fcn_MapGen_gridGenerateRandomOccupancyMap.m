% script_test_fcn_MapGen_gridGenerateRandomOccupancyMap
% Tests: fcn_MapGen_gridGenerateRandomOccupancyMap
%
% IVSG template: test script v1.2 (2026-12-12)

%
% REVISION HISTORY:
%
% 2008_10_18 by Sean Brennan
% -- first write of function
% 2025_07_17 by Sean Brennan
% -- imported into MapGen library with updates to formatting
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- added TEST case 20008: a one-column seedMap matrix is refused (D003)
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- renamed, with the function it tests (W009)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, such as MapSize=[50 50]
% - Added TEST cases 20009 to 20011: the older form, a matrix SeedMap
%   % together with a MapSize, and inputs that are refused
% - Checks each case's own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20012 to 20014: a SeedMap matrix with one number, or of
%   % whole-number type; multipliers that are refused (B036); the text in the
%   % plot of a small map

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
% DEMO figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: occupancyMap using all defaults blank
fig_num = 10001;
titleString = sprintf('DEMO case: occupancyMap using all defaults blank');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% The call, exactly as you would type it:
%   FigNum - the figure to plot into (omit it for no plot)
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = fcn_MapGen_gridGenerateRandomOccupancyMap(FigNum=fig_num);

sgtitle(figHandle, titleString, 'Interpreter','none','Fontsize',10);

% For automatic testing only: check the results
fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, [], []);

% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));

% Options that are empty give the same defaults
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(MapSize=[], OccupancyRatio=[], DilationLevel=[], SeedMap=[]);
fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, [], []);


%% DEMO case: occupancyMap from no input arguments (no figure opens)
fig_num = 10002;
titleString = sprintf('DEMO case: occupancyMap from no input arguments (no figure opens)');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figure(fig_num); close(fig_num);

% The call, exactly as you would type it
[occupancyMatrix, randomMatrixDilated, optimizedThreshold]  = fcn_MapGen_gridGenerateRandomOccupancyMap;

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, [], []);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==fig_num));


%% DEMO case: huge smoothing (dilationLevel = 40)
fig_num = 10003;
titleString = sprintf('DEMO case: huge smoothing (dilationLevel = 40)');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% The call, exactly as you would type it:
%   DilationLevel - how smooth the map is: 1 to 3 is usual, 40 is very smooth
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(DilationLevel=40, FigNum=fig_num);

sgtitle(figHandle, titleString, 'Interpreter','none','Fontsize',10);

% For automatic testing only: check the results
fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, [], []);

% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));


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
% TEST figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: using all inputs specified to defaults
fig_num = 20001;
titleString = sprintf('TEST case: occupancyMap using all inputs specified to defaults');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% Set input arguments
mapSize = [100 100];
occupancyRatio = 0.2;
dilationLevel = 2;
seedMap = 234;
leftDilationMultiplier = [];
rightDilationMultiplier = [];
threshold = [];
flagSkipThresholdOptimization = 0;

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold, ~, ~]  = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'mapSize', (mapSize),... % [nRows mCols])
    'occupancyRatio',(occupancyRatio),... % [1x1] value between 0 and 1
    'dilationLevel',(dilationLevel),.... % [1x1] strictly positive int
    'seedMap', (seedMap),... % [1x1] integer to be a random seed or NxM matrix of random numbers
    'leftDilationMultiplier', (leftDilationMultiplier),... %  [nRows nRows], ...
    'rightDilationMultiplier', (rightDilationMultiplier),... % [mCols mCols], ...
    'thresholdForced', (threshold), ... % [1x1] scalar
    'flagSkipThresholdOptimization',(flagSkipThresholdOptimization),...% [1x1] scalar
    'figNum',(fig_num));

sgtitle(titleString, 'Interpreter','none','Fontsize',10);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio);

% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));

%% TEST case: mapSize specified, producing 50x50 map
fig_num = 20002;
titleString = sprintf('TEST case: occupancyMap with mapSize specified, mColumns empty so inherets mapSize value producing 50x50 map');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% Set input arguments
mapSize = [50 50];
occupancyRatio = 0.2;
dilationLevel = 2;
seedMap = 234;

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'mapSize', (mapSize), ...
    'occupancyRatio',(occupancyRatio), ...
    'dilationLevel',(dilationLevel), ...
    'seedMap', (seedMap), ...
    'figNum',(fig_num));

sgtitle(titleString, 'Interpreter','none','Fontsize',10);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio);


% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));

%% TEST case: mapSize and mColumns specified differently, producing 50x100 map
fig_num = 20003;
titleString = sprintf('TEST case: mapSize and mColumns specified differently, producing 50x100 map');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% Set input arguments
mapSize = [50 100];
occupancyRatio = 0.2;
dilationLevel = 2;
seedMap = 234;

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'mapSize', (mapSize), ...
    'occupancyRatio',(occupancyRatio), ...
    'dilationLevel',(dilationLevel), ...
    'seedMap', (seedMap), ...
    'figNum',(fig_num));

sgtitle(titleString, 'Interpreter','none','Fontsize',10);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio);

% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));

%% TEST case: mapSize not specified, but mColumns specified differently, producing 100x50 map
fig_num = 20004;
titleString = sprintf('TEST case: mapSize and mColumns specified differently, producing 100x50 map');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% Set input arguments
mapSize = [];
occupancyRatio = 0.2;
dilationLevel = 2;
seedMap = 234;

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'mapSize', (mapSize), ...
    'occupancyRatio',(occupancyRatio), ...
    'dilationLevel',(dilationLevel), ...
    'seedMap', (seedMap), ...
    'figNum',(fig_num));

sgtitle(titleString, 'Interpreter','none','Fontsize',10);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio);


% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));

%% TEST case: occupancyRatio increased to 0.4
fig_num = 20005;
titleString = sprintf('TEST case: occupancyRatio increased to 0.4');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% Set input arguments
mapSize = [];
occupancyRatio = 0.4;
dilationLevel = 2;
seedMap = 234;

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'mapSize', (mapSize), ...
    'occupancyRatio',(occupancyRatio), ...
    'dilationLevel',(dilationLevel), ...
    'seedMap', (seedMap), ...
    'figNum',(fig_num));

sgtitle(titleString, 'Interpreter','none','Fontsize',10);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio);


% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));

%% TEST case: seedMap given as a seed gives repeatedly same map
fig_num = 20006;
titleString = sprintf('TEST case: seedMap given as a seed gives repeatedly same map');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% Set input arguments
mapSize = [];
occupancyRatio = [];
dilationLevel = 2;
seedMap = 101;

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'mapSize', (mapSize), ...
    'occupancyRatio',(occupancyRatio), ...
    'dilationLevel',(dilationLevel), ...
    'seedMap', (seedMap), ...
    'figNum',(fig_num));

sgtitle(titleString, 'Interpreter','none','Fontsize',10);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio);


% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));

%% TEST case: seedMap given as a matrix gives repeatedly same map
fig_num = 20007;
titleString = sprintf('TEST case: seedMap given as a matrix gives repeatedly same map');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

% Set input arguments
mapSize = [];
occupancyRatio = [];
dilationLevel = 2;
seedMap = rand(30,50);

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'mapSize', (mapSize), ...
    'occupancyRatio',(occupancyRatio), ...
    'dilationLevel',(dilationLevel), ...
    'seedMap', (seedMap), ...
    'figNum',(fig_num));

sgtitle(titleString, 'Interpreter','none','Fontsize',10);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, size(seedMap), occupancyRatio);

% Call the function again, same seed
[occupancyMatrix2, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'mapSize', (mapSize), ...
    'occupancyRatio',(occupancyRatio), ...
    'dilationLevel',(dilationLevel), ...
    'seedMap', (seedMap), ...
    'figNum',(fig_num));

sgtitle(titleString, 'Interpreter','none','Fontsize',10);

fcn_INTERNAL_checkData(occupancyMatrix2, randomMatrixDilated, optimizedThreshold, size(seedMap), occupancyRatio);

assert(isequal(occupancyMatrix,occupancyMatrix2));

% Make sure plot opened up: this case's figure has two axes in it
assert(isequal(numel(findobj(figHandle,'Type','axes')),2));

%% TEST case: a one-column seedMap matrix is refused by the input check
% The matrix seedMap must have 2 or more columns (MapGen D003). Uses no
% figure: the call is expected to stop with an input-check error.
fig_num = 20008;
titleString = sprintf('TEST case: a one-column seedMap matrix is refused by the input check');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);

% Set input arguments
seedMap = rand(30,1);

% Call the function; it must error
flagErrorThrown = false;
try
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
        'seedMap', (seedMap), ...
        'figNum',(fig_num));
catch
    flagErrorThrown = true;
end
assert(flagErrorThrown, 'A one-column seedMap should have been refused by the input check.');

%% TEST case: the older form, with names in small letters, gives the same
fig_num = 20009;
titleString = sprintf('TEST case: the older form, with names in small letters, gives the same');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figHandle = figure(fig_num); clf(figHandle);

[mapA, dilatedA, thresholdA, leftA, rightA] = fcn_MapGen_gridGenerateRandomOccupancyMap( ...
    MapSize=[30 40], OccupancyRatio=0.3, DilationLevel=3, SeedMap=7, FigNum=fig_num);
clf(figHandle);
[mapB, dilatedB, thresholdB, leftB, rightB] = fcn_MapGen_gridGenerateRandomOccupancyMap( ...
    'mapSize',[30 40], 'occupancyRatio',0.3, 'dilationLevel',3, 'seedMap',7, 'figNum',fig_num);
assert(isequal({mapA,dilatedA,thresholdA,leftA,rightA},{mapB,dilatedB,thresholdB,leftB,rightB}));

% The same map again from its multipliers and its threshold, in fast mode
mapC = fcn_MapGen_gridGenerateRandomOccupancyMap(MapSize=[30 40], OccupancyRatio=0.3, DilationLevel=3, SeedMap=7, ...
    LeftDilationMultiplier=leftA, RightDilationMultiplier=rightA, ThresholdForced=thresholdA, FlagSkipThresholdOptimization=1, FigNum=-1);
assert(isequal(mapA,mapC));

%% TEST case: a matrix SeedMap gives the size of the map, also with a MapSize
fig_num = 20010;
titleString = sprintf('TEST case: a matrix SeedMap gives the size of the map, also with a MapSize');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);

rng(1); seedMap = rand(30,50);
expected = fcn_MapGen_gridGenerateRandomOccupancyMap(SeedMap=seedMap);
assert(isequal(size(expected),[30 50]));

% Whichever of the two is given last, and in fast mode too
assert(isequal(expected,fcn_MapGen_gridGenerateRandomOccupancyMap(MapSize=[20 20], SeedMap=seedMap)));
assert(isequal(expected,fcn_MapGen_gridGenerateRandomOccupancyMap(SeedMap=seedMap, MapSize=[20 20])));
assert(isequal(expected,fcn_MapGen_gridGenerateRandomOccupancyMap(SeedMap=seedMap, MapSize=[20 20], FigNum=-1)));

%% TEST case: inputs that are not allowed are errors, and open no figure
fig_num = 20011;
titleString = sprintf('TEST case: inputs that are not allowed are errors, and open no figure');
fprintf(1,'Figure %.0f: %s\n',fig_num, titleString);
figure(fig_num); close(fig_num);

badCalls = {
    'MapSize',        {20; [20;30]; [0 5]; [1.5 5]; [NaN 5]; [20 30 2]; 'ab'; {20 30}; [true true]};
    'OccupancyRatio', {0; -1; NaN; [0.1 0.2]; 'a'; {0.2}; true};
    'DilationLevel',  {0; -1; 1.5; NaN; [1 2]; 'a'; {1}; true};
    'SeedMap',        {-1; NaN; rand(5,1); rand(1,5); -rand(4); [1 NaN; 1 1]; ['ab';'cd']; {1 2;3 4}; rand(3)>0.5; rand(3,3,2)}};
for ith_name = 1:size(badCalls,1)
    thisName = badCalls{ith_name,1};
    for ith_case = 1:numel(badCalls{ith_name,2})
        errorID = '';
        try
            fcn_MapGen_gridGenerateRandomOccupancyMap(thisName, badCalls{ith_name,2}{ith_case}, 'FigNum', fig_num);
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,['MapGen:gridGenerateRandomOccupancyMap:bad' thisName]), '%s, case %.0f: error ID "%s"', thisName, ith_case, errorID);
    end
end

% A name that does not exist
flagErrorThrown = false;
try
    fcn_MapGen_gridGenerateRandomOccupancyMap(NumberOfRows=20);
catch
    flagErrorThrown = true;
end
assert(flagErrorThrown);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==fig_num));


%% TEST case: a SeedMap with the same number everywhere, or of a whole-number type
figNum = 20012;
titleString = sprintf('TEST case: a SeedMap with the same number everywhere, or of a whole-number type');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same number everywhere: nothing stands out, so nothing is occupied.
% (With a dilation, a constant map stays constant except for rounding)
for thisNumber = [0 1]
    occupancyMatrix = fcn_MapGen_gridGenerateRandomOccupancyMap(SeedMap=thisNumber*ones(5,6));
    assert(isequal(size(occupancyMatrix),[5 6]) && ~any(occupancyMatrix,'all'));
end

seedMap = round(255*rand(RandStream('mt19937ar','Seed',4),20,30));
assert(isequal(fcn_MapGen_gridGenerateRandomOccupancyMap(SeedMap=seedMap), ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(SeedMap=uint8(seedMap))));

%% TEST case: multipliers and ratios that are refused (B036)
figNum = 20013;
titleString = sprintf('TEST case: multipliers and ratios that are refused (B036)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = {
    {'LeftDilationMultiplier', eye(6)},                                       'badRightDilationMultiplier';
    {'RightDilationMultiplier', eye(7)},                                      'badLeftDilationMultiplier';
    {'LeftDilationMultiplier', eye(7), 'RightDilationMultiplier', eye(7)},    'badLeftDilationMultiplier';
    {'LeftDilationMultiplier', eye(6), 'RightDilationMultiplier', eye(6)},    'badRightDilationMultiplier';
    {'OccupancyRatio', 1.5},                                                  'badOccupancyRatio'};
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_gridGenerateRandomOccupancyMap('MapSize', [6 7], badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:gridGenerateRandomOccupancyMap:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Both, of the right sizes, are accepted
occupancyMatrix = fcn_MapGen_gridGenerateRandomOccupancyMap(MapSize=[6 7], LeftDilationMultiplier=eye(6), RightDilationMultiplier=eye(7));
assert(isequal(size(occupancyMatrix),[6 7]));

%% TEST case: the text in the plot of a small map is inside the axes
figNum = 20014;
titleString = sprintf('TEST case: the text in the plot of a small map is inside the axes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

fcn_MapGen_gridGenerateRandomOccupancyMap(MapSize=[10 12], SeedMap=1, FigNum=figNum);
textHandle = findall(figHandle,'Type','text','BackgroundColor',[1 1 1]);
assert(isscalar(textHandle));
textHandle.Units = 'normalized';
assert(all(textHandle.Position(1:2)>0) && all(textHandle.Position(1:2)<1));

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
fig_num = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty fig_num\n',fig_num);
figure(fig_num); close(fig_num);

% Set input arguments
mapSize = [100 100];
occupancyRatio = 0.2;
dilationLevel = 2;
seedMap = 234;

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    MapSize=mapSize, OccupancyRatio=occupancyRatio, DilationLevel=dilationLevel, SeedMap=seedMap, FigNum=[]);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==fig_num));


%% Basic fast mode - NO FIGURE, FAST MODE
fig_num = 80002;
fprintf(1,'Figure: %.0f: FAST mode, fig_num=-1\n',fig_num);
figure(fig_num); close(fig_num);

% Set input arguments
mapSize = [100 100];
occupancyRatio = 0.2;
dilationLevel = 2;
seedMap = 234;

% Call the function
[occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(...
    MapSize=mapSize, OccupancyRatio=occupancyRatio, DilationLevel=dilationLevel, SeedMap=seedMap, FigNum=-1);

fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==fig_num));

%% Compare speeds of fast / normal and pre-calculation versus post-calculation 
fig_num = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',fig_num);
figure(fig_num);
close(fig_num);

% Set input arguments
mapSize = [100 100];
occupancyRatio = 0.2;
dilationLevel = 40;
seedMap = 234;
leftDilationMultiplier = [];
rightDilationMultiplier = [];
threshold = [];
flagSkipThresholdOptimization = 0;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [occupancyMatrix, randomMatrixDilated, optimizedThreshold] = ...
        fcn_MapGen_gridGenerateRandomOccupancyMap(...
        'mapSize', (mapSize), ...
        'occupancyRatio',(occupancyRatio), ...
        'dilationLevel',(dilationLevel), ...
        'seedMap', (seedMap), ...
        'figNum',([]));
end
slow_method = toc;


% Do calculation without pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [occupancyMatrix2, randomMatrixDilated, optimizedThreshold, leftDilationMultiplier, rightDilationMultiplier] = ...
        fcn_MapGen_gridGenerateRandomOccupancyMap(...
        'mapSize', (mapSize), ...
        'occupancyRatio',(occupancyRatio), ...
        'dilationLevel',(dilationLevel), ...
        'seedMap', (seedMap), ...
        'figNum',(-1));
end
fast_method = toc;
assert(isequal(occupancyMatrix,occupancyMatrix2));


% Do calculation with dilation pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function, using pre-calculated left and right matrices (from
    % earlier) for the dilation
    [occupancyMatrix3, randomMatrixDilated, optimizedThreshold, ~, ~]  = ...
        fcn_MapGen_gridGenerateRandomOccupancyMap(...
        'mapSize', (mapSize),... % [nRows mCols])
        'occupancyRatio',(occupancyRatio),... % [1x1] value between 0 and 1
        'dilationLevel',(dilationLevel),.... % [1x1] strictly positive int
        'seedMap', (seedMap),... % [1x1] integer to be a random seed or NxM matrix of random numbers
        'leftDilationMultiplier', (leftDilationMultiplier),... %  [nRows nRows], ...
        'rightDilationMultiplier', (rightDilationMultiplier),... % [mCols mCols], ...
        'thresholdForced', (threshold), ... % [1x1] scalar
        'flagSkipThresholdOptimization',(flagSkipThresholdOptimization),...% [1x1] scalar
        'figNum',(-1));
end
very_fast_method = toc;
assert(isequal(occupancyMatrix,occupancyMatrix3));


% Do calculation with dilation pre-calculation, fixed threshold, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function, using pre-calculated left and right matrices (from
    % earlier) for the dilation
    [occupancyMatrix3, randomMatrixDilated, ~, ~, ~]  = ...
        fcn_MapGen_gridGenerateRandomOccupancyMap(...
        'mapSize', (mapSize),... % [nRows mCols])
        'occupancyRatio',(occupancyRatio),... % [1x1] value between 0 and 1
        'dilationLevel',(dilationLevel),.... % [1x1] strictly positive int
        'seedMap', (seedMap),... % [1x1] integer to be a random seed or NxM matrix of random numbers
        'leftDilationMultiplier', (leftDilationMultiplier),... %  [nRows nRows], ...
        'rightDilationMultiplier', (rightDilationMultiplier),... % [mCols mCols], ...
        'thresholdForced', (optimizedThreshold), ... % [1x1] scalar
        'flagSkipThresholdOptimization',(1),...% [1x1] scalar
        'figNum',(-1));
end
very_very_fast_method = toc;
assert(isequal(occupancyMatrix,occupancyMatrix3));


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==fig_num));

% Plot results as bar chart
figure(373737);
clf;
hold on;

names = {'Normal mode','Fast mode','Fast mode, pre-calc dilation', 'Fast mode, pre-calc dilation, forced threshold'};
X = categorical(names);
X = reordercats(X,names); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method very_fast_method very_very_fast_method]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==fig_num));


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

    %% Fails because the map size is one number
    fcn_MapGen_gridGenerateRandomOccupancyMap(MapSize=20);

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

%% fcn_INTERNAL_checkData
function fcn_INTERNAL_checkData(occupancyMatrix, randomMatrixDilated, optimizedThreshold, mapSize, occupancyRatio)
assert(islogical(occupancyMatrix));
assert(isnumeric(randomMatrixDilated));
assert(isnumeric(optimizedThreshold));

% Check variable sizes
if ~exist('mapSize','var') || isempty(mapSize)
    assert(isequal(size(occupancyMatrix,1),100));
else
    assert(isequal(size(occupancyMatrix),mapSize));
end
assert(isequal(size(randomMatrixDilated),size(occupancyMatrix)));
assert(isscalar(optimizedThreshold));

% Check variable values
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, -1);
if ~exist('occupancyRatio','var') || isempty(occupancyRatio)
    assert(abs(percentOccupied - 0.2)<0.1);
else
    assert(abs(percentOccupied - occupancyRatio)<0.1);
end

end
