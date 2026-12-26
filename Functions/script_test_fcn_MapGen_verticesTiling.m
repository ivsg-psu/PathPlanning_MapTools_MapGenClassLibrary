% script_test_fcn_MapGen_verticesTiling
% Tests function: fcn_MapGen_verticesTiling
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2023_02_24 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases 20101 to 20103: the older form, both forms at once,
%   % and inputs that are not allowed
% - Checks each case's own figure, not the current one
% - Added TEST case 20104: a single point (B025)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20105 20106 20107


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

%% DEMO case: repeating set of numbers with tileDepth of 1
figNum = 10001;
titleString = sprintf('DEMO case: repeating set of numbers with tileDepth of 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

Npoints = 20;
tileDepth = 1;
AABB = [0 0 2 2];
inputPoints = 2*rand(Npoints,2);

% Call the function
[tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(tiledPoints));

% Check variable sizes
Multiplier = (tileDepth*2+1)^2;
assert(length(tiledPoints(1,:))==2); % Is it 2 columns?
assert(length(tiledPoints(:,1))==Npoints*Multiplier); % Does it have right number of points?

% Check variable values
% (do this later)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));
 
%% DEMO case: points outside AABB - will tile them but they are shifted
figNum = 10002;
titleString = sprintf('DEMO case: points outside AABB - will tile them but they are shifted');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

Npoints = 200;
tileDepth = 1;
AABB = [0 0 2 2];
inputPoints = 0.5*randn(Npoints,2)+[7,0] + 1;

% Call the function
[tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(tiledPoints));

% Check variable sizes
Multiplier = (tileDepth*2+1)^2;
assert(length(tiledPoints(1,:))==2); % Is it 2 columns?
assert(length(tiledPoints(:,1))==Npoints*Multiplier); % Does it have right number of points?

% Check variable values
% (do this later)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: AABB bigger than points pads points
figNum = 10003;
titleString = sprintf('DEMO case: AABB bigger than points pads points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

Npoints = 200;
tileDepth = 1;
AABB = [0 0 5 5];
inputPoints = 0.5*randn(Npoints,2)+1;

% Call the function
[tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(tiledPoints));

% Check variable sizes
Multiplier = (tileDepth*2+1)^2;
assert(length(tiledPoints(1,:))==2); % Is it 2 columns?
assert(length(tiledPoints(:,1))==Npoints*Multiplier); % Does it have right number of points?

% Check variable values
% (do this later)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: AABB shifted will still tile points
figNum = 10004;
titleString = sprintf('DEMO case: AABB shifted will still tile points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

Npoints = 200;
tileDepth = 1;
AABB = [0 0 2 2]- 7;
inputPoints = 0.5*randn(Npoints,2) + 1;

% Call the function
[tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(tiledPoints));

% Check variable sizes
Multiplier = (tileDepth*2+1)^2;
assert(length(tiledPoints(1,:))==2); % Is it 2 columns?
assert(length(tiledPoints(:,1))==Npoints*Multiplier); % Does it have right number of points?

% Check variable values
% (do this later)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: repeating set of numbers with tileDepth of 2
figNum = 10005;
titleString = sprintf('DEMO case: repeating set of numbers with tileDepth of 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

Npoints = 20;
tileDepth = 2;
AABB = [0 0 2 2];
inputPoints = 2*rand(Npoints,2);

% Call the function
[tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(tiledPoints));

% Check variable sizes
Multiplier = (tileDepth*2+1)^2;
assert(length(tiledPoints(1,:))==2); % Is it 2 columns?
assert(length(tiledPoints(:,1))==Npoints*Multiplier); % Does it have right number of points?

% Check variable values
% (do this later)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% DEMO case: repeating set of numbers with tileDepth of 5
figNum = 10006;
titleString = sprintf('DEMO case: repeating set of numbers with tileDepth of 5');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

Npoints = 20;
tileDepth = 5;
AABB = [0 0 2 2];
inputPoints = 2*rand(Npoints,2);

% Call the function
[tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(tiledPoints));

% Check variable sizes
Multiplier = (tileDepth*2+1)^2;
assert(length(tiledPoints(1,:))==2); % Is it 2 columns?
assert(length(tiledPoints(:,1))==Npoints*Multiplier); % Does it have right number of points?

% Check variable values
% (do this later)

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
figNum = 20101;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Three points in a box 2 wide and 3 tall. The tiles go up the columns,
% from the lower left; tile 5 of 9 is the middle one
inputPoints = [1 1; 0.5 0.25; 2 2.5];
AABB = [0 0 2 3];
offsets = [-2 -3; -2 0; -2 3; 0 -3; 0 0; 0 3; 2 -3; 2 0; 2 3];
expectedPoints = zeros(27,2);
for ith_tile = 1:9
    expectedPoints((ith_tile-1)*3+(1:3),:) = inputPoints + offsets(ith_tile,:);
end

tiledPoints = fcn_MapGen_verticesTiling(inputPoints, 1, AABB, FigNum=figNum);
assert(isequal(tiledPoints,expectedPoints));
Nlines = numel(findobj(figHandle,'Type','line'));
Ntexts = numel(findobj(figHandle,'Type','text'));
assert(isequal([Nlines Ntexts],[19 9]));

sameCalls = {{figNum}, {}, {[]}, {-1}, {'FigNum',-1}, {'FigNum',[]}};
for ith_case = 1:numel(sameCalls)
    assert(isequal(fcn_MapGen_verticesTiling(inputPoints, 1, AABB, sameCalls{ith_case}{:}),expectedPoints), 'case %.0f', ith_case);
end
assert(isequal(numel(findobj(figHandle,'Type','line')),Nlines));

% A depth of 0 returns the points as they are
assert(isequal(fcn_MapGen_verticesTiling(inputPoints, 0, AABB),inputPoints));

%% TEST case: the figure number given both ways is an error
figNum = 20102;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

errorID = '';
try
    fcn_MapGen_verticesTiling([1 1; 2 2; 0 1], 1, [0 0 2 3], -1, FigNum=figNum);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:verticesTiling:bothForms'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed
figNum = 20103;
titleString = sprintf('TEST case: inputs that are not allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodPoints = [1 1; 2 2; 0 1];
goodBox = [0 0 2 3];
badInputs = {
    [1 2 3],      1,      goodBox,     'badInputPoints'; % three columns
    [1 1; NaN 1], 1,      goodBox,     'badInputPoints'; % a NaN
    [],           1,      goodBox,     'badInputPoints'; % nothing
    goodPoints,   -1,     goodBox,     'badTileDepth';   % negative
    goodPoints,   1.5,    goodBox,     'badTileDepth';   % not a whole number
    goodPoints,   [1 1],  goodBox,     'badTileDepth';   % two numbers
    goodPoints,   NaN,    goodBox,     'badTileDepth';   % NaN
    goodPoints,   1,      [0 0 1],     'badAABB';        % three numbers
    goodPoints,   1,      [0 0 NaN 1], 'badAABB'};       % a NaN
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_verticesTiling(badInputs{ith_case,1:3});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:verticesTiling:' badInputs{ith_case,4}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: a single point is tiled like several (B025)
figNum = 20104;
titleString = sprintf('TEST case: a single point is tiled like several (B025)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The box is 2 wide and 1 tall. By hand: the point moves by -2, 0 or 2 in x
% and by -1, 0 or 1 in y; y changes first, as in the header (S1, S2, ...)
inputPoint = [1.5 5.25];
AABB = [1 5 3 6];
expectedPoints = [
    -0.5 4.25; -0.5 5.25; -0.5 6.25;
     1.5 4.25;  1.5 5.25;  1.5 6.25;
     3.5 4.25;  3.5 5.25;  3.5 6.25];
tiledPoints = fcn_MapGen_verticesTiling(inputPoint, 1, AABB, FigNum=figNum);
assert(isequal(size(tiledPoints),[9 2]));
assert(max(abs(tiledPoints-expectedPoints),[],'all')<1E-12);
assert(~isempty(findobj(figHandle,'Type','axes')));

% The same in fast mode, and with a depth of 0, which returns the point
assert(isequal(tiledPoints, fcn_MapGen_verticesTiling(inputPoint, 1, AABB, -1)));
assert(isequal(fcn_MapGen_verticesTiling(inputPoint, 0, AABB), inputPoint));

%% TEST case: the middle tile is exactly the input points
figNum = 20105;
titleString = sprintf('TEST case: the middle tile is exactly the input points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

randomStream = RandStream('mt19937ar','Seed',2);
inputPoints = 5e5 + rand(randomStream,20,2);
AABB = [5e5+0.1 5e5+0.2 5e5+1.3 5e5+1.7];
assert(isequal(fcn_MapGen_verticesTiling([0.1 0.7; 0.3 0.9], 0, [0.1 0.2 1.3 1.7]), [0.1 0.7; 0.3 0.9]));
assert(isequal(fcn_MapGen_verticesTiling(inputPoints, 0, AABB), inputPoints));
tiledPoints = fcn_MapGen_verticesTiling(inputPoints, 1, AABB);
assert(isequal(tiledPoints(81:100,:),inputPoints)); % tile 5 of 9

%% TEST case: whole-number classes give the same tiles
figNum = 20106;
titleString = sprintf('TEST case: whole-number classes give the same tiles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

expectedPoints = fcn_MapGen_verticesTiling([1 2], 1, [0 0 4 4]);
assert(isequal(expectedPoints(1,:),[-3 -2]));
assert(isequal(fcn_MapGen_verticesTiling(uint8([1 2]), uint8(1), uint8([0 0 4 4])), expectedPoints));

%% TEST case: a box without limits is an error
figNum = 20107;
titleString = sprintf('TEST case: a box without limits is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

errorID = '';
try
    fcn_MapGen_verticesTiling([1 2], 1, [-Inf 0 1 1]);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:verticesTiling:badAABB'));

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

Npoints = 20;
tileDepth = 1;
AABB = [0 0 2 2];
inputPoints = 2*rand(Npoints,2);

% Call the function
[tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, ([]));

% Check variable types
assert(isnumeric(tiledPoints));

% Check variable sizes
Multiplier = (tileDepth*2+1)^2;
assert(length(tiledPoints(1,:))==2); % Is it 2 columns?
assert(length(tiledPoints(:,1))==Npoints*Multiplier); % Does it have right number of points?

% Check variable values
% (do this later)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

Npoints = 20;
tileDepth = 1;
AABB = [0 0 2 2];
inputPoints = 2*rand(Npoints,2);

% Call the function
[tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, (-1));

% Check variable types
assert(isnumeric(tiledPoints));

% Check variable sizes
Multiplier = (tileDepth*2+1)^2;
assert(length(tiledPoints(1,:))==2); % Is it 2 columns?
assert(length(tiledPoints(:,1))==Npoints*Multiplier); % Does it have right number of points?

% Check variable values
% (do this later)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Npoints = 20;
tileDepth = 1;
AABB = [0 0 2 2];
inputPoints = 2*rand(Npoints,2);

Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [tiledPoints] = fcn_MapGen_verticesTiling(inputPoints, tileDepth, AABB, (-1));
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

if 1==0 % Fail cases
    %% Input incorrect, wrong number of argument
    inputPoints = rand(10,1);
    tileDepth = 2;
    fcn_MapGen_verticesTiling(inputPoints,tileDepth);

    %% Input incorrect, wrong number of arguments
    
    inputPoints = rand(10,1);
    tileDepth = 2;
    AABB = [0 0 1 1];
    fcn_MapGen_verticesTiling(inputPoints,tileDepth,AABB,3,4);

    %% Input incorrect for inputPoints, only 1 column
    
    inputPoints = rand(10,1);
    tileDepth = 2;
    AABB = [0 0 1 1];
    fcn_MapGen_verticesTiling(inputPoints,tileDepth,AABB);
    %% Input incorrect for inputPoints, 3 column
    
    inputPoints = rand(10,1);
    tileDepth = 2;
    AABB = [0 0 1 1];
    fcn_MapGen_verticesTiling(inputPoints,tileDepth,AABB);
    %% Input incorrect for tileDepth, not strictly positive
    
    inputPoints = rand(10,2);
    tileDepth = 0;
    AABB = [0 0 1 1];
    fcn_MapGen_verticesTiling(inputPoints,tileDepth,AABB);
    %% Input incorrect for tileDepth, not an integer
    
    inputPoints = rand(10,2);
    tileDepth = 1.2;
    AABB = [0 0 1 1];
    fcn_MapGen_verticesTiling(inputPoints,tileDepth,AABB);
    %% Input incorrect for AABB, not an 4x1
    
    inputPoints = rand(10,2);
    tileDepth = 1;
    AABB = [0 0 1];
    fcn_MapGen_verticesTiling(inputPoints,tileDepth,AABB);
    %% Input incorrect for AABB, not an 4x1
    
    inputPoints = rand(10,2);
    tileDepth = 1;
    AABB = [0 0 1 1 1];
    fcn_MapGen_verticesTiling(inputPoints,tileDepth,AABB);
    %% Input incorrect for AABB, not an 4x1
    
    inputPoints = rand(10,2);
    tileDepth = 1;
    AABB = [0 0 1 1; 0 0 0 0];
    fcn_MapGen_verticesTiling(inputPoints,tileDepth,AABB);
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