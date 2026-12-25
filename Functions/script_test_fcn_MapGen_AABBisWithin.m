% script_test_fcn_MapGen_AABBisWithin
% Tests: fcn_MapGen_AABBisWithin
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_07_11 by Sean Brennan, sbrennan@psu.edu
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
% - The demo shows the new form of the call, with FigNum=
% - Added TEST cases 20101 to 20103: the older form, both forms at once,
%   % and inputs that are not allowed
% - Checks each case's own figure, not the current one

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
titleString = sprintf('DEMO case: self-intersection');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

AABB = [0 0 1 1];
testPoints = randn(100,2);

% Call the function
isInside = fcn_MapGen_AABBisWithin( AABB, testPoints, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(islogical(isInside));

% Check variable sizes
Nvertices = length(testPoints(:,1));
assert(size(isInside,1)==Nvertices);
assert(size(isInside,2)==1);

% Check variable values
% Cannot check as they are randomly generated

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
% 
% %% TEST case: simple crossing at origin
% figNum = 20001;
% titleString = sprintf('TEST case: simple crossing at origin');
% fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
% figure(figNum); clf;

%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20101;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two points inside, one on the wall, one at a corner, one outside
AABB = [2 3 5 9];
testPoints = [3 4; 4.9 8.9; 2 5; 5 9; 0 0];
expectedInside = logical([1; 1; 0; 0; 0]);

assert(isequal(fcn_MapGen_AABBisWithin(AABB, testPoints, FigNum=figNum),expectedInside));
assert(isequal(numel(findobj(figHandle,'Type','line')),3));
clf(figHandle);
assert(isequal(fcn_MapGen_AABBisWithin(AABB, testPoints, figNum),expectedInside));
assert(isequal(numel(findobj(figHandle,'Type','line')),3));

assert(isequal(fcn_MapGen_AABBisWithin(AABB, testPoints),expectedInside));
assert(isequal(fcn_MapGen_AABBisWithin(AABB, testPoints, []),expectedInside));
assert(isequal(fcn_MapGen_AABBisWithin(AABB, testPoints, -1),expectedInside));
assert(isequal(fcn_MapGen_AABBisWithin(AABB, testPoints, FigNum=-1),expectedInside));

%% TEST case: the figure number given both ways is an error
figNum = 20102;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

errorID = '';
try
    fcn_MapGen_AABBisWithin([0 0 1 1], [0.5 0.5], -1, FigNum=figNum);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:AABBisWithin:bothForms'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed
figNum = 20103;
titleString = sprintf('TEST case: inputs that are not allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodBox = [0 0 1 1];
goodPoint = [0.5 0.5];
badInputs = {
    [0 0 1],        goodPoint,      'badAABB';       % three numbers
    [0 0 NaN 1],    goodPoint,      'badAABB';       % a NaN
    [goodBox; goodBox], goodPoint,  'badAABB';       % two boxes
    'abcd',         goodPoint,      'badAABB';       % text
    goodBox,        [1 2 3],        'badTestPoints'; % three columns
    goodBox,        [0.5; 0.5],     'badTestPoints'; % one column
    goodBox,        [0.5 NaN],      'badTestPoints'; % a NaN
    goodBox,        [],             'badTestPoints'; % nothing
    goodBox,        'ab',           'badTestPoints'};% text
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_AABBisWithin(badInputs{ith_case,1}, badInputs{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:AABBisWithin:' badInputs{ith_case,3}]), 'case %.0f: error ID "%s"', ith_case, errorID);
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

AABB = [0 0 1 1];
testPoints = randn(100,2);

% Call the function
isInside = fcn_MapGen_AABBisWithin( AABB, testPoints, ([]));

% Check variable types
assert(islogical(isInside));

% Check variable sizes
Nvertices = length(testPoints(:,1));
assert(size(isInside,1)==Nvertices);
assert(size(isInside,2)==1);

% Check variable values
% Cannot check as they are randomly generated

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

AABB = [0 0 1 1];
testPoints = randn(100,2);

% Call the function
isInside = fcn_MapGen_AABBisWithin( AABB, testPoints, (-1));

% Check variable types
assert(islogical(isInside));

% Check variable sizes
Nvertices = length(testPoints(:,1));
assert(size(isInside,1)==Nvertices);
assert(size(isInside,2)==1);

% Check variable values
% Cannot check as they are randomly generated

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

AABB = [0 0 1 1];
testPoints = randn(100,2);

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    isInside = fcn_MapGen_AABBisWithin( AABB, testPoints, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    isInside = fcn_MapGen_AABBisWithin( AABB, testPoints, (-1));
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