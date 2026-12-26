% script_test_fcn_MapGen_AABBConvertToWalls
% Tests: fcn_MapGen_AABBConvertToWalls
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_07_17 by Sean Brennan, sbrennan@psu.edu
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
% - Added TEST cases 20001 to 20004: the older form, both forms at once,
%   % and which boxes are allowed
% - Added both forms to the FAST cases; checks each case's own figure
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20005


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
% DEMO figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: basic demo
figNum = 10001;
titleString = sprintf('DEMO case: basic demo');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The box: [xmin ymin xmax ymax]
AABB = [0 0 1 1];

% The call, exactly as you would type it:
%   AABB   - the box, defined above
%   FigNum - the figure to plot into (omit it for no plot)
walls = fcn_MapGen_AABBConvertToWalls(AABB, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isnumeric(walls));

% Check variable sizes
assert(isequal(size(walls),[5 2])); 

% Check variable values
assert(isequal(walls,[0,0;1,0;1,1;0,1;0,0]));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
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

AABB = [2 3 5 9];
wallsByName = fcn_MapGen_AABBConvertToWalls(AABB, FigNum=figNum);
axesHandle = findobj(figHandle,'Type','axes');
limitsByName = axis(axesHandle);
Nlines = numel(findobj(axesHandle,'Type','line'));

clf(figHandle);
wallsByPosition = fcn_MapGen_AABBConvertToWalls(AABB, figNum);
axesHandle = findobj(figHandle,'Type','axes');

assert(isequal(wallsByName,[2 3; 5 3; 5 9; 2 9; 2 3]));
assert(isequal(wallsByPosition,wallsByName));
assert(isequal(axis(axesHandle),limitsByName));
assert(isequal(limitsByName,[0.5 6.5 0 12])); % half the width and height around the box
assert(isequal(numel(findobj(axesHandle,'Type','line')),Nlines));
assert(Nlines==1);

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

AABB = [0 0 1 1];
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_AABBConvertToWalls(AABB, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:AABBConvertToWalls:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% An empty one counts as not given
walls = fcn_MapGen_AABBConvertToWalls(AABB, [], FigNum=-1);
assert(isequal(walls,[0,0;1,0;1,1;0,1;0,0]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: boxes that are allowed
figNum = 20003;
titleString = sprintf('TEST case: boxes that are allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Any kind of number is allowed, and the walls are of the same kind
expectedWalls = [0,0;1,0;1,1;0,1;0,0];
for thisType = {'double','single','int32','uint8'}
    walls = fcn_MapGen_AABBConvertToWalls(cast([0 0 1 1],thisType{1}));
    assert(isa(walls,thisType{1}));
    assert(isequal(walls,expectedWalls));
end

% A box without limits
walls = fcn_MapGen_AABBConvertToWalls([-Inf -Inf Inf Inf]);
assert(isequal(walls,[-Inf -Inf; Inf -Inf; Inf Inf; -Inf Inf; -Inf -Inf]));

% The order of the numbers is not checked
walls = fcn_MapGen_AABBConvertToWalls([1 1 0 0]);
assert(isequal(walls,[1 1; 0 1; 0 0; 1 0; 1 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: boxes that are not allowed are errors, but not checked in fast mode
figNum = 20004;
titleString = sprintf('TEST case: boxes that are not allowed are errors, but not checked in fast mode');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badBoxes = {
    [0 0 1];                      % three numbers
    [0 0 1 1 1];                  % five numbers
    [0; 0; 1; 1];                 % a column
    [0 0 1 1; 0 0 1 1];           % two boxes
    cat(3,[0 0 1 1],[0 0 1 1]);   % two boxes, stacked
    [];                           % nothing
    zeros(0,4);                   % no rows
    [0 0 NaN 1];                  % a NaN
    'abcd';                       % text
    "abcd";                       % a string
    [false false true true];      % true and false
    {0 0 1 1};                    % a cell array
    struct('AABB',[0 0 1 1])};    % a structure
for ith_case = 1:size(badBoxes,1)
    errorID = '';
    try
        fcn_MapGen_AABBConvertToWalls(badBoxes{ith_case});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:AABBConvertToWalls:badAABB'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Fast mode skips the check
walls = fcn_MapGen_AABBConvertToWalls([0 0 NaN 1], FigNum=-1);
assert(isequaln(walls,[0 0; NaN 0; NaN 1; 0 1; 0 0]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: the plot fits the box, also far from the origin (B054)
figNum = 20005;
titleString = sprintf('TEST case: the plot fits the box, also far from the origin (B054)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = figure(figNum); clf(figHandle);
boxesAndLimits = {
    [0 0 1 1],                     [-0.5 1.5 -0.5 1.5];
    [500000 4000000 500002 4000001], [499999 500003 3999999.5 4000001.5]; % UTM meters
    [0 0 100 1],                   [-50 150 -0.5 1.5];
    [3 4 1 2],                     [0 4 1 5];                             % limits in the wrong order
    uint8([2 3 5 9]),              [0.5 6.5 0 12]};
for ith_case = 1:size(boxesAndLimits,1)
    fcn_MapGen_AABBConvertToWalls(boxesAndLimits{ith_case,1}, FigNum=figNum);
    assert(isequal(axis(findobj(figHandle,'Type','axes')),boxesAndLimits{ith_case,2}), 'case %.0f', ith_case);
end

% A box without a limit can be plotted too
walls = fcn_MapGen_AABBConvertToWalls([-Inf 0 1 1], FigNum=figNum);
assert(isequal(size(walls),[5 2]));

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

% Call the function
walls = fcn_MapGen_AABBConvertToWalls(AABB, FigNum=[]);
assert(isequal(walls, fcn_MapGen_AABBConvertToWalls(AABB, ([])))); % the older form
assert(isequal(walls, fcn_MapGen_AABBConvertToWalls(AABB)));

% Check variable types
assert(isnumeric(walls));

% Check variable sizes
assert(isequal(size(walls),[5 2])); 

% Check variable values
assert(isequal(walls,[0,0;1,0;1,1;0,1;0,0]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

AABB = [0 0 1 1];

% Call the function
walls = fcn_MapGen_AABBConvertToWalls(AABB, FigNum=-1);
assert(isequal(walls, fcn_MapGen_AABBConvertToWalls(AABB, (-1)))); % the older form

% Check variable types
assert(isnumeric(walls));

% Check variable sizes
assert(isequal(size(walls),[5 2])); 

% Check variable values
assert(isequal(walls,[0,0;1,0;1,1;0,1;0,0]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

AABB = [0 0 1 1];

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    walls = fcn_MapGen_AABBConvertToWalls(AABB, FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    walls = fcn_MapGen_AABBConvertToWalls(AABB, FigNum=-1);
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

    %% Fails because the box has only three numbers
    fcn_MapGen_AABBConvertToWalls([0 0 1]);

    %% Fails because the figure number is given twice
    fcn_MapGen_AABBConvertToWalls([0 0 1 1], 1, FigNum=1);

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