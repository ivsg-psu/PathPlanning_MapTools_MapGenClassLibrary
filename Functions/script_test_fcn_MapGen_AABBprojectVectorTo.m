% script_test_fcn_MapGen_AABBprojectVectorTo
% Tests: fcn_MapGen_AABBprojectVectorTo
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_07_14 by Sean Brennan, sbrennan@psu.edu
% - first write of script
% 
% 2025_04_24 by Sean Brennan, sbrennan@psu.edu
% - fixed calls to match revised function
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Real cases: before, every call and every check was commented out. The
%   % expected values are worked out by hand, in the comments
% - The demo shows the new form of the call, with SnapType= and FigNum=
% - Added cases for the older form, both forms at once, and inputs that are
%   % not allowed
% - Added TEST case 20006: wallNumber for a point inside the box with
%   % SnapType=1 (B024)
% - Added TEST cases 20007 to 20009: the closest wall in boxes that are not
%   % square (B033), a point in the middle, and wrong snap types

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


close all;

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

%% DEMO case: project a point onto the wall of its box
figNum = 10001;
titleString = sprintf('DEMO case: project a point onto the wall of its box');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1]; % [xmin ymin xmax ymax]
projectionVector = [0.3 0.2];       % the test point, [x y]

% The call, exactly as you would type it:
%   axisAlignedBoundingBox - the box, defined above
%   projectionVector       - the test point, defined above
%   SnapType               - 0: along the line from the middle of the box
%   FigNum                 - the figure to plot into (omit it for no plot)
[snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo(axisAlignedBoundingBox, projectionVector, SnapType=0, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% From the middle, [0.5 0.5], the direction is [-0.2 -0.3]. The bottom wall
% is 0.5 down, so x = 0.5 - 0.2*(0.5/0.3) = 1/6
assert(isequal(size(snapPoint),[1 2]));
assert(max(abs(snapPoint-[1/6 0]))<1E-12);
assert(isequal(wallNumber,1));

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

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: SnapType 0, a point inside, toward each of the four walls
figNum = 20001;
titleString = sprintf('TEST case: SnapType 0, a point inside, toward each of the four walls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The middle is [0.5 0.5]. Each expected point is the middle, plus the
% direction to the test point, made long enough to reach the wall:
cases = {
    [0.3 0.2], [1/6 0],   1;  % direction [-0.2 -0.3], times 0.5/0.3
    [0.8 0.4], [1 1/3],   2;  % direction [ 0.3 -0.1], times 0.5/0.3
    [0.6 0.9], [0.625 1], 3;  % direction [ 0.1  0.4], times 0.5/0.4
    [0.2 0.7], [0 5/6],   4}; % direction [-0.3  0.2], times 0.5/0.3
for ith_case = 1:size(cases,1)
    [snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo([0 0 1 1], cases{ith_case,1}, SnapType=0);
    assert(max(abs(snapPoint-cases{ith_case,2}))<1E-12, 'case %.0f', ith_case);
    assert(isequal(wallNumber,cases{ith_case,3}), 'case %.0f', ith_case);
end

%% TEST case: SnapType 0, in a box that is not square and not at the origin
figNum = 20002;
titleString = sprintf('TEST case: SnapType 0, in a box that is not square and not at the origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The middle is [12 -4], the direction [1 0.2]. The right wall is 2 to the
% right, so y = -4 + 0.2*2
[snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo([10 -5 14 -3], [13 -3.8]);
assert(max(abs(snapPoint-[14 -3.6]))<1E-12);
assert(isequal(wallNumber,2));

%% TEST case: a point outside stays where it is, with either snap type
figNum = 20003;
titleString = sprintf('TEST case: a point outside stays where it is, with either snap type');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The wall is the one that the line from the middle passes through
cases = {
    [0.3 -0.2], 1;
    [1.2 0.4],  2;
    [0.6 1.1],  3;
    [-0.2 0.7], 4};
for snapType = [0 1]
    for ith_case = 1:size(cases,1)
        [snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo([0 0 1 1], cases{ith_case,1}, SnapType=snapType);
        assert(isequal(snapPoint,cases{ith_case,1}), 'case %.0f', ith_case);
        assert(isequal(wallNumber,cases{ith_case,2}), 'case %.0f', ith_case);
    end
end

%% TEST case: a point on the wall counts as outside, and stays where it is
figNum = 20004;
titleString = sprintf('TEST case: a point on the wall counts as outside, and stays where it is');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo([0 0 1 1], [1 0.75]);
assert(isequal(snapPoint,[1 0.75]));
assert(isequal(wallNumber,2));

%% TEST case: SnapType 1, a point inside moves straight to the closest wall
figNum = 20005;
titleString = sprintf('TEST case: SnapType 1, a point inside moves straight to the closest wall');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Only one of x and y changes. (The wall number is in the next case)
cases = {
    [0.3 0.2], [0.3 0];   % down
    [0.8 0.4], [1 0.4];   % right
    [0.6 0.9], [0.6 1];   % up
    [0.2 0.7], [0 0.7]};  % left
for ith_case = 1:size(cases,1)
    snapPoint = fcn_MapGen_AABBprojectVectorTo([0 0 1 1], cases{ith_case,1}, SnapType=1);
    assert(isequal(snapPoint,cases{ith_case,2}), 'case %.0f', ith_case);
end

%% TEST case: SnapType 1, the wall number for a point inside (B024)
figNum = 20006;
titleString = sprintf('TEST case: SnapType 1, the wall number for a point inside (B024)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The points of the case before, and the wall that each one moves to: 1 is
% the bottom, 2 the right, 3 the top, 4 the left
cases = {
    [0.3 0.2], [0.3 0], 1;
    [0.8 0.4], [1 0.4], 2;
    [0.6 0.9], [0.6 1], 3;
    [0.2 0.7], [0 0.7], 4};
for ith_case = 1:size(cases,1)
    [snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo([0 0 1 1], cases{ith_case,1}, SnapType=1);
    assert(isequal(snapPoint,cases{ith_case,2}), 'case %.0f', ith_case);
    assert(isequal(wallNumber,cases{ith_case,3}), 'case %.0f', ith_case);
end

%% TEST case: SnapType 1, the closest wall in boxes that are not square (B033)
figNum = 20007;
titleString = sprintf('TEST case: SnapType 1, the closest wall in boxes that are not square (B033)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A wide and a tall box. By the angle from the middle, the first point went
% to the right wall, 3 away, though the bottom wall is only 0.5 away
cases = {
    [0 0 10 2], [7 0.5], [7 0],   1;
    [0 0 10 2], [7 1.6], [7 2],   3;
    [0 0 10 2], [9.8 1], [10 1],  2;
    [0 0 10 2], [0.3 1], [0 1],   4;
    [0 0 2 10], [0.5 7], [0 7],   4;
    [0 0 2 10], [1.6 3], [2 3],   2;
    [0 0 2 10], [1 9.8], [1 10],  3};
for ith_case = 1:size(cases,1)
    [snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo(cases{ith_case,1}, cases{ith_case,2}, SnapType=1);
    assert(isequal(snapPoint,cases{ith_case,3}), 'case %.0f', ith_case);
    assert(isequal(wallNumber,cases{ith_case,4}), 'case %.0f', ith_case);
end

% Equally far from two walls of a square, or from all four
cases = {
    [0.75 0.75], 3;  % right and top
    [0.25 0.75], 4;  % top and left
    [0.25 0.25], 1;  % left and bottom
    [0.75 0.25], 2;  % bottom and right
    [0.5 0.5],   2}; % all four
for ith_case = 1:size(cases,1)
    [~, wallNumber] = fcn_MapGen_AABBprojectVectorTo([0 0 1 1], cases{ith_case,1}, SnapType=1);
    assert(isequal(wallNumber,cases{ith_case,2}), 'case %.0f', ith_case);
end

%% TEST case: SnapType 0, a point exactly in the middle goes to the right wall
figNum = 20008;
titleString = sprintf('TEST case: SnapType 0, a point exactly in the middle goes to the right wall');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo([0 0 4 2], [2 1]);
assert(isequal(snapPoint,[4 1]));
assert(isequal(wallNumber,2));

%% TEST case: a snap type that does not exist is an error
figNum = 20009;
titleString = sprintf('TEST case: a snap type that does not exist is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for badSnapType = {2, NaN, 'a', [0 1]}
    errorID = '';
    try
        fcn_MapGen_AABBprojectVectorTo([0 0 1 1], [0.3 0.2], SnapType=badSnapType{1});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:AABBprojectVectorTo:badSnapType'), 'error ID "%s"', errorID);
end

%% TEST case: the older form, with the options by position, gives the same
figNum = 20101;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

AABB = [0 0 1 1];
testPoint = [0.8 0.4];
[snapByName, wallByName] = fcn_MapGen_AABBprojectVectorTo(AABB, testPoint, SnapType=0, FigNum=figNum);
assert(isequal(numel(findobj(figHandle,'Type','line')),4));

sameCalls = {{0,figNum}, {}, {[]}, {[],[]}, {0}, {0,-1}, {'SnapType',0}, {'FigNum',-1}, {[],'FigNum',-1}};
for ith_case = 1:numel(sameCalls)
    [snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo(AABB, testPoint, sameCalls{ith_case}{:});
    assert(isequal(snapPoint,snapByName) && isequal(wallNumber,wallByName), 'case %.0f', ith_case);
end
assert(isequal(numel(findobj(figHandle,'Type','line')),4));

% The other snap type, by position
assert(isequal(fcn_MapGen_AABBprojectVectorTo(AABB, testPoint, 1),[1 0.4]));

%% TEST case: an option given both ways is an error
figNum = 20102;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

bothWays = {{1,'SnapType',1}, {[],-1,'FigNum',figNum}};
for ith_case = 1:numel(bothWays)
    errorID = '';
    try
        fcn_MapGen_AABBprojectVectorTo([0 0 1 1], [0.3 0.2], bothWays{ith_case}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:AABBprojectVectorTo:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed
figNum = 20103;
titleString = sprintf('TEST case: inputs that are not allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodBox = [0 0 1 1];
goodPoint = [0.3 0.2];
badInputs = {
    [0 0 1],     goodPoint,            'badAxisAlignedBoundingBox'; % three numbers
    [0 0 NaN 1], goodPoint,            'badAxisAlignedBoundingBox'; % a NaN
    goodBox,     [0.2 0.7; 0.2 0.9],   'badProjectionVector';       % two points
    goodBox,     [1 2 3],              'badProjectionVector';       % three columns
    goodBox,     [NaN 0],              'badProjectionVector';       % a NaN
    goodBox,     [],                   'badProjectionVector'};      % nothing
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_AABBprojectVectorTo(badInputs{ith_case,1}, badInputs{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:AABBprojectVectorTo:' badInputs{ith_case,3}]), 'case %.0f: error ID "%s"', ith_case, errorID);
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

axisAlignedBoundingBox = [0 0 1 1];
projectionVector = [0.3 0.2];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo(axisAlignedBoundingBox, projectionVector, (snapType), ([]) );

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.1667         0],round(snapPoint,4)))
assert(isequal(1,wallNumber))

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

axisAlignedBoundingBox = [0 0 1 1];
projectionVector = [0.3 0.2];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo(axisAlignedBoundingBox, projectionVector, (snapType), (-1) );

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.1667         0],round(snapPoint,4)))
assert(isequal(1,wallNumber))

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

axisAlignedBoundingBox = [0 0 1 1];
projectionVector = [0.3 0.2];
snapType = 0;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo(axisAlignedBoundingBox, projectionVector, (snapType), ([]) );
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [snapPoint, wallNumber] = fcn_MapGen_AABBprojectVectorTo(axisAlignedBoundingBox, projectionVector, (snapType), (-1) );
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