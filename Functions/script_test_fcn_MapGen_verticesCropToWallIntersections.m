% script_test_fcn_MapGen_verticesCropToWallIntersections
% Tests: fcn_MapGen_verticesCropToWallIntersections
%
% IVSG template: test script v1.2 (2026-12-12)


% REVISION HISTORY:
% 
% 2021_07_15 by Sean Brennan, sbrennan@psu.edu
% - first write of script
% - remove dependence on test fixture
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
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20104 20105 20106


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

%% DEMO case: basic example with 2 intersections
figNum = 10001;
titleString = sprintf('DEMO case: basic example with 2 intersections');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 2 0; 1 3; 0 0];
inputVertices = [1 -1; 1 1; 2 2; 2 2.5; -1 2.5; -1 -1; 1 -1];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 5;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
assert(isequal(round(croppedVertices,4),round(...
    [...
    1.0000         0
    1.0000    1.0000
    1.5000    1.5000
    1.1667    2.5000
    0.8333    2.5000
    ]...
    ,4)));
assert(isequal(NwallsHit,3));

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

%% TEST case: Going from out to in
figNum = 20001;
titleString = sprintf('TEST case: Going from out to in');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [-0.3 0.2; 0.3 0.2];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 2;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
assert(all(([0 0.2; 0.3 0.2]-eps*[1 1; 1 1])<croppedVertices,'all') && all([0 0.2; 0.3 0.2]+eps*[1 1; 1 1]>croppedVertices,'all'));
assert(isequal(NwallsHit,1))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Going from in to out
figNum = 20002;
titleString = sprintf('TEST case: Going from in to out');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [0.3 0.2; 1.3 0.2];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 2;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
assert(all(([0.3 0.2; 1 0.2]-eps*[1 1; 1 1])<croppedVertices,'all') && all([0.3 0.2; 1 0.2]+eps*[1 1; 1 1]>croppedVertices,'all'));
assert(isequal(NwallsHit,1))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: all inside, nothing to crop
figNum = 20003;
titleString = sprintf('TEST case: all inside, nothing to crop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [0.3 0.2; 0.4 0.2];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 2;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
assert(all(([0.3 0.2; 0.4 0.2]-eps*[1 1; 1 1])<croppedVertices,'all') && all([0.3 0.2; 0.4 0.2]+eps*[1 1; 1 1]>croppedVertices,'all'));
assert(isequal(NwallsHit,0))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: all outside, returns empty
figNum = 20004;
titleString = sprintf('TEST case: all outside, returns empty');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [-0.3 0.2; -0.4 0.2];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
assert(isempty(croppedVertices));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
assert(isequal([],croppedVertices));
assert(isequal(NwallsHit,0))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: crossing over, crops both sides keeping inside
figNum = 20005;
titleString = sprintf('TEST case: crossing over, crops both sides keeping inside');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [-0.3 0.2; 1.4 0.2];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 2;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
true_answer = [0 0.2; 1 0.2]; % in the order of the string: left to right
assert(all((true_answer-eps*[1 1; 1 1])<croppedVertices,'all') && all(true_answer+eps*[1 1; 1 1]>croppedVertices,'all'));
assert(isequal(NwallsHit,2))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: aligned with edge, across, crops both sides keeping inside
figNum = 20006;
titleString = sprintf('TEST case: aligned with edge, across, crops both sides keeping inside');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [-0.3 0; 1.4 0];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 2;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
true_answer = [0 0; 1 0];
assert(all((true_answer-eps*[1 1; 1 1])<croppedVertices,'all') && all(true_answer+eps*[1 1; 1 1]>croppedVertices,'all'));
assert(isequal(NwallsHit,3))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: aligned with edge, inside to outside, crops outside but keeps edge
figNum = 20007;
titleString = sprintf('TEST case: aligned with edge, inside to outside, crops outside but keeps edge');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [0.5 0; 1.4 0];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 2;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
true_answer = [0.5 0; 1 0];
assert(all((true_answer-eps*[1 1; 1 1])<croppedVertices,'all') && all(true_answer+eps*[1 1; 1 1]>croppedVertices,'all'));
assert(isequal(NwallsHit,2))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: aligned with edge, on corner to outside, keeps only corner
figNum = 20008;
titleString = sprintf('TEST case: aligned with edge, on corner to outside, keeps only corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [1 0; 1.4 0];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 1;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
true_answer = [1 0];
assert(all((true_answer-eps*[1 1; 1 1])<croppedVertices,'all') && all(true_answer+eps*[1 1; 1 1]>croppedVertices,'all'));
assert(isequal(NwallsHit,2))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20101;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A line from inside the unit square, out through its right side
inputVertices = [0.5 0.5; 2 0.5];
walls = [0 0; 1 0; 1 1; 0 1; 0 0];
expectedVertices = [0.5 0.5; 1 0.5];

[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, FigNum=figNum);
assert(max(abs(croppedVertices-expectedVertices),[],'all')<1E-12 && isequal(NwallsHit,1));
assert(isequal(numel(findobj(figHandle,'Type','line')),3));

sameCalls = {{figNum}, {}, {[]}, {-1}, {'FigNum',-1}, {'FigNum',[]}};
for ith_case = 1:numel(sameCalls)
    [sameVertices, sameN] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, sameCalls{ith_case}{:});
    assert(isequal(sameVertices,croppedVertices) && isequal(sameN,NwallsHit), 'case %.0f', ith_case);
end
assert(isequal(numel(findobj(figHandle,'Type','line')),3));

%% TEST case: the figure number given both ways is an error
figNum = 20102;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

errorID = '';
try
    fcn_MapGen_verticesCropToWallIntersections([0.5 0.5; 2 0.5], [0 0; 1 0; 1 1; 0 1; 0 0], -1, FigNum=figNum);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:verticesCropToWallIntersections:bothForms'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed
figNum = 20103;
titleString = sprintf('TEST case: inputs that are not allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodVertices = [0.5 0.5; 2 0.5];
goodWalls = [0 0; 1 0; 1 1; 0 1; 0 0];
badInputs = {
    [0.5 0.5],         goodWalls,    'badInputVertices'; % one row
    [1 2 3; 4 5 6],    goodWalls,    'badInputVertices'; % three columns
    [0 0; NaN 1],      goodWalls,    'badInputVertices'; % a NaN
    [],                goodWalls,    'badInputVertices'; % nothing
    goodVertices,      [0 0],        'badWalls';         % one row
    goodVertices,      [0 0; 1 NaN], 'badWalls'};        % a NaN
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_verticesCropToWallIntersections(badInputs{ith_case,1:2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:verticesCropToWallIntersections:' badInputs{ith_case,3}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: the points are in the order of the string
figNum = 20104;
titleString = sprintf('TEST case: the points are in the order of the string');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
% Three walls away and back: in at the left, out at the right, and back in
inputVertices = [-1 0.2; 2 0.2; 2 0.8; 0.5 0.8];
croppedVertices = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls);
assert(isequal(size(croppedVertices),[4 2]));
assert(max(abs(croppedVertices-[0 0.2; 1 0.2; 1 0.8; 0.5 0.8]),[],'all')<1e-12);
% The same string backward gives the same points backward
backward = fcn_MapGen_verticesCropToWallIntersections(flipud(inputVertices), walls);
assert(max(abs(flipud(backward)-croppedVertices),[],'all')<1e-12);

%% TEST case: a point that is visited again is kept
figNum = 20105;
titleString = sprintf('TEST case: a point that is visited again is kept');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
triangle = [0.2 0.2; 0.8 0.2; 0.5 0.8; 0.2 0.2]; % closed
assert(isequal(fcn_MapGen_verticesCropToWallIntersections(triangle, walls), triangle));
% Repeated right after itself, it is there once
assert(isequal(fcn_MapGen_verticesCropToWallIntersections(triangle([1 1 2 3 3 4],:), walls), triangle));

%% TEST case: the size and place of the shapes, and whole-number classes, do not matter
figNum = 20106;
titleString = sprintf('TEST case: the size and place of the shapes, and whole-number classes, do not matter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

walls = [0 0; 1 0; 1 1; 0 1; 0 0];
inputVertices = [-1 0.25; 0.5 0.5; 2 0.75];
[expectedVertices, expectedN] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls);
assert(isequal(size(expectedVertices),[3 2]) && expectedN==2);
for thisCase = {1e-9 [0 0]; 1e6 [0 0]; 100 [5e5 4e6]}'
    [croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices*thisCase{1}+thisCase{2}, walls*thisCase{1}+thisCase{2});
    assert(isequal(size(croppedVertices),[3 2]) && NwallsHit==2, 'size %g', thisCase{1});
    assert(max(abs((croppedVertices-thisCase{2})/thisCase{1}-expectedVertices),[],'all')<1e-9);
end
croppedVertices = fcn_MapGen_verticesCropToWallIntersections(uint8([1 1; 9 1]), uint8(4*walls));
assert(isequal(croppedVertices,[1 1; 4 1]));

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

walls = [0 0; 2 0; 1 3; 0 0];
inputVertices = [1 -1; 1 1; 2 2; 2 2.5; -1 2.5; -1 -1; 1 -1];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, ([]));

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 5;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
assert(isequal(round(croppedVertices,4),round(...
    [...
    1.0000         0
    1.0000    1.0000
    1.5000    1.5000
    1.1667    2.5000
    0.8333    2.5000
    ]...
    ,4)));
assert(isequal(NwallsHit,3));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

walls = [0 0; 2 0; 1 3; 0 0];
inputVertices = [1 -1; 1 1; 2 2; 2 2.5; -1 2.5; -1 -1; 1 -1];

% Call the function
[croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (-1));

% Check variable types
assert(isnumeric(croppedVertices));
assert(isnumeric(NwallsHit));

% Check variable sizes
Nvertices = 5;
assert(isequal(size(croppedVertices),[Nvertices 2]));
assert(isequal(size(NwallsHit),[1 1]));

% Check variable values
assert(isequal(round(croppedVertices,4),round(...
    [...
    1.0000         0
    1.0000    1.0000
    1.5000    1.5000
    1.1667    2.5000
    0.8333    2.5000
    ]...
    ,4)));
assert(isequal(NwallsHit,3));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

walls = [0 0; 2 0; 1 3; 0 0];
inputVertices = [1 -1; 1 1; 2 2; 2 2.5; -1 2.5; -1 -1; 1 -1];

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [croppedVertices, NwallsHit] = fcn_MapGen_verticesCropToWallIntersections(inputVertices, walls, (-1));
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