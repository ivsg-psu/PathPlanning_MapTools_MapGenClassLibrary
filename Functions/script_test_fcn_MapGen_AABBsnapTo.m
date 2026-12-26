% script_test_fcn_MapGen_AABBsnapTo
% Tests: fcn_MapGen_AABBsnapTo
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
% - The demo shows the new form of the call, with SnapType= and FigNum=
% - Added TEST cases 20101 to 20103: the older form, both forms at once,
%   % and inputs that are not allowed
% - Checks each case's own figure, not the current one
% - One of two cases with figure number 30006 is now 30009
% - Added TEST cases 30010, the closest wall in boxes that are not square
%   % (B043); 20104, wrong snap types (B044); and 40002, a vector that ends
%   % outside the box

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

%% DEMO case: self-intersection
figNum = 10001;
titleString = sprintf('DEMO case: self-intersection');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.3 0.2];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, SnapType=snapType, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.1667         0],round(snapPoint,4)))
assert(isequal(1,wallNumber))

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

%% Snap Type 0
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                     _______                    ___
%  / ____|                   |__   __|                  / _ \
% | (___  _ __   __ _ _ __      | |_   _ _ __   ___    | | | |
%  \___ \| '_ \ / _` | '_ \     | | | | | '_ \ / _ \   | | | |
%  ____) | | | | (_| | |_) |    | | |_| | |_) |  __/   | |_| |
% |_____/|_| |_|\__,_| .__/     |_|\__, | .__/ \___|    \___/
%                    | |            __/ | |
%                    |_|           |___/|_|

% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Snap%20Type%20%20%200
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All snap type 0 start with number 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases with Snap Type 0\n');

%% TEST case: inside, close to bottom
figNum = 20001;
titleString = sprintf('TEST case: inside, close to bottom');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.3 0.2];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.1667         0],round(snapPoint,4)))
assert(isequal(1,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: inside, close to right
figNum = 20002;
titleString = sprintf('TEST case: inside, close to right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.8 0.4];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([1.0000    0.3333],round(snapPoint,4)))
assert(isequal(2,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: inside, close to top
figNum = 20003;
titleString = sprintf('TEST case: inside, close to top');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.6 0.9];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.6250    1.0000],round(snapPoint,4)))
assert(isequal(3,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: inside, close to left
figNum = 20004;
titleString = sprintf('TEST case: inside, close to left');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.2 0.7];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0    0.8333],round(snapPoint,4)))
assert(isequal(4,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: outside, close to bottom
figNum = 20005;
titleString = sprintf('TEST case: outside, close to bottom');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.3 -0.2];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.3000   -0.2000],round(snapPoint,4)))
assert(isequal(1,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% check snap type 1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                     _______                   __
%  / ____|                   |__   __|                 /_ |
% | (___  _ __   __ _ _ __      | |_   _ _ __   ___     | |
%  \___ \| '_ \ / _` | '_ \     | | | | | '_ \ / _ \    | |
%  ____) | | | | (_| | |_) |    | | |_| | |_) |  __/    | |
% |_____/|_| |_|\__,_| .__/     |_|\__, | .__/ \___|    |_|
%                    | |            __/ | |
%                    |_|           |___/|_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Snap%20Type%20%20%201
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All Snap Type 1 tests start with number 3
close all;
fprintf(1,'Figure: 3XXXXXX: TEST mode cases with Snap Type 1\n');

%% TEST case: Snap type 1, inside, close to bottom
figNum = 30001;
titleString = sprintf('TEST case: Snap type 1, inside, close to bottom');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.3 0.2];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.3         0],round(snapPoint,4)))
assert(isequal(1,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Snap type 1, inside, close to right
figNum = 30002;
titleString = sprintf('TEST case: Snap type 1, inside, close to right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.8 0.4];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([1.0000    0.4],round(snapPoint,4)))
assert(isequal(2,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Snap type 1, inside, close to top
figNum = 30003;
titleString = sprintf('TEST case: Snap type 1, inside, close to top');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.6 0.9];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.6    1.0000],round(snapPoint,4)))
assert(isequal(3,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: Snap type 1, inside, close to left
figNum = 30004;
titleString = sprintf('TEST case: Snap type 1, inside, close to left');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.2 0.7];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0    0.7],round(snapPoint,4)))
assert(isequal(4,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Snap type 1, inside, close to bottom
figNum = 30005;
titleString = sprintf('TEST case: Snap type 1, inside, close to bottom');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.3 -0.2];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.3000   -0.2000],round(snapPoint,4)))
assert(isequal(1,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Snap type 1, outside, close to right
figNum = 30006;
titleString = sprintf('TEST case: Snap type 1, outside, close to right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [1.2 0.4];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([1.2000    0.4000],round(snapPoint,4)))
assert(isequal(2,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Snap type 1, outside, close to top
figNum = 30009;
titleString = sprintf('TEST case: Snap type 1, outside, close to top');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.6 1.1];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.6000    1.1000],round(snapPoint,4)))
assert(isequal(3,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Snap type 1, outside, close to top
figNum = 30007;
titleString = sprintf('TEST case: Snap type 1, outside, close to top');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.6 1.1];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.6000    1.1000],round(snapPoint,4)))
assert(isequal(3,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Snap type 1, outside, close to left
figNum = 30008;
titleString = sprintf('TEST case: Snap type 1, outside, close to left');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [-0.2 0.7];
snapType = 1;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([-0.2000    0.7000],round(snapPoint,4)))
assert(isequal(4,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% check snap type 2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                     _______                   ___
%  / ____|                   |__   __|                 |__ \
% | (___  _ __   __ _ _ __      | |_   _ _ __   ___       ) |
%  \___ \| '_ \ / _` | '_ \     | | | | | '_ \ / _ \     / /
%  ____) | | | | (_| | |_) |    | | |_| | |_) |  __/    / /_
% |_____/|_| |_|\__,_| .__/     |_|\__, | .__/ \___|   |____|
%                    | |            __/ | |
%                    |_|           |___/|_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Snap%20Type%20%20%202
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All snap type 2's start with the number 4
close all;
fprintf(1,'Figure: 4XXXXXX: TEST mode cases with Snap Type 2\n');

%% TEST case: Snap type 2, user-defined vector
figNum = 40001;
titleString = sprintf('TEST case: Snap type 2, user-defined vector');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

axisAlignedBoundingBox = [0 0 1 1];
testPoint = [0.2 0.7; 0.2 0.9];
snapType = 2;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (figNum) );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(snapPoint));
assert(isnumeric(wallNumber));

% Check variable sizes
assert(isequal(size(snapPoint),[1 2]));
assert(isequal(size(wallNumber),[1 1]));

% Check variable values
assert(isequal([0.2000    1.0000],round(snapPoint,4)))
assert(isequal(3,wallNumber))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: Snap type 2, the vector ends outside the box, or is short
figNum = 40002;
titleString = sprintf('TEST case: Snap type 2, the vector ends outside the box, or is short');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The length does not matter, only the start and the direction
for vectorEnd = {[0.6 0.2],[1.5 0.2]}
    [snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo([0 0 1 1], [0.5 0.2; vectorEnd{1}], SnapType=2);
    assert(max(abs(snapPoint-[1 0.2]))<1E-12);
    assert(isequal(wallNumber,2));
end

%% TEST case: Snap type 1, the closest wall in boxes that are not square (B043)
figNum = 30010;
titleString = sprintf('TEST case: Snap type 1, the closest wall in boxes that are not square (B043)');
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
    [snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(cases{ith_case,1}, cases{ith_case,2}, SnapType=1);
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
    [~, wallNumber] = fcn_MapGen_AABBsnapTo([0 0 1 1], cases{ith_case,1}, SnapType=1);
    assert(isequal(wallNumber,cases{ith_case,2}), 'case %.0f', ith_case);
end

%% TEST case: wrong snap types, and points that do not fit the type (B044)
figNum = 20104;
titleString = sprintf('TEST case: wrong snap types, and points that do not fit the type (B044)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

inside = [0.3 0.2]; outside = [1.3 0.2];
badInputs = {
    inside,             3,     'badSnapType';
    outside,            3,     'badSnapType';    % was accepted
    outside,            1.5,   'badSnapType';    % was accepted
    outside,            NaN,   'badSnapType';    % was accepted
    outside,            'a',   'badSnapType';    % was accepted
    inside,             [1 1], 'badSnapType';
    [inside; 0.4 0.4],  0,     'badTestPoint';   % two points
    [inside; 0.4 0.4],  1,     'badTestPoint';   % gave a wrong answer
    inside,             2,     'badTestPoint';   % not a vector
    [inside; inside],   2,     'badTestPoint';   % no direction
    [outside; inside],  2,     'badTestPoint'};  % starts outside
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_AABBsnapTo([0 0 1 1], badInputs{ith_case,1}, SnapType=badInputs{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:AABBsnapTo:' badInputs{ith_case,3}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end

%% TEST case: the older form, with the options by position, gives the same
figNum = 20101;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

AABB = [0 0 4 2];
testPoint = [3.5 1.2]; % the middle is [2 1], so the direction is [1.5 0.2]
expected0 = [4 1+0.2*2/1.5]; % the ray reaches x = 4
expected1 = [4 1.2];         % the closest wall, straight to the right

[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(AABB, testPoint, SnapType=1, FigNum=figNum);
assert(isequal(snapPoint,expected1) && isequal(wallNumber,2));
assert(isequal(numel(findobj(figHandle,'Type','line')),4));
clf(figHandle);
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(AABB, testPoint, 1, figNum);
assert(isequal(snapPoint,expected1) && isequal(wallNumber,2));
assert(isequal(numel(findobj(figHandle,'Type','line')),4));

% Options left out, or given as empty
sameCalls = {{}, {[]}, {[],[]}, {0}, {0,-1}, {'SnapType',0}, {'FigNum',-1}, {[],'FigNum',-1}, {0,'FigNum',[]}};
for ith_case = 1:numel(sameCalls)
    [snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(AABB, testPoint, sameCalls{ith_case}{:});
    assert(max(abs(snapPoint-expected0))<1E-12 && isequal(wallNumber,2), 'case %.0f', ith_case);
end

%% TEST case: an option given both ways is an error
figNum = 20102;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

bothWays = {{1,'SnapType',1}, {[],-1,'FigNum',figNum}};
for ith_case = 1:numel(bothWays)
    errorID = '';
    try
        fcn_MapGen_AABBsnapTo([0 0 1 1], [0.3 0.2], bothWays{ith_case}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:AABBsnapTo:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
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
    [0 0 1],     goodPoint,         'badAxisAlignedBoundingBox'; % three numbers
    [0 0 NaN 1], goodPoint,         'badAxisAlignedBoundingBox'; % a NaN
    goodBox,     [1 2 3],           'badTestPoint';              % three columns
    goodBox,     [0 0; 1 1; 2 2],   'badTestPoint';              % three rows
    goodBox,     [NaN 0],           'badTestPoint';              % a NaN
    goodBox,     [],                'badTestPoint';              % nothing
    goodBox,     'ab',              'badTestPoint'};             % text
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_AABBsnapTo(badInputs{ith_case,1}, badInputs{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:AABBsnapTo:' badInputs{ith_case,3}]), 'case %.0f: error ID "%s"', ith_case, errorID);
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
testPoint = [0.3 0.2];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), ([]) );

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
testPoint = [0.3 0.2];
snapType = 0;

% Call the function
[snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (-1) );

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
testPoint = [0.3 0.2];
snapType = 0;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), ([]) );
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [snapPoint, wallNumber] = fcn_MapGen_AABBsnapTo(axisAlignedBoundingBox, testPoint, (snapType), (-1) );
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