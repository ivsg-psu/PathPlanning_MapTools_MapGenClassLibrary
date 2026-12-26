% script_test_fcn_MapGen_gridDilateByN
% Tests: fcn_MapGen_gridDilateByN
%
% IVSG template: test script v1.2 (2026-12-12)

%
% REVISION HISTORY:
%
% 2008_10_18 by Sean Brennan
% -- first write of function
% 2025_07_17 by Sean Brennan
% -- imported into MapGen library with updates to formatting
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- renamed, with the function it tests (W009)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The DEMO cases show the new form of the call, with options by name
% - Added TEST cases: the older form gives the same, both forms at once are
%   % an error, and which inputs are refused
% - Each plotting case checks its own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20007 and 20008: one multiplier alone is refused, in
%   % every form (B036), and matrices of whole-number types

% TO-DO:
%
% (none)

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

%% DEMO case: random 100x100 matrix, 10% occupied, dilation of 1
figNum = 10001;
titleString = sprintf('DEMO case: random 100x100 matrix, 10%% occupied, dilation of 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = rand(100,100)<0.1; % about 10 percent occupied
% percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, (28282));
dilationLevel = 1;

% The call, exactly as you would type it:
%   occupancyMatrix - the map: larger than 0 where occupied
%   dilationLevel   - by how many cells to grow the occupied places
%   FigNum          - the figure to plot into (omit it for no plot)
[dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(dilatedMatrix));
assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(dilatedMatrix>=0)));
assert(all(all(leftDilationMultiplier>=0)));
assert(all(all(rightDilationMultiplier>=0)));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: random 100x100 matrix, 2% occupied, dilation of 2
figNum = 10002;
titleString = sprintf('DEMO case: random 100x100 matrix, 2%% occupied, dilation of 2');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = rand(100,100)<0.02; % about 2 percent occupied
% percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, (28282));
dilationLevel = 2;

% The call, exactly as you would type it:
%   occupancyMatrix - the map: larger than 0 where occupied
%   dilationLevel   - by how many cells to grow the occupied places
%   FigNum          - the figure to plot into (omit it for no plot)
[dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(dilatedMatrix));
assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(dilatedMatrix>=0)));
assert(all(all(leftDilationMultiplier>=0)));
assert(all(all(rightDilationMultiplier>=0)));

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
% TEST figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: 10x10 matrix, exactly 50% occupied by column, converted to exactly 60% by 1-step dilation
figNum = 20001;
titleString = sprintf('TEST case: 10x10 matrix, exactly 50%% occupied by column, converted to exactly 60%% by 1-step dilation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = [zeros(10,5) ones(10,5)];
dilationLevel = 1;
leftDilationMultiplier = [];
rightDilationMultiplier = [];

% Call the function
[dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
    (leftDilationMultiplier), (rightDilationMultiplier), (figNum));


sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(dilatedMatrix));
assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(dilatedMatrix>=0)));
assert(all(all(leftDilationMultiplier>=0)));
assert(all(all(rightDilationMultiplier>=0)));
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix>0,-1);
assert(isequal(round(percentOccupied,6),0.6));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 10x10 matrix, exactly 50% occupied by column, converted to exactly 70% by 2-step dilation
figNum = 20002;
titleString = sprintf('TEST case: 10x10 matrix, exactly 50%% occupied by column, converted to exactly 70%% by 2-step dilation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = [zeros(10,5) ones(10,5)];
dilationLevel = 2;
leftDilationMultiplier = [];
rightDilationMultiplier = [];

% Call the function
[dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
    (leftDilationMultiplier), (rightDilationMultiplier), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(dilatedMatrix));
assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(dilatedMatrix>=0)));
assert(all(all(leftDilationMultiplier>=0)));
assert(all(all(rightDilationMultiplier>=0)));
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix>0,-1);
assert(isequal(round(percentOccupied,6),0.7));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: 10x10 matrix, exactly 50% occupied by row, converted to exactly 70% by 2-step dilation
figNum = 20003;
titleString = sprintf('TEST case: 10x10 matrix, exactly 50%% occupied by row, converted to exactly 70%% by 2-step dilation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = [zeros(5,10); ones(5,10)];
dilationLevel = 2;
leftDilationMultiplier = [];
rightDilationMultiplier = [];

% Call the function
[dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
    (leftDilationMultiplier), (rightDilationMultiplier), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(dilatedMatrix));
assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(dilatedMatrix>=0)));
assert(all(all(leftDilationMultiplier>=0)));
assert(all(all(rightDilationMultiplier>=0)));
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix>0,-1);
assert(isequal(round(percentOccupied,6),0.7));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: the older form, with the options by position, gives the same
figNum = 20004;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = rand(RandStream('mt19937ar','Seed',1),12,9)<0.2;
[byName, leftDilationMultiplier, rightDilationMultiplier] = fcn_MapGen_gridDilateByN(occupancyMatrix, 2, FigNum=figNum);
imageByName = get(findobj(figHandle,'Type','image'),'CData');
clf(figHandle);
[byPosition, left2, right2] = fcn_MapGen_gridDilateByN(occupancyMatrix, 2, [], [], figNum);
assert(isequal(byName,byPosition));
assert(isequal(leftDilationMultiplier,left2));
assert(isequal(rightDilationMultiplier,right2));
assert(isequal(size(imageByName),[12 9]));
assert(isequal(imageByName, get(findobj(figHandle,'Type','image'),'CData')));

% With multipliers from an earlier call, the dilation level is not used
assert(isequal(byName, fcn_MapGen_gridDilateByN(occupancyMatrix, 7, ...
    LeftDilationMultiplier=leftDilationMultiplier, RightDilationMultiplier=rightDilationMultiplier)));
assert(isequal(byName, fcn_MapGen_gridDilateByN(occupancyMatrix, 7, leftDilationMultiplier, rightDilationMultiplier)));


%% TEST case: an option given both ways is an error
figNum = 20005;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_checkErrors({
    @() fcn_MapGen_gridDilateByN(eye(3),1,eye(3),eye(3),LeftDilationMultiplier=eye(3));
    @() fcn_MapGen_gridDilateByN(eye(3),1,eye(3),eye(3),RightDilationMultiplier=eye(3));
    @() fcn_MapGen_gridDilateByN(eye(3),1,[],[],-1,FigNum=-1)}, repmat({'bothForms'},3,1));

%% TEST case: inputs that are refused
figNum = 20006;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badMatrices = {[]; 1; [1 1 1]; [1; 1]; [0 1; 1 NaN]; [0 1; 1 -1]; ['ab';'cd']; {0 1; 1 0}; ones(3,3,2)};
badLevels   = {[]; -1; 1.5; NaN; [1 1]; 'a'; true};
for ith_case = 1:numel(badMatrices)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateByN(badMatrices{ith_case},1)}, {'badOccupancyMatrix'});
end
for ith_case = 1:numel(badLevels)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateByN(eye(3),badLevels{ith_case})}, {'badDilationLevel'});
end
badCalls = {
    @() fcn_MapGen_gridDilateByN(eye(3),1,LeftDilationMultiplier=eye(3)),                                    'badRightDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,[],eye(3)),                                                        'badLeftDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,eye(4),eye(3)),                                                    'badLeftDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,eye(3),eye(4)),                                                    'badRightDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,LeftDilationMultiplier=-eye(3),RightDilationMultiplier=eye(3)),    'badLeftDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,LeftDilationMultiplier=eye(3),RightDilationMultiplier=-eye(3)),    'badRightDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,nan(3),eye(3)),                                                    'badLeftDilationMultiplier'};
fcn_INTERNAL_checkErrors(badCalls(:,1), badCalls(:,2));

%% TEST case: one multiplier without the other is refused, in every form (B036)
figNum = 20007;
titleString = sprintf('TEST case: one multiplier without the other is refused, in every form (B036)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = {
    @() fcn_MapGen_gridDilateByN(eye(3),1,eye(3)),                                'badRightDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,eye(3),[]),                             'badRightDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,eye(3),[],-1),                          'badRightDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,LeftDilationMultiplier=eye(3),FigNum=-1), 'badRightDilationMultiplier';
    @() fcn_MapGen_gridDilateByN(eye(3),1,[],eye(3),-1),                          'badLeftDilationMultiplier'};
fcn_INTERNAL_checkErrors(badCalls(:,1), badCalls(:,2));

% One by position and the other by name are both given
[expected, leftMultiplier, rightMultiplier] = fcn_MapGen_gridDilateByN(eye(3),1);
assert(isequal(expected, fcn_MapGen_gridDilateByN(eye(3),1,leftMultiplier,RightDilationMultiplier=rightMultiplier)));

%% TEST case: matrices of whole-number types give the same as other numbers
figNum = 20008;
titleString = sprintf('TEST case: matrices of whole-number types give the same as other numbers');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

occupancyMatrix = [0 0 1 0; 1 0 0 0; 0 0 0 1];
expected = fcn_MapGen_gridDilateByN(occupancyMatrix,1);
for thisType = {'uint8','int32','single','logical'}
    if strcmp(thisType{1},'logical'), thisMatrix = occupancyMatrix>0; else, thisMatrix = cast(occupancyMatrix,thisType{1}); end
    assert(isequal(expected, fcn_MapGen_gridDilateByN(thisMatrix,1)));
    assert(isequal(expected, fcn_MapGen_gridDilateByN(thisMatrix,1,[],[],-1)));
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

occupancyMatrix = rand(100,100)<0.1; % about 10 percent occupied
% percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, (28282));
dilationLevel = 1;
leftDilationMultiplier = [];
rightDilationMultiplier = [];

% Call the function
[dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
    (leftDilationMultiplier), (rightDilationMultiplier), ([]));

% Check variable types
assert(isnumeric(dilatedMatrix));
assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(dilatedMatrix>=0)));
assert(all(all(leftDilationMultiplier>=0)));
assert(all(all(rightDilationMultiplier>=0)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

occupancyMatrix = rand(100,100)<0.1; % about 10 percent occupied
% percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, (28282));
dilationLevel = 1;
leftDilationMultiplier = [];
rightDilationMultiplier = [];

% Call the function
[dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
    (leftDilationMultiplier), (rightDilationMultiplier), (-1));

% Check variable types
assert(isnumeric(dilatedMatrix));
assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(dilatedMatrix>=0)));
assert(all(all(leftDilationMultiplier>=0)));
assert(all(all(rightDilationMultiplier>=0)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% FAST mode comparisons in normal mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons in normal mode\n',figNum);
figure(figNum);
close(figNum);

occupancyMatrix = rand(100,100)<0.1; % about 10 percent occupied
% percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, (28282));
dilationLevel = 1;
     
Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
    ([]), ([]), ([]));
end
slow_method = toc;

% Do calculation without pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
        fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
        ([]), ([]), (-1));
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

%% FAST mode comparisons with regular vs precalculated modes
figNum = 80004;
fprintf(1,'Figure: %.0f: FAST mode comparisons with regular vs precalculated modes\n',figNum);
figure(figNum);
close(figNum);

occupancyMatrix = rand(100,80)<0.1; % about 10 percent occupied
% percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, (28282));
dilationLevel = 1;
     
Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
    ([]), ([]), ([]));
end
slow_method = toc;

% Do calculation without pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
        fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
        ([]), ([]), (-1));
end
fast_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
        fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
        (leftDilationMultiplier), (rightDilationMultiplier), (-1));
end
very_fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode','Fast+Precalc mode'});
X = reordercats(X,{'Normal mode','Fast mode','Fast+Precalc mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method very_fast_method]*1000/Niterations;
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
    expectedID = ['MapGen:gridDilateByN:' errorNames{ith_call}];
    assert(strcmp(errorID,expectedID), 'call %.0f: expected the error "%s", but it was "%s"', ith_call, expectedID, errorID);
end
end % Ends fcn_INTERNAL_checkErrors
