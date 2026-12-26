% script_test_fcn_MapGen_gridDilateOccupancyByN
% Tests: fcn_MapGen_gridDilateOccupancyByN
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
% - Added TEST case 20009: small matrices and dilation levels from 0 to
%   % beyond their size, against distances worked out cell by cell
% - Added TEST case 20010: only zeros and ones are accepted (B048)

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
%   occupancyMatrix - the map: 1 (or true) where occupied, 0 elsewhere
%   dilationLevel   - by how many cells to grow the occupied places
%   FigNum          - the figure to plot into (omit it for no plot)
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix));
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));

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
%   occupancyMatrix - the map: 1 (or true) where occupied, 0 elsewhere
%   dilationLevel   - by how many cells to grow the occupied places
%   FigNum          - the figure to plot into (omit it for no plot)
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix));
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));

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
dilationIndexShift = [];

% Call the function
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    (dilationIndexShift), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix)); %#ok<UNRCH>
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));

percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix,-1);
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
dilationIndexShift = [];

% Call the function
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    (dilationIndexShift), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix)); %#ok<UNRCH>
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));

percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix,-1);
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
dilationIndexShift = [];

% Call the function
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    (dilationIndexShift), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix)); %#ok<UNRCH>
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));

percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix,-1);
assert(isequal(round(percentOccupied,6),0.7));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 5x5 matrix, exactly 20% occupied by row, converted to exactly 60% by 2-step dilation
% Useful for debugging the index operations, as matrix is small
figNum = 20004;
titleString = sprintf('TEST case: 5x5 matrix, exactly 20%% occupied by row, converted to exactly 60%% by 2-step dilation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = [zeros(4,5); ones(1,5)];
dilationLevel = 2;
dilationIndexShift = [];

% Call the function
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    (dilationIndexShift), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix)); %#ok<UNRCH>
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));

percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix,-1);
assert(isequal(round(percentOccupied,6),0.6));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 10x10 matrix, exactly 50% occupied by row, converted to exactly 70% by 2-step dilation, precalculated shift
figNum = 20005;
titleString = sprintf('TEST case: 10x10 matrix, exactly 50%% occupied by row, converted to exactly 70%% by 2-step dilation, precalculated shift');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = [zeros(5,10); ones(5,10)];
dilationLevel = 2;
dilationIndexShift = [];

% Call the function once
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    (dilationIndexShift), (figNum));

% Call the function again
[dilatedMatrix2, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    (dilationIndexShift), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix)); %#ok<UNRCH>
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));

percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix,-1);
assert(isequal(round(percentOccupied,6),0.7));
assert(isequal(dilatedMatrix,dilatedMatrix2));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: the older form, with the options by position, gives the same
figNum = 20006;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = rand(RandStream('mt19937ar','Seed',1),12,9)<0.1;
[byName, dilationIndexShift] = fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, 2, FigNum=figNum);
imageByName = get(findobj(figHandle,'Type','image'),'CData');
clf(figHandle);
[byPosition, shift2] = fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, 2, [], figNum);
assert(isequal(byName,byPosition));
assert(isequal(dilationIndexShift,shift2));
assert(isequal(size(imageByName),[12 9]));
assert(isequal(imageByName, get(findobj(figHandle,'Type','image'),'CData')));

% With an index shift from an earlier call, the dilation level is not used
assert(isequal(byName, fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, 7, DilationIndexShift=dilationIndexShift)));
assert(isequal(byName, fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, 7, dilationIndexShift)));

%% TEST case: an option given both ways is an error
figNum = 20007;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_checkErrors({
    @() fcn_MapGen_gridDilateOccupancyByN(eye(3),1,ones(4,9),DilationIndexShift=ones(4,9));
    @() fcn_MapGen_gridDilateOccupancyByN(eye(3),1,[],-1,FigNum=-1)}, {'bothForms'; 'bothForms'});

%% TEST case: inputs that are refused
figNum = 20008;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badMatrices = {[]; 1; [1 1 1]; [1; 1]; [0 1; 1 NaN]; [0 1; 1 -1]; ['ab';'cd']; {0 1; 1 0}; ones(3,3,2)};
badLevels   = {[]; -1; 1.5; NaN; [1 1]; 'a'; true};
badShifts   = {ones(4,8); -ones(4,9); repmat('a',4,9); cell(4,9)};
for ith_case = 1:numel(badMatrices)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateOccupancyByN(badMatrices{ith_case},1)}, {'badOccupancyMatrix'});
end
for ith_case = 1:numel(badLevels)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateOccupancyByN(eye(3),badLevels{ith_case})}, {'badDilationLevel'});
end
for ith_case = 1:numel(badShifts)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateOccupancyByN(eye(3),1,DilationIndexShift=badShifts{ith_case})}, {'badDilationIndexShift'});
end

%% TEST case: only zeros and ones, or true and false, are accepted (B048)
figNum = 20010;
titleString = sprintf('TEST case: only zeros and ones, or true and false, are accepted (B048)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for thisMatrix = {[0 2; 0 0], [0 0.5; 1 0], uint8([0 0; 7 1]), [0 Inf; 0 1]}
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateOccupancyByN(thisMatrix{1},1)}, {'badOccupancyMatrix'});
end
for thisMatrix = {[0 1; 0 0], [false true; false false], uint8([0 1; 0 0]), single([0 1; 0 0])}
    assert(isequal([1 1; 0 1], fcn_MapGen_gridDilateOccupancyByN(thisMatrix{1},1)));
end

%% TEST case: every cell within the dilation level is filled, and no other, also for large levels
figNum = 20009;
titleString = sprintf('TEST case: every cell within the dilation level is filled, and no other, also for large levels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stream = RandStream('mt19937ar','Seed',3);
for ith_test = 1:200
    nRows = randi(stream,[2 9]);
    mCols = randi(stream,[2 9]);
    dilationLevel = randi(stream,[0 11]);
    occupancyMatrix = double(rand(stream,nRows,mCols)<0.2);

    % The distance of each cell from each occupied cell
    [cols, rows] = meshgrid(1:mCols,1:nRows);
    expected = occupancyMatrix;
    [occupiedRows, occupiedCols] = find(occupancyMatrix);
    for ith_cell = 1:numel(occupiedRows)
        expected((rows-occupiedRows(ith_cell)).^2 + (cols-occupiedCols(ith_cell)).^2 <= dilationLevel^2) = 1;
    end

    [dilatedMatrix, dilationIndexShift] = fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel);
    assert(isequal(dilatedMatrix,expected), '%.0f x %.0f, level %.0f', nRows, mCols, dilationLevel);
    assert(isequal(expected, fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, 1, DilationIndexShift=dilationIndexShift)));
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
dilationIndexShift = [];


% Call the function
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    (dilationIndexShift), ([]));

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix));
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));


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
dilationIndexShift = [];

% Call the function
[dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    (dilationIndexShift), (-1));

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix));
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));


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
    [dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    ([]), ([]));
end
slow_method = toc;

% Do calculation without pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [dilatedMatrix, dilationIndexShift] = ...
        fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
        ([]), (-1));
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
    [dilatedMatrix, dilationIndexShift] = ...
    fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
    ([]), ([]));
end
slow_method = toc;

% Do calculation without pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [dilatedMatrix, dilationIndexShift] = ...
        fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
        ([]), (-1));
end
fast_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [dilatedMatrix, dilationIndexShift] = ...
        fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
        (dilationIndexShift), (-1));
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

%% BUG case: small 5x5 matrix, walking through pixels
% Useful for debugging the index operations, as matrix is small
figNum = 90001;
titleString = sprintf('BUG case: small 5x5 matrix, walking through pixels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

for ith_row = 1:6
    for jth_col = 1:6
        occupancyMatrix = zeros(6,6);
        occupancyMatrix(ith_row,jth_col) = 1;

        dilationLevel = 4;
        dilationIndexShift = [];

        % Call the function
        % figure(figNum); clf;

        [dilatedMatrix, dilationIndexShift] = ...
            fcn_MapGen_gridDilateOccupancyByN(occupancyMatrix, dilationLevel, ...
            (dilationIndexShift), (figNum));
        sgtitle(figHandle, sprintf('Row: %.0d, Col: %.0d',ith_row, jth_col));
        pause(0.1);
    end
end

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
if islogical(occupancyMatrix)
    assert(islogical(dilatedMatrix)); 
else
    assert(isnumeric(dilatedMatrix));
end
assert(isnumeric(dilationIndexShift));

% Check variable sizes
nRows = size(occupancyMatrix,1);
mCols = size(occupancyMatrix,2);
assert(isequal(size(dilatedMatrix),[nRows mCols]));
assert(isequal(size(dilationIndexShift,2),nRows*mCols));

% Check variable values
assert(all(all(dilatedMatrix>=occupancyMatrix)));
assert(all(all(dilationIndexShift>=0)));

percentOccupied = fcn_MapGen_gridDilateOccupancyStats(dilatedMatrix,-1);
% assert(isequal(round(percentOccupied,6),0.7));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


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
    expectedID = ['MapGen:gridDilateOccupancyByN:' errorNames{ith_call}];
    assert(strcmp(errorID,expectedID), 'call %.0f: expected the error "%s", but it was "%s"', ith_call, expectedID, errorID);
end
end % Ends fcn_INTERNAL_checkErrors
