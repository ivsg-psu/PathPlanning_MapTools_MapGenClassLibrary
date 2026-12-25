% script_test_fcn_MapGen_gridDilateDerivativeByN
% Tests: fcn_MapGen_gridDilateDerivativeByN
%
% IVSG template: test script v1.2 (2026-12-12)

%
% REVISION HISTORY:
%
% 2025_07_21 by Sean Brennan
% -- first write of function
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- renamed, with the function it tests (W009)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The DEMO cases show the new form of the call, with options by name
% - Added TEST cases: the older form gives the same, both forms at once are
%   % an error, and which inputs are refused
% - Each plotting case checks its own figure, not gcf
% - Added TEST case 20008: the multipliers can be given back (B022)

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


% Produce a smooth, random map
[~, inputMatrix]  = fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'dilationLevel',60,.... % [1x1] strictly positive int
    'figNum',-1);

derivativeOrder = 1;

% The call, exactly as you would type it:
%   inputMatrix     - the map, any numbers of 0 or larger
%   derivativeOrder - 1 for the first derivative, 2 for the second, ...
%   FigNum          - the figure to plot into (omit it for no plot)
[rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(rowDerivative));
assert(isnumeric(colDerivative));

assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(inputMatrix,1);
mCols = size(inputMatrix,2);
assert(isequal(size(rowDerivative), [nRows mCols]));
assert(isequal(size(colDerivative), [nRows mCols]));

assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
% assert(all(all(rowDerivative==2)));
% assert(all(all(colDerivative==0)));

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

%% TEST case: 10x10 matrix, derivate in cols exactly 1
figNum = 20001;
titleString = sprintf('TEST case: 10x10 matrix, derivate in cols exactly 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);


inputMatrix = repmat((1:10),10,1);

derivativeOrder = 1;

% Call the function
[rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
    ([]), ([]), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(rowDerivative));
assert(isnumeric(colDerivative));

assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(inputMatrix,1);
mCols = size(inputMatrix,2);
assert(isequal(size(rowDerivative), [nRows mCols]));
assert(isequal(size(colDerivative), [nRows mCols]));

assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(rowDerivative==0)));
assert(all(all(colDerivative==1)));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 10x10 matrix, derivate in cols exactly 2
figNum = 20002;
titleString = sprintf('TEST case: 10x10 matrix, derivate in cols exactly 2');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);


inputMatrix = repmat((2:2:20),10,1);

derivativeOrder = 1;

% Call the function
[rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
    ([]), ([]), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(rowDerivative));
assert(isnumeric(colDerivative));

assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(inputMatrix,1);
mCols = size(inputMatrix,2);
assert(isequal(size(rowDerivative), [nRows mCols]));
assert(isequal(size(colDerivative), [nRows mCols]));

assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(rowDerivative==0)));
assert(all(all(colDerivative==2)));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 10x10 matrix, derivate in rows exactly 1
figNum = 20003;
titleString = sprintf('TEST case: 10x10 matrix, derivate in rows exactly 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);


inputMatrix = repmat((1:10)',1,10);

derivativeOrder = 1;

% Call the function
[rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
    ([]), ([]), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(rowDerivative));
assert(isnumeric(colDerivative));

assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(inputMatrix,1);
mCols = size(inputMatrix,2);
assert(isequal(size(rowDerivative), [nRows mCols]));
assert(isequal(size(colDerivative), [nRows mCols]));

assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(rowDerivative==1)));
assert(all(all(colDerivative==0)));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 10x10 matrix, derivate in rows exactly 2
figNum = 20004;
titleString = sprintf('TEST case: 10x10 matrix, derivate in rows exactly 2');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);


inputMatrix = repmat((2:2:20)',1,10);

derivativeOrder = 1;

% Call the function
[rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
    ([]), ([]), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none','FontSize',12)

% Check variable types
assert(isnumeric(rowDerivative));
assert(isnumeric(colDerivative));

assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(inputMatrix,1);
mCols = size(inputMatrix,2);
assert(isequal(size(rowDerivative), [nRows mCols]));
assert(isequal(size(colDerivative), [nRows mCols]));

assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
assert(all(all(rowDerivative==2)));
assert(all(all(colDerivative==0)));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: the older form, with the options by position, gives the same
figNum = 20005;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

inputMatrix = rand(RandStream('mt19937ar','Seed',1),12,9);
resultsByName = cell(1,4);
[resultsByName{:}] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, 2, FigNum=figNum);
NimagesByName = numel(findobj(figHandle,'Type','image'));
clf(figHandle);
resultsByPosition = cell(1,4);
[resultsByPosition{:}] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, 2, [], [], figNum);
assert(isequal(resultsByName,resultsByPosition));
assert(isequal(NimagesByName,3)); % the input, and its two derivatives
assert(isequal(NimagesByName, numel(findobj(figHandle,'Type','image'))));

% With multipliers from an earlier call, the order is not used. (In fast
% mode, since these multipliers have numbers below 0, which the input check
% refuses)
leftDilationMultiplier = resultsByName{3};
rightDilationMultiplier = resultsByName{4};
[rowDerivative, colDerivative] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, 7, ...
    LeftDilationMultiplier=leftDilationMultiplier, RightDilationMultiplier=rightDilationMultiplier, FigNum=-1);
assert(isequal(resultsByName(1:2),{rowDerivative, colDerivative}));
[rowDerivative, colDerivative] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, 7, leftDilationMultiplier, rightDilationMultiplier, -1);
assert(isequal(resultsByName(1:2),{rowDerivative, colDerivative}));

%% TEST case: an option given both ways is an error
figNum = 20006;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_checkErrors({
    @() fcn_MapGen_gridDilateDerivativeByN(eye(3),1,eye(3),eye(3),LeftDilationMultiplier=eye(3));
    @() fcn_MapGen_gridDilateDerivativeByN(eye(3),1,eye(3),eye(3),RightDilationMultiplier=eye(3));
    @() fcn_MapGen_gridDilateDerivativeByN(eye(3),1,[],[],-1,FigNum=-1)}, repmat({'bothForms'},3,1));

%% TEST case: inputs that are refused
figNum = 20007;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badMatrices = {[]; 1; [1 1 1]; [1; 1]; [0 1; 1 NaN]; [0 1; 1 -1]; ['ab';'cd']; {0 1; 1 0}; ones(3,3,2)};
badOrders   = {[]; -1; 1.5; NaN; [1 1]; 'a'; true};
for ith_case = 1:numel(badMatrices)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateDerivativeByN(badMatrices{ith_case},1)}, {'badInputMatrix'});
end
for ith_case = 1:numel(badOrders)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateDerivativeByN(eye(3),badOrders{ith_case})}, {'badDerivativeOrder'});
end
badCalls = {
    @() fcn_MapGen_gridDilateDerivativeByN(eye(3),1,LeftDilationMultiplier=eye(3)),    'badRightDilationMultiplier';
    @() fcn_MapGen_gridDilateDerivativeByN(eye(3),1,[],eye(3)),                        'badLeftDilationMultiplier';
    @() fcn_MapGen_gridDilateDerivativeByN(eye(3),1,eye(4),eye(3)),                    'badLeftDilationMultiplier';
    @() fcn_MapGen_gridDilateDerivativeByN(eye(3),1,eye(3),eye(4)),                    'badRightDilationMultiplier'};
fcn_INTERNAL_checkErrors(badCalls(:,1), badCalls(:,2));

%% TEST case: the multipliers can be given back, though they hold negative numbers (B022)
figNum = 20008;
titleString = sprintf('TEST case: the multipliers can be given back, though they hold negative numbers (B022)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

inputMatrix = [1 2 4; 3 6 9; 5 7 9];

% By hand: each row is the next row minus this one, and each column the next
% column minus this one. The last one repeats the one before
expectedRow = [2 4 5; 2 1 0; 2 1 0];
expectedCol = [1 2 2; 3 3 3; 2 2 2];

[rowDerivative, colDerivative, leftMultiplier, rightMultiplier] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, 1);
assert(isequal(rowDerivative,expectedRow) && isequal(colDerivative,expectedCol));
assert(any(leftMultiplier<0,'all') && any(rightMultiplier<0,'all'));

% Given back by name, by position, and in fast mode
[rowDerivative, colDerivative] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, 1, LeftDilationMultiplier=leftMultiplier, RightDilationMultiplier=rightMultiplier);
assert(isequal(rowDerivative,expectedRow) && isequal(colDerivative,expectedCol));
[rowDerivative, colDerivative] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, 1, leftMultiplier, rightMultiplier);
assert(isequal(rowDerivative,expectedRow) && isequal(colDerivative,expectedCol));
[rowDerivative, colDerivative] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, 1, leftMultiplier, rightMultiplier, -1);
assert(isequal(rowDerivative,expectedRow) && isequal(colDerivative,expectedCol));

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

% Produce a smooth, random map
[~, inputMatrix]  = fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'dilationLevel',60,.... % [1x1] strictly positive int
    'figNum',-1);

derivativeOrder = 1;

% Call the function
[rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
    ([]), ([]), ([]));

% Check variable types
assert(isnumeric(rowDerivative));
assert(isnumeric(colDerivative));

assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(inputMatrix,1);
mCols = size(inputMatrix,2);
assert(isequal(size(rowDerivative), [nRows mCols]));
assert(isequal(size(colDerivative), [nRows mCols]));

assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
% assert(all(all(rowDerivative==2)));
% assert(all(all(colDerivative==0)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Produce a smooth, random map
[~, inputMatrix]  = fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'dilationLevel',60,.... % [1x1] strictly positive int
    'figNum',-1);

derivativeOrder = 1;

% Call the function
[rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
    ([]), ([]), (-1));

% Check variable types
assert(isnumeric(rowDerivative));
assert(isnumeric(colDerivative));

assert(isnumeric(leftDilationMultiplier));
assert(isnumeric(leftDilationMultiplier));

% Check variable sizes
nRows = size(inputMatrix,1);
mCols = size(inputMatrix,2);
assert(isequal(size(rowDerivative), [nRows mCols]));
assert(isequal(size(colDerivative), [nRows mCols]));

assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
assert(isequal(size(rightDilationMultiplier),[mCols mCols]));

% Check variable values
% assert(all(all(rowDerivative==2)));
% assert(all(all(colDerivative==0)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% FAST mode comparisons in normal mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons in normal mode\n',figNum);
figure(figNum);
close(figNum);

% Produce a smooth, random map
[~, inputMatrix]  = fcn_MapGen_gridGenerateRandomOccupancyMap(...
    'dilationLevel',60,.... % [1x1] strictly positive int
    'figNum',-1);

derivativeOrder = 1;
     
Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
        fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
        ([]), ([]), ([]));
end
slow_method = toc;

% Do calculation without pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
        fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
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
    expectedID = ['MapGen:gridDilateDerivativeByN:' errorNames{ith_call}];
    assert(strcmp(errorID,expectedID), 'call %.0f: expected the error "%s", but it was "%s"', ith_call, expectedID, errorID);
end
end % Ends fcn_INTERNAL_checkErrors
