% script_test_fcn_MapGen_gridDilateOccupancyStats
% Tests: fcn_MapGen_gridDilateOccupancyStats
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
% - TEST case 20003 checks that the plot shows the pixels that are counted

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

%% DEMO case: random 100x100 matrix
figNum = 10001;
titleString = sprintf('DEMO case: random 100x100 matrix');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = rand(100,100)*2;
     
% The call, exactly as you would type it:
%   occupancyMatrix - the map: 1 or larger where occupied
%   FigNum          - the figure to plot into (omit it for no plot)
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(percentOccupied));

% Check variable sizes
assert(isequal(size(percentOccupied),[1 1]));

% Check variable values
assert(percentOccupied>=0 && percentOccupied<=1);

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

%% TEST case: 10x10 matrix, exactly 50% occupied
figNum = 20001;
titleString = sprintf('TEST case: 10x10 matrix, exactly 50%% occupied');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = [zeros(10,5) ones(10,5)];

% Call the function
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix,(figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(percentOccupied));

% Check variable sizes
assert(isequal(size(percentOccupied),[1 1]));

% Check variable values
assert(isequal(round(percentOccupied,6),0.5));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 10x20 matrix, exactly 10% occupied
figNum = 20002;
titleString = sprintf('TEST case: 10x20 matrix, exactly 10%% occupied');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = [zeros(10,18) ones(10,2)];

% Call the function
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix,(figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(percentOccupied));

% Check variable sizes
assert(isequal(size(percentOccupied),[1 1]));

% Check variable values
assert(isequal(round(percentOccupied,6),0.1));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20003;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = rand(RandStream('mt19937ar','Seed',1),12,9)*2;
byName = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, FigNum=figNum);
imageByName = get(findobj(figHandle,'Type','image'),'CData');
clf(figHandle);
byPosition = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, figNum);
assert(isequal(byName,byPosition));
assert(isequal(byName,sum(occupancyMatrix(:)>=1)/108));
assert(isequal(size(imageByName),[12 9]));
assert(isequal(imageByName==2, occupancyMatrix>=1)); % black where counted as occupied
assert(isequal(imageByName, get(findobj(figHandle,'Type','image'),'CData')));

% A matrix of true and false works too
assert(isequal(0.25, fcn_MapGen_gridDilateOccupancyStats([true false; false false])));

%% TEST case: the figure number given both ways is an error
figNum = 20004;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateOccupancyStats(eye(3),-1,FigNum=-1)}, {'bothForms'});

%% TEST case: inputs that are refused
figNum = 20005;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badMatrices = {[]; 1; [1 1 1]; [1; 1]; [0 1; 1 NaN]; [0 1; 1 -1]; ['ab';'cd']; {0 1; 1 0}; ones(3,3,2)};
for ith_case = 1:numel(badMatrices)
    fcn_INTERNAL_checkErrors({@() fcn_MapGen_gridDilateOccupancyStats(badMatrices{ith_case})}, {'badOccupancyMatrix'});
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

occupancyMatrix = rand(100,100)*2;
     
% Call the function
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix,([]));

% Check variable types
assert(isnumeric(percentOccupied));

% Check variable sizes
assert(isequal(size(percentOccupied),[1 1]));

% Check variable values
assert(percentOccupied>=0 && percentOccupied<=1);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

occupancyMatrix = rand(100,100)*2;
     
% Call the function
percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix,(-1));

% Check variable types
assert(isnumeric(percentOccupied));

% Check variable sizes
assert(isequal(size(percentOccupied),[1 1]));

% Check variable values
assert(percentOccupied>=0 && percentOccupied<=1);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

occupancyMatrix = rand(100,100)*2;
     
Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix,([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix,(-1));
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
    expectedID = ['MapGen:gridDilateOccupancyStats:' errorNames{ith_call}];
    assert(strcmp(errorID,expectedID), 'call %.0f: expected the error "%s", but it was "%s"', ith_call, expectedID, errorID);
end
end % Ends fcn_INTERNAL_checkErrors
