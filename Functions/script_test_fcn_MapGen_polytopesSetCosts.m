% script_test_fcn_MapGen_polytopesSetCosts
% Tests function: fcn_MapGen_polytopesSetCosts
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2025_04_28
% - first written by S. Harnett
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
% - Added TEST cases: the older form, both forms at once, and inputs
%   % that are not allowed
% - Checks each case's own figure, not the current one
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST case 20004: the figure shows the polytopes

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
titleString = sprintf('DEMO case: basic demo');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_loadExampleData;
desiredCost = 0.1;

% The call, exactly as you would type it:
%   polytopes   - the map
%   desiredCost - the new cost, the same for every polytope
%   FigNum      - the figure to plot into (omit it for no plot)
polytopesWithNewCost = fcn_MapGen_polytopesSetCosts(polytopes, desiredCost, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopesWithNewCost));
assert(isfield(polytopesWithNewCost,'vertices'));
assert(isfield(polytopesWithNewCost,'xv'));
assert(isfield(polytopesWithNewCost,'yv'));
assert(isfield(polytopesWithNewCost,'distances'));
assert(isfield(polytopesWithNewCost,'mean'));
assert(isfield(polytopesWithNewCost,'area'));
assert(isfield(polytopesWithNewCost,'max_radius'));
assert(isfield(polytopesWithNewCost,'min_radius'));
assert(isfield(polytopesWithNewCost,'mean_radius'));
assert(isfield(polytopesWithNewCost,'radii'));
assert(isfield(polytopesWithNewCost,'cost'));
assert(isfield(polytopesWithNewCost,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(polytopesWithNewCost))); 

% Check variable values
new_costs = [polytopesWithNewCost.cost];
assert(isequal(new_costs , desiredCost*ones(1,length(polytopes))));

% Make sure the figure is there. (This function only clears it.)
assert(isgraphics(figHandle,'figure'));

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
figNum = 20001;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The random numbers start the same before each call: some functions use them
rng(1);
[outByName{1:1}] = fcn_MapGen_polytopesSetCosts(polytopes, 0.7, FigNum=figNum);
NdrawnByName = numel(findobj(figHandle,'Type','line'));

clf(figHandle);
rng(1);
[outByPosition{1:1}] = fcn_MapGen_polytopesSetCosts(polytopes, 0.7, figNum);
NdrawnByPosition = numel(findobj(figHandle,'Type','line'));

assert(isequaln(outByPosition,outByName));
assert(isequal(NdrawnByPosition,NdrawnByName));
assert(NdrawnByName>0);

% Without a plot, and in fast mode, the results are the same too
for noPlot = {[], -1}
    rng(1);
    [outNoPlotByName{1:1}] = fcn_MapGen_polytopesSetCosts(polytopes, 0.7, FigNum=noPlot{1});
    rng(1);
    [outNoPlotByPosition{1:1}] = fcn_MapGen_polytopesSetCosts(polytopes, 0.7, noPlot{1});
    assert(isequaln(outNoPlotByName,outByName));
    assert(isequaln(outNoPlotByPosition,outByName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopesSetCosts(polytopes, 0.7, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesSetCosts:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20003;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
goodInputs = {polytopes, 0.7};

% Which input is wrong, the wrong values to try, and the end of the error ID
wrongInputs = {
    1, {[], 5, 'text', struct()}, 'badPolytopes';
    2, {[], [1 1], [1; 1], NaN, -1, 'a', true, {1}, struct()}, 'badDesiredCost'};
for ith_row = 1:size(wrongInputs,1)
    wrongValues = wrongInputs{ith_row,2};
    for ith_value = 1:numel(wrongValues)
        theseInputs = goodInputs;
        theseInputs{wrongInputs{ith_row,1}} = wrongValues{ith_value};
        errorID = '';
        try
            fcn_MapGen_polytopesSetCosts(theseInputs{:});
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,['MapGen:polytopesSetCosts:' wrongInputs{ith_row,3}]), ...
            'input %.0f, value %.0f: error ID "%s"', wrongInputs{ith_row,1}, ith_value, errorID);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: the figure shows the polytopes, also for a cost above 1
figNum = 20004;
titleString = sprintf('TEST case: the figure shows the polytopes, also for a cost above 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = figure(figNum); clf(figHandle);
% Two obstacles, each with its own cost
polytopes = struct('vertices',{[0 0; 4 0; 4 1; 0 1; 0 0], [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.25;  polytopes(1).parent_poly_id = 7;
polytopes(2).cost = 0.75;  polytopes(2).parent_poly_id = 9;

result = fcn_MapGen_polytopesSetCosts(polytopes, 3, FigNum=figNum);
assert(isequal([result.cost],[3 3]));
assert(~isempty(findall(figHandle,'Type','line')));
assert(isequal(numel(findall(figHandle,'Type','patch')),2)); % one shaded area each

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

polytopes = fcn_INTERNAL_loadExampleData;
desiredCost = 0.1;

% Call the function
polytopesWithNewCost = fcn_MapGen_polytopesSetCosts(polytopes, desiredCost, ([]));

% Check variable types
assert(isstruct(polytopesWithNewCost));
assert(isfield(polytopesWithNewCost,'vertices'));
assert(isfield(polytopesWithNewCost,'xv'));
assert(isfield(polytopesWithNewCost,'yv'));
assert(isfield(polytopesWithNewCost,'distances'));
assert(isfield(polytopesWithNewCost,'mean'));
assert(isfield(polytopesWithNewCost,'area'));
assert(isfield(polytopesWithNewCost,'max_radius'));
assert(isfield(polytopesWithNewCost,'min_radius'));
assert(isfield(polytopesWithNewCost,'mean_radius'));
assert(isfield(polytopesWithNewCost,'radii'));
assert(isfield(polytopesWithNewCost,'cost'));
assert(isfield(polytopesWithNewCost,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(polytopesWithNewCost))); 

% Check variable values
new_costs = [polytopesWithNewCost.cost];
assert(isequal(new_costs , desiredCost*ones(1,length(polytopes))));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

polytopes = fcn_INTERNAL_loadExampleData;
desiredCost = 0.1;

% Call the function
polytopesWithNewCost = fcn_MapGen_polytopesSetCosts(polytopes, desiredCost, (-1));

% Check variable types
assert(isstruct(polytopesWithNewCost));
assert(isfield(polytopesWithNewCost,'vertices'));
assert(isfield(polytopesWithNewCost,'xv'));
assert(isfield(polytopesWithNewCost,'yv'));
assert(isfield(polytopesWithNewCost,'distances'));
assert(isfield(polytopesWithNewCost,'mean'));
assert(isfield(polytopesWithNewCost,'area'));
assert(isfield(polytopesWithNewCost,'max_radius'));
assert(isfield(polytopesWithNewCost,'min_radius'));
assert(isfield(polytopesWithNewCost,'mean_radius'));
assert(isfield(polytopesWithNewCost,'radii'));
assert(isfield(polytopesWithNewCost,'cost'));
assert(isfield(polytopesWithNewCost,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(polytopesWithNewCost))); 

% Check variable values
new_costs = [polytopesWithNewCost.cost];
assert(isequal(new_costs , desiredCost*ones(1,length(polytopes))));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

polytopes = fcn_INTERNAL_loadExampleData;
desiredCost = 0.1;

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopesWithNewCost = fcn_MapGen_polytopesSetCosts(polytopes, desiredCost, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    polytopesWithNewCost = fcn_MapGen_polytopesSetCosts(polytopes, desiredCost, (-1));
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


%% fcn_INTERNAL_loadExampleData
function polytopes = fcn_INTERNAL_loadExampleData

seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [1 20];
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));

boundingBox = [0,0, 1,1];
polytopes = fcn_MapGen_polytopesDeleteByAABB(polytopes, boundingBox, -1);

end % Ends fcn_INTERNAL_loadExampleData