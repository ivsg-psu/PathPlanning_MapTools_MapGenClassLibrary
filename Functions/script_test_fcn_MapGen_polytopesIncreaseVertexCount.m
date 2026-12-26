% script_test_fcn_MapGen_polytopesIncreaseVertexCount
% Tests: fcn_MapGen_polytopesIncreaseVertexCount
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_10_21 by Steve Harnett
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
% - Added TEST cases 20001 to 20003: the outline keeps its corners, and all
%   % fields agree with the new vertices (B019)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs
%   % that are not allowed
% - Checks each case's own figure, not the current one
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST case 20007: which costs are kept. Case 20006 also refuses 0 and -1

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


%% DEMO case: basic demo, one polytope set
figNum = 10001;
titleString = sprintf('DEMO case: basic demo, one polytope set');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Load test data
polytopes = fcn_INTERNAL_loadExampleData;

resolution = 0.05;

% The call, exactly as you would type it:
%   polytopes  - the map
%   resolution - the distance between vertices along a side
%   FigNum     - the figure to plot into (omit it for no plot)
interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes,resolution/2, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(interpolatedPolytopes));
assert(isfield(interpolatedPolytopes,'vertices'));
assert(isfield(interpolatedPolytopes,'xv'));
assert(isfield(interpolatedPolytopes,'yv'));
assert(isfield(interpolatedPolytopes,'distances'));
assert(isfield(interpolatedPolytopes,'mean'));
assert(isfield(interpolatedPolytopes,'area'));
assert(isfield(interpolatedPolytopes,'max_radius'));
assert(isfield(interpolatedPolytopes,'min_radius'));
assert(isfield(interpolatedPolytopes,'mean_radius'));
assert(isfield(interpolatedPolytopes,'radii'));
assert(isfield(interpolatedPolytopes,'cost'));
assert(isfield(interpolatedPolytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(interpolatedPolytopes))); 

% Check variable values
% (can't - randomly generated!)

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

%% TEST case: the outlines stay the same, and every corner is kept (B019)
figNum = 20001;
titleString = sprintf('TEST case: the outlines stay the same, and every corner is kept');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_INTERNAL_loadExampleData;
for resolution = [0.013 0.05 10] % 10 is longer than any side: nothing to add
    interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, resolution, -1);
    for ith_poly = 1:length(polytopes)
        oldCorners = polytopes(ith_poly).vertices(1:end-1,:);
        newVertices = interpolatedPolytopes(ith_poly).vertices;
        assert(isequal(newVertices(1,:),newVertices(end,:)));
        assert(all(ismember(oldCorners,newVertices,'rows')));
        newArea = polyarea(newVertices(1:end-1,1),newVertices(1:end-1,2));
        assert(abs(newArea-polyarea(oldCorners(:,1),oldCorners(:,2)))<1e-12);

        % No gap is longer than the resolution, and no point comes twice
        gaps = sqrt(sum(diff(newVertices).^2,2));
        assert(all(gaps<=resolution*(1+1e-6)));
        assert(all(gaps>0));
        if resolution==10
            assert(isequal(newVertices,polytopes(ith_poly).vertices));
        end
    end
end

%% TEST case: points on a rectangle, listed in order (B019)
figNum = 20002;
titleString = sprintf('TEST case: points on a rectangle, listed in order');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

rectangle1 = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[0 0; 2 0; 2 1; 0 1; 0 0]), 0, -1);
result = fcn_MapGen_polytopesIncreaseVertexCount(rectangle1, 0.5, -1);
expectedVertices = [0 0; 0.5 0; 1 0; 1.5 0; 2 0; 2 0.5; 2 1; 1.5 1; 1 1; 0.5 1; 0 1; 0 0.5; 0 0];
assert(max(abs(result.vertices-expectedVertices),[],'all')<1e-12);

%% TEST case: all the fields agree with the new vertices (B019)
figNum = 20003;
titleString = sprintf('TEST case: all the fields agree with the new vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_INTERNAL_loadExampleData;
[polytopes.parent_poly_id] = deal(7);
randomStateBefore = rng;
interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.02, -1);
assert(isequal(randomStateBefore,rng)); % MATLAB's random numbers are not used
for ith_poly = 1:length(polytopes)
    result = interpolatedPolytopes(ith_poly);
    vertices = result.vertices;
    assert(isequal([result.xv' result.yv'],vertices(1:end-1,:)));
    assert(max(abs(result.distances-sqrt(sum(diff(vertices).^2,2))))<1e-12);
    assert(max(abs(result.mean-polytopes(ith_poly).mean))<1e-9);
    assert(abs(result.area-polytopes(ith_poly).area)<1e-12);
    expectedRadii = sqrt(sum((vertices(1:end-1,:)-result.mean).^2,2));
    assert(max(abs(result.radii-expectedRadii))<1e-12);
    assert(abs(result.min_radius-min(expectedRadii))<1e-12);
    assert(abs(result.max_radius-max(expectedRadii))<1e-12);
    assert(abs(result.mean_radius-mean(expectedRadii))<1e-12);

    % The cost and the parent are those of the polytope that was given
    assert(isequal(result.cost,polytopes(ith_poly).cost));
    assert(isequal(result.parent_poly_id,7));
end


%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20004;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The random numbers start the same before each call: some functions use them
rng(1);
[outByName{1:1}] = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.5, FigNum=figNum);
NdrawnByName = numel(findobj(figHandle,'Type','line'));

clf(figHandle);
rng(1);
[outByPosition{1:1}] = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.5, figNum);
NdrawnByPosition = numel(findobj(figHandle,'Type','line'));

assert(isequaln(outByPosition,outByName));
assert(isequal(NdrawnByPosition,NdrawnByName));
assert(NdrawnByName>0);

% Without a plot, and in fast mode, the results are the same too
for noPlot = {[], -1}
    rng(1);
    [outNoPlotByName{1:1}] = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.5, FigNum=noPlot{1});
    rng(1);
    [outNoPlotByPosition{1:1}] = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.5, noPlot{1});
    assert(isequaln(outNoPlotByName,outByName));
    assert(isequaln(outNoPlotByPosition,outByName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20005;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.5, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesIncreaseVertexCount:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20006;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
goodInputs = {polytopes, 0.5};

% Which input is wrong, the wrong values to try, and the end of the error ID
wrongInputs = {
    1, {[], 5, 'text', struct()}, 'badPolytopes';
    2, {[], [1 1], [1; 1], NaN, 0, -1, 'a', true, {1}, struct()}, 'badResolution'};
for ith_row = 1:size(wrongInputs,1)
    wrongValues = wrongInputs{ith_row,2};
    for ith_value = 1:numel(wrongValues)
        theseInputs = goodInputs;
        theseInputs{wrongInputs{ith_row,1}} = wrongValues{ith_value};
        errorID = '';
        try
            fcn_MapGen_polytopesIncreaseVertexCount(theseInputs{:});
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,['MapGen:polytopesIncreaseVertexCount:' wrongInputs{ith_row,3}]), ...
            'input %.0f, value %.0f: error ID "%s"', wrongInputs{ith_row,1}, ith_value, errorID);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: costs are kept, a missing one is filled in, and random numbers are not used
figNum = 20007;
titleString = sprintf('TEST case: costs are kept, a missing one is filled in, and random numbers are not used');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Two obstacles, each with its own cost
polytopes = struct('vertices',{[0 0; 4 0; 4 1; 0 1; 0 0], [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.25;  polytopes(1).parent_poly_id = 7;
polytopes(2).cost = 0.75;  polytopes(2).parent_poly_id = 9;

stateBefore = rng;
result = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.5);
assert(isequal([result.cost],[0.25 0.75]));
assert(isequal([result.parent_poly_id],[7 9]));

polytopes(1).cost = [];
result = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, 0.5);
assert(isscalar(result(1).cost) && isequal(result(2).cost,0.75));
assert(isequal(stateBefore,rng));
assert(isempty(fcn_MapGen_polytopesIncreaseVertexCount(polytopes([]), 0.5)));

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

% Load test data
polytopes = fcn_INTERNAL_loadExampleData;

resolution = 0.05;

% Call the function
interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes,resolution/2, ([]));

% Check variable types
assert(isstruct(interpolatedPolytopes));
assert(isfield(interpolatedPolytopes,'vertices'));
assert(isfield(interpolatedPolytopes,'xv'));
assert(isfield(interpolatedPolytopes,'yv'));
assert(isfield(interpolatedPolytopes,'distances'));
assert(isfield(interpolatedPolytopes,'mean'));
assert(isfield(interpolatedPolytopes,'area'));
assert(isfield(interpolatedPolytopes,'max_radius'));
assert(isfield(interpolatedPolytopes,'min_radius'));
assert(isfield(interpolatedPolytopes,'mean_radius'));
assert(isfield(interpolatedPolytopes,'radii'));
assert(isfield(interpolatedPolytopes,'cost'));
assert(isfield(interpolatedPolytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(interpolatedPolytopes))); 

% Check variable values
% (can't - randomly generated!)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Load test data
polytopes = fcn_INTERNAL_loadExampleData;

resolution = 0.05;

% Call the function
interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes,resolution/2, (-1));

% Check variable types
assert(isstruct(interpolatedPolytopes));
assert(isfield(interpolatedPolytopes,'vertices'));
assert(isfield(interpolatedPolytopes,'xv'));
assert(isfield(interpolatedPolytopes,'yv'));
assert(isfield(interpolatedPolytopes,'distances'));
assert(isfield(interpolatedPolytopes,'mean'));
assert(isfield(interpolatedPolytopes,'area'));
assert(isfield(interpolatedPolytopes,'max_radius'));
assert(isfield(interpolatedPolytopes,'min_radius'));
assert(isfield(interpolatedPolytopes,'mean_radius'));
assert(isfield(interpolatedPolytopes,'radii'));
assert(isfield(interpolatedPolytopes,'cost'));
assert(isfield(interpolatedPolytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(interpolatedPolytopes))); 

% Check variable values
% (can't - randomly generated!)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Load test data
polytopes = fcn_INTERNAL_loadExampleData;

resolution = 0.05;

Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes,resolution/2, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes,resolution/2, (-1));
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
% axis_box = [0 1 0 1];

seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [1 100];
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));

end % Ends fcn_INTERNAL_loadExampleData