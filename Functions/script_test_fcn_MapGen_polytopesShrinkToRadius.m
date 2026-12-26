% script_test_fcn_MapGen_polytopesShrinkToRadius
% Tests function: fcn_MapGen_polytopesShrinkToRadius
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_06_09 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan using
%    % script_test_fcn_MapGen_polytopesDeleteByAABB as a template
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
% - Added TEST cases 20004 and 20005: values that ran forever (B027)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20006 and 20007: costs are kept (B040), and arrays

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

%% DEMO case: uniform shrinking
figNum = 10001;
titleString = sprintf('DEMO case: uniform shrinking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Set up variables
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


% Fill in test data
bounding_box = [0,0, 1,1];
polytopesToTrim = fcn_MapGen_polytopesDeleteByAABB(polytopes,bounding_box,-1);

% Fill in settings
desiredRadius = 0.05; 
sigmaRadius = 0; 
minRadius = 0.001;

% The call, exactly as you would type it:
%   polytopesToTrim - the polytopes to shrink
%   desiredRadius   - the average maximum radius wanted
%   sigmaRadius     - the standard deviation of the radii
%   minRadius       - the smallest radius allowed
%   FigNum          - the figure to plot into (omit it for no plot)
[shrunkPolytopes, muFinal, sigmaFinal] =...
    fcn_MapGen_polytopesShrinkToRadius(...
    polytopesToTrim ,desiredRadius,sigmaRadius,minRadius, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytopes));
assert(isfield(shrunkPolytopes,'vertices'));
assert(isfield(shrunkPolytopes,'xv'));
assert(isfield(shrunkPolytopes,'yv'));
assert(isfield(shrunkPolytopes,'distances'));
assert(isfield(shrunkPolytopes,'mean'));
assert(isfield(shrunkPolytopes,'area'));
assert(isfield(shrunkPolytopes,'max_radius'));
assert(isfield(shrunkPolytopes,'min_radius'));
assert(isfield(shrunkPolytopes,'mean_radius'));
assert(isfield(shrunkPolytopes,'radii'));
assert(isfield(shrunkPolytopes,'cost'));
assert(isfield(shrunkPolytopes,'parent_poly_id'));
assert(isnumeric(muFinal));
assert(isnumeric(sigmaFinal));

% Check variable sizes
assert(isequal(length(polytopes),length(shrunkPolytopes))); 
assert(isequal(size(muFinal),[1 1]));
assert(isequal(size(sigmaFinal),[1 1]));

% Check variable values
field_stats = fcn_MapGen_statsPolytopes(shrunkPolytopes, -1);
assert(isequal(round(field_stats.average_max_radius,4),round(desiredRadius,4)));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: non-uniform shrinking using sigma option
figNum = 10002;
titleString = sprintf('DEMO case: non-uniform shrinking using sigma option');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Set up variables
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

% Fill in test data
bounding_box = [0,0, 1,1];
polytopesToTrim = fcn_MapGen_polytopesDeleteByAABB(polytopes,bounding_box,-1);

% Fill in settings
desiredRadius = 0.05; 
sigmaRadius = 0.01; 
minRadius = 0.001;

% The call, exactly as you would type it:
%   polytopesToTrim - the polytopes to shrink
%   desiredRadius   - the average maximum radius wanted
%   sigmaRadius     - the standard deviation of the radii
%   minRadius       - the smallest radius allowed
%   FigNum          - the figure to plot into (omit it for no plot)
[shrunkPolytopes, muFinal, sigmaFinal] =...
    fcn_MapGen_polytopesShrinkToRadius(...
    polytopesToTrim ,desiredRadius,sigmaRadius,minRadius, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytopes));
assert(isfield(shrunkPolytopes,'vertices'));
assert(isfield(shrunkPolytopes,'xv'));
assert(isfield(shrunkPolytopes,'yv'));
assert(isfield(shrunkPolytopes,'distances'));
assert(isfield(shrunkPolytopes,'mean'));
assert(isfield(shrunkPolytopes,'area'));
assert(isfield(shrunkPolytopes,'max_radius'));
assert(isfield(shrunkPolytopes,'min_radius'));
assert(isfield(shrunkPolytopes,'mean_radius'));
assert(isfield(shrunkPolytopes,'radii'));
assert(isfield(shrunkPolytopes,'cost'));
assert(isfield(shrunkPolytopes,'parent_poly_id'));
assert(isnumeric(muFinal));
assert(isnumeric(sigmaFinal));

% Check variable sizes
assert(isequal(length(polytopes),length(shrunkPolytopes))); 
assert(isequal(size(muFinal),[1 1]));
assert(isequal(size(sigmaFinal),[1 1]));

% Check variable values
% field_stats = fcn_MapGen_statsPolytopes(shrunkPolytopes, -1);
% assert(isequal(round(field_stats.average_max_radius,4),round(desiredRadius,4)));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));


%% DEMO case: warning thrown because of truncation
% This happens, for example, where there is a large standard deviation with small radius
figNum = 10003;
titleString = sprintf('DEMO case: warning thrown because of truncation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Set up variables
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

% Fill in test data
bounding_box = [0,0, 1,1];
polytopesToTrim = fcn_MapGen_polytopesDeleteByAABB(polytopes,bounding_box,-1);

% Fill in settings
desiredRadius = 0.001; 
sigmaRadius = 0.01; 
minRadius = 0.0001;

% The call, exactly as you would type it:
%   polytopesToTrim - the polytopes to shrink
%   desiredRadius   - the average maximum radius wanted
%   sigmaRadius     - the standard deviation of the radii
%   minRadius       - the smallest radius allowed
%   FigNum          - the figure to plot into (omit it for no plot)
[shrunkPolytopes, muFinal, sigmaFinal] =...
    fcn_MapGen_polytopesShrinkToRadius(...
    polytopesToTrim ,desiredRadius,sigmaRadius,minRadius, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytopes));
assert(isfield(shrunkPolytopes,'vertices'));
assert(isfield(shrunkPolytopes,'xv'));
assert(isfield(shrunkPolytopes,'yv'));
assert(isfield(shrunkPolytopes,'distances'));
assert(isfield(shrunkPolytopes,'mean'));
assert(isfield(shrunkPolytopes,'area'));
assert(isfield(shrunkPolytopes,'max_radius'));
assert(isfield(shrunkPolytopes,'min_radius'));
assert(isfield(shrunkPolytopes,'mean_radius'));
assert(isfield(shrunkPolytopes,'radii'));
assert(isfield(shrunkPolytopes,'cost'));
assert(isfield(shrunkPolytopes,'parent_poly_id'));
assert(isnumeric(muFinal));
assert(isnumeric(sigmaFinal));

% Check variable sizes
assert(isequal(length(polytopes),length(shrunkPolytopes))); 
assert(isequal(size(muFinal),[1 1]));
assert(isequal(size(sigmaFinal),[1 1]));

% Check variable values
% field_stats = fcn_MapGen_statsPolytopes(shrunkPolytopes, -1);
% assert(isequal(round(field_stats.average_max_radius,4),round(desiredRadius,4)));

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
[outByName{1:3}] = fcn_MapGen_polytopesShrinkToRadius(polytopes, 1, 0.1, 0.01, FigNum=figNum);
NdrawnByName = numel(findobj(figHandle,'Type','line'));

clf(figHandle);
rng(1);
[outByPosition{1:3}] = fcn_MapGen_polytopesShrinkToRadius(polytopes, 1, 0.1, 0.01, figNum);
NdrawnByPosition = numel(findobj(figHandle,'Type','line'));

assert(isequaln(outByPosition,outByName));
assert(isequal(NdrawnByPosition,NdrawnByName));
assert(NdrawnByName>0);

% Without a plot, and in fast mode, the results are the same too
for noPlot = {[], -1}
    rng(1);
    [outNoPlotByName{1:3}] = fcn_MapGen_polytopesShrinkToRadius(polytopes, 1, 0.1, 0.01, FigNum=noPlot{1});
    rng(1);
    [outNoPlotByPosition{1:3}] = fcn_MapGen_polytopesShrinkToRadius(polytopes, 1, 0.1, 0.01, noPlot{1});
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
        fcn_MapGen_polytopesShrinkToRadius(polytopes, 1, 0.1, 0.01, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesShrinkToRadius:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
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
goodInputs = {polytopes, 1, 0.1, 0.01};

% Which input is wrong, the wrong values to try, and the end of the error ID
wrongInputs = {
    1, {[], 5, 'text', struct()}, 'badPolytopes';
    2, {[], [1 1], [1; 1], NaN, -1, 'a', true, {1}, struct()}, 'badDesiredRadius';
    3, {[], [1 1], [1; 1], NaN, 'a', true, {1}, struct()}, 'badSigmaRadius';
    4, {[], [1 1], [1; 1], NaN, -1, 'a', true, {1}, struct()}, 'badMinRadius'};
for ith_row = 1:size(wrongInputs,1)
    wrongValues = wrongInputs{ith_row,2};
    for ith_value = 1:numel(wrongValues)
        theseInputs = goodInputs;
        theseInputs{wrongInputs{ith_row,1}} = wrongValues{ith_value};
        errorID = '';
        try
            fcn_MapGen_polytopesShrinkToRadius(theseInputs{:});
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,['MapGen:polytopesShrinkToRadius:' wrongInputs{ith_row,3}]), ...
            'input %.0f, value %.0f: error ID "%s"', wrongInputs{ith_row,1}, ith_value, errorID);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: a radius that cannot be reached is an error, not an endless loop (B027)
figNum = 20004;
titleString = sprintf('TEST case: a radius that cannot be reached is an error, not an endless loop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% No radius may be below 1.5, so their average cannot be 1. Before the fix,
% this call never ended.
for thisFigNum = {[], -1}
    errorID = '';
    try
        fcn_MapGen_polytopesShrinkToRadius(polytopes, 1, 0.1, 1.5, FigNum=thisFigNum{1});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesShrinkToRadius:radiusNotReachable'), 'error ID "%s"', errorID);
end

% The smallest radius allowed may be the desired one: all radii are then 1
[~, muFinal] = fcn_MapGen_polytopesShrinkToRadius(polytopes, 1, 0.1, 1, FigNum=-1);
assert(abs(muFinal-1)<1e-6);

%% TEST case: numbers of class single, and very large radii, end too (B027)
figNum = 20005;
titleString = sprintf('TEST case: numbers of class single, and very large radii, end too');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 50], [0 0 1 1], [1 1], -1);

% Class single: before the fix, every one of these seeds ran forever
for seed = 1:5
    rng(seed);
    [~, muFinal] = fcn_MapGen_polytopesShrinkToRadius(polytopes, 0.05, single(0.01), 0.001, FigNum=-1);
    assert(abs(muFinal-0.05)<1e-5);
end

% A map ten million times larger: before the fix, seed 3 ran forever
mapScale = 1e7;
for ith_poly = 1:numel(polytopes)
    polytopes(ith_poly).vertices = polytopes(ith_poly).vertices*mapScale;
end
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
rng(3);
[~, muFinal] = fcn_MapGen_polytopesShrinkToRadius(polytopes, 0.05*mapScale, 0.01*mapScale, 0.001*mapScale, FigNum=-1);
assert(abs(muFinal/mapScale-0.05)<1e-5);

%% TEST case: the obstacles keep their cost (B040)
figNum = 20006;
titleString = sprintf('TEST case: the obstacles keep their cost (B040)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Two obstacles, each with its own cost
polytopes = struct('vertices',{[0 0; 4 0; 4 1; 0 1; 0 0], [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.25;  polytopes(1).parent_poly_id = 7;
polytopes(2).cost = 0.75;  polytopes(2).parent_poly_id = 9;

% With a spread, the obstacles are shrunk in another order than they are listed
for seed = 1:10
    rng(seed); [result, mu] = fcn_MapGen_polytopesShrinkToRadius(polytopes, 0.8, 0.2, 0.01);
    assert(isequal([result.cost],[0.25 0.75]));
    assert(isequal([result.parent_poly_id],[7 9]));
    assert(abs(mu-0.8)<1e-6);
end

%% TEST case: column arrays, polytopes without some of the fields, and stored map 8
figNum = 20007;
titleString = sprintf('TEST case: column arrays, polytopes without some of the fields, and stored map 8');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Two obstacles, each with its own cost
polytopes = struct('vertices',{[0 0; 4 0; 4 1; 0 1; 0 0], [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.25;  polytopes(1).parent_poly_id = 7;
polytopes(2).cost = 0.75;  polytopes(2).parent_poly_id = 9;
leanPolytopes = rmfield(polytopes,{'radii','mean_radius','min_radius','parent_poly_id'});

rng(1); expected = fcn_MapGen_polytopesShrinkToRadius(polytopes, 0.8, 0.2, 0.01);
rng(1); result = fcn_MapGen_polytopesShrinkToRadius(polytopes', 0.8, 0.2, 0.01);
assert(isequal(result,expected'));
rng(1); result = fcn_MapGen_polytopesShrinkToRadius(leanPolytopes, 0.8, 0.2, 0.01);
assert(isequal([result.area],[expected.area]) && isequal([result.cost],[0.25 0.75]));

storedMap = fcn_MapGen_loadTestMap(8);
halfRadius = mean([storedMap.max_radius])/2;
[result, mu] = fcn_MapGen_polytopesShrinkToRadius(storedMap, halfRadius, 0, 0.01);
assert(numel(result)==numel(storedMap) && abs(mu-halfRadius)<1e-6);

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

% Set up variables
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


% Fill in test data
bounding_box = [0,0, 1,1];
polytopesToTrim = fcn_MapGen_polytopesDeleteByAABB(polytopes,bounding_box,-1);

% Fill in settings
desiredRadius = 0.05; 
sigmaRadius = 0; 
minRadius = 0.001;

% Call the function
[shrunkPolytopes, muFinal, sigmaFinal] =...
    fcn_MapGen_polytopesShrinkToRadius(...
    polytopesToTrim ,desiredRadius,sigmaRadius,minRadius,([]));

% Check variable types
assert(isstruct(shrunkPolytopes));
assert(isfield(shrunkPolytopes,'vertices'));
assert(isfield(shrunkPolytopes,'xv'));
assert(isfield(shrunkPolytopes,'yv'));
assert(isfield(shrunkPolytopes,'distances'));
assert(isfield(shrunkPolytopes,'mean'));
assert(isfield(shrunkPolytopes,'area'));
assert(isfield(shrunkPolytopes,'max_radius'));
assert(isfield(shrunkPolytopes,'min_radius'));
assert(isfield(shrunkPolytopes,'mean_radius'));
assert(isfield(shrunkPolytopes,'radii'));
assert(isfield(shrunkPolytopes,'cost'));
assert(isfield(shrunkPolytopes,'parent_poly_id'));
assert(isnumeric(muFinal));
assert(isnumeric(sigmaFinal));

% Check variable sizes
assert(isequal(length(polytopes),length(shrunkPolytopes))); 
assert(isequal(size(muFinal),[1 1]));
assert(isequal(size(sigmaFinal),[1 1]));

% Check variable values
field_stats = fcn_MapGen_statsPolytopes(shrunkPolytopes, -1);
assert(isequal(round(field_stats.average_max_radius,4),round(desiredRadius,4)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set up variables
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


% Fill in test data
bounding_box = [0,0, 1,1];
polytopesToTrim = fcn_MapGen_polytopesDeleteByAABB(polytopes,bounding_box,-1);

% Fill in settings
desiredRadius = 0.05; 
sigmaRadius = 0; 
minRadius = 0.001;

% Call the function
[shrunkPolytopes, muFinal, sigmaFinal] =...
    fcn_MapGen_polytopesShrinkToRadius(...
    polytopesToTrim ,desiredRadius,sigmaRadius,minRadius,(-1));

% Check variable types
assert(isstruct(shrunkPolytopes));
assert(isfield(shrunkPolytopes,'vertices'));
assert(isfield(shrunkPolytopes,'xv'));
assert(isfield(shrunkPolytopes,'yv'));
assert(isfield(shrunkPolytopes,'distances'));
assert(isfield(shrunkPolytopes,'mean'));
assert(isfield(shrunkPolytopes,'area'));
assert(isfield(shrunkPolytopes,'max_radius'));
assert(isfield(shrunkPolytopes,'min_radius'));
assert(isfield(shrunkPolytopes,'mean_radius'));
assert(isfield(shrunkPolytopes,'radii'));
assert(isfield(shrunkPolytopes,'cost'));
assert(isfield(shrunkPolytopes,'parent_poly_id'));
assert(isnumeric(muFinal));
assert(isnumeric(sigmaFinal));

% Check variable sizes
assert(isequal(length(polytopes),length(shrunkPolytopes))); 
assert(isequal(size(muFinal),[1 1]));
assert(isequal(size(sigmaFinal),[1 1]));

% Check variable values
field_stats = fcn_MapGen_statsPolytopes(shrunkPolytopes, -1);
assert(isequal(round(field_stats.average_max_radius,4),round(desiredRadius,4)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set up variables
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


% Fill in test data
bounding_box = [0,0, 1,1];
polytopesToTrim = fcn_MapGen_polytopesDeleteByAABB(polytopes,bounding_box,-1);

% Fill in settings
desiredRadius = 0.05; 
sigmaRadius = 0; 
minRadius = 0.001;

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [shrunkPolytopes, muFinal, sigmaFinal] =...
        fcn_MapGen_polytopesShrinkToRadius(...
        polytopesToTrim ,desiredRadius,sigmaRadius,minRadius,([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [shrunkPolytopes, muFinal, sigmaFinal] =...
        fcn_MapGen_polytopesShrinkToRadius(...
        polytopesToTrim ,desiredRadius,sigmaRadius,minRadius,(-1));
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