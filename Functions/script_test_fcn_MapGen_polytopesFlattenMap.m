% script_test_fcn_MapGen_polytopesFlattenMap.m
% tests fcn_MapGen_polytopesFlattenMap.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B006 fixed: BUG cases 90001 to 90005 are now DEMO case 10002, TEST
%   % cases 20003 to 20006 and FAST cases 80001 and 80002
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once
% - Checks each case's own figure, not the current one
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20009 and 20010: costs and arrays (B040)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - (fill in items here)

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
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Polytopes that do not overlap come back unchanged
figNum = 10001;
titleString = sprintf('DEMO case: Polytopes that do not overlap come back unchanged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two unit squares, 2 apart, so they do not overlap or touch
polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes(2) = polytopes(1);
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes(2).vertices = [3 0; 4 0; 4 1; 3 1; 3 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The call, exactly as you would type it:
%   polytopes - the map, whose polytopes may overlap
%   FigNum    - the figure to plot into (omit it for no plot)
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(flattened_polytopes));
assert(isfield(flattened_polytopes,'vertices'));
assert(isfield(flattened_polytopes,'area'));
assert(isfield(flattened_polytopes,'cost'));

% Check variable sizes
assert(length(flattened_polytopes)==2);

% Check variable values: nothing to flatten, so the same polytopes
assert(isequal(flattened_polytopes(1).vertices, polytopes(1).vertices));
assert(isequal(flattened_polytopes(2).vertices, polytopes(2).vertices));
assert(all([flattened_polytopes.area] >= 1e-10));

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% DEMO case: Two overlapping squares become triangles that do not overlap
figNum = 10002;
titleString = sprintf('DEMO case: Two overlapping squares become triangles that do not overlap');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two unit squares that share a quarter of their area, one costing 0.2 to
% drive through and the other 0.5
polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes(2) = polytopes(1);
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes(2).vertices = [0.5 0.5; 1.5 0.5; 1.5 1.5; 0.5 1.5; 0.5 0.5];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.2;
polytopes(2).cost = 0.5;

% The call, exactly as you would type it:
%   polytopes - the map, whose polytopes may overlap
%   FigNum    - the figure to plot into (omit it for no plot)
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% The areas: each square is 1, and they share 0.25
costs = [flattened_polytopes.cost];
areas = [flattened_polytopes.area];
assert(abs(sum(areas)-1.75) < 1e-10);
assert(abs(sum(areas(abs(costs-0.2)<1e-10))-0.75) < 1e-10); % the first square alone
assert(abs(sum(areas(abs(costs-0.5)<1e-10))-0.75) < 1e-10); % the second square alone
assert(abs(sum(areas(abs(costs-0.7)<1e-10))-0.25) < 1e-10); % both: the costs add up

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Three separate squares keep their areas and costs
figNum = 20001;
titleString = sprintf('TEST case: Three separate squares keep their areas and costs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0; 0 3], [1 2 0.5]);
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, figNum);

assert(length(flattened_polytopes)==3);
assert(max(abs([flattened_polytopes.area] - [1 4 0.25])) < 1e-10);
assert(isequal([flattened_polytopes.cost], [polytopes.cost]));

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% TEST case: A single polytope comes back unchanged
figNum = 20002;
titleString = sprintf('TEST case: A single polytope comes back unchanged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_makeSquares([5 5], 2);
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, figNum);

assert(length(flattened_polytopes)==1);
assert(isequal(flattened_polytopes.vertices, polytopes.vertices));

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% TEST case: The call without a figure number makes no figure
figNum = 20003;
titleString = sprintf('TEST case: The call without a figure number makes no figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
close all;

polytopes = fcn_INTERNAL_makeSquares([0 0; 0.5 0.5], [1 1]);
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes);
assert(abs(sum([flattened_polytopes.area])-1.75) < 1e-10);
assert(isempty(findall(groot,'Type','figure')));

%% TEST case: Many random squares: areas and costs match an exact count
figNum = 20004;
titleString = sprintf('TEST case: Many random squares: areas and costs match an exact count');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

randomStream = RandStream('mt19937ar','Seed',1);
tolerance = 1e-8;
for ith_map = 1:10
    polytopes = fcn_INTERNAL_makeSquares(2*rand(randomStream,4,2), 0.5+rand(randomStream,1,4));
    flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, -1);

    % The result covers the same area as all the squares together
    together = union(fcn_INTERNAL_toPolyshapes(polytopes));
    assert(abs(sum([flattened_polytopes.area])-area(together)) < tolerance);

    % Cost times area adds up to the same, since overlaps add their costs
    costBefore = sum([polytopes.area].*[polytopes.cost]);
    costAfter  = sum([flattened_polytopes.area].*[flattened_polytopes.cost]);
    assert(abs(costBefore-costAfter) < tolerance);

    % No two results overlap
    resultShapes = fcn_INTERNAL_toPolyshapes(flattened_polytopes);
    assert(abs(sum(area(resultShapes))-area(union(resultShapes))) < tolerance);

end

%% TEST case: Squares that only touch come back unchanged
figNum = 20005;
titleString = sprintf('TEST case: Squares that only touch come back unchanged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_INTERNAL_makeSquares([0 0; 1 0; 0 1], [1 1 1]);
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, -1);
assert(isequal({flattened_polytopes.vertices}, {polytopes.vertices}));

%% TEST case: Loaded maps with other fields (23 and 12 polytopes)
% The numbers are those of the function's first demo, by Steve Harnett
figNum = 20006;
titleString = sprintf('TEST case: Loaded maps with other fields (23 and 12 polytopes)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

loadedMap = load('overlapped_real_world_polys.mat','polytopes'); % in testFixtures
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(loadedMap.polytopes, figNum);
assert(length(flattened_polytopes)==23);
assert(all([flattened_polytopes.area] >= 1e-10));
assert(isequal(fieldnames(flattened_polytopes), fieldnames(loadedMap.polytopes)));

loadedMap = load('bound_entire_map.mat','polytopes'); % in testFixtures
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(loadedMap.polytopes(1:2), -1);
assert(length(flattened_polytopes)==12);
assert(all([flattened_polytopes.area] >= 1e-10));



%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20007;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The random numbers start the same before each call: some functions use them
rng(1);
[outByName{1:1}] = fcn_MapGen_polytopesFlattenMap(polytopes, FigNum=figNum);
NdrawnByName = numel(findobj(figHandle,'Type','line'));

clf(figHandle);
rng(1);
[outByPosition{1:1}] = fcn_MapGen_polytopesFlattenMap(polytopes, figNum);
NdrawnByPosition = numel(findobj(figHandle,'Type','line'));

assert(isequaln(outByPosition,outByName));
assert(isequal(NdrawnByPosition,NdrawnByName));
assert(NdrawnByName>0);

% Without a plot, and in fast mode, the results are the same too
for noPlot = {[], -1}
    rng(1);
    [outNoPlotByName{1:1}] = fcn_MapGen_polytopesFlattenMap(polytopes, FigNum=noPlot{1});
    rng(1);
    [outNoPlotByPosition{1:1}] = fcn_MapGen_polytopesFlattenMap(polytopes, noPlot{1});
    assert(isequaln(outNoPlotByName,outByName));
    assert(isequaln(outNoPlotByPosition,outByName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20008;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopesFlattenMap(polytopes, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesFlattenMap:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% TEST case: costs of overlaps are added, all others are kept, also in a column array
figNum = 20009;
titleString = sprintf('TEST case: costs of overlaps are added, all others are kept, also in a column array');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = struct('vertices',{[0 0; 2 0; 2 2; 0 2; 0 0], [1 0; 3 0; 3 2; 1 2; 1 0], [5 0; 6 0; 6 1; 5 1; 5 0], [7 0; 8 0; 8 1; 7 1; 7 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
costs = [1 10 100 1000];
for ith_poly = 1:4
    polytopes(ith_poly).cost = costs(ith_poly);
end

for thisMap = {polytopes, polytopes'}
    result = fcn_MapGen_polytopesFlattenMap(thisMap{1});
    % The area for each cost, by hand: 1 and 10 alone, and where they overlap
    for areaAndCost = [2 2 2 1 1; 1 10 11 100 1000]
        hasCost = [result.cost]==areaAndCost(2);
        assert(abs(sum([result(hasCost).area])-areaAndCost(1))<1e-12);
    end
    assert(all(ismember([result.cost],[1 10 11 100 1000])));
end

%% TEST case: an empty map, and an overlapping polytope without a cost
figNum = 20010;
titleString = sprintf('TEST case: an empty map, and an overlapping polytope without a cost');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = struct('vertices',{[0 0; 2 0; 2 2; 0 2; 0 0], [1 0; 3 0; 3 2; 1 2; 1 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
assert(isempty(fcn_MapGen_polytopesFlattenMap(polytopes([]))));

emptyCost = polytopes;  emptyCost(2).cost = [];
for badMap = {emptyCost, rmfield(polytopes,'cost')}
    errorID = '';
    try
        fcn_MapGen_polytopesFlattenMap(badMap{1});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesFlattenMap:noCost'), 'error ID "%s"', errorID);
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

polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0], [1 1]);
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, []);
assert(length(flattened_polytopes)==2);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

polytopes = fcn_INTERNAL_makeSquares([0 0; 3 0], [1 1]);
flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, -1);
assert(length(flattened_polytopes)==2);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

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
% (none open)

%% Fail conditions
if 1==0

    %% Fails because there are no inputs
    fcn_MapGen_polytopesFlattenMap();

end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% fcn_INTERNAL_makeSquares
function polytopes = fcn_INTERNAL_makeSquares(lowerLeftCorners, sideLengths)
% Makes one square polytope for each row of lowerLeftCorners ([x y] of the
% lower-left corner), the ith one with sides sideLengths(ith) long, with
% all fields filled in
emptyPolytope = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes = repmat(emptyPolytope, 1, size(lowerLeftCorners,1));
for ith_poly = 1:size(lowerLeftCorners,1)
    polytopes(ith_poly).vertices = lowerLeftCorners(ith_poly,:) + sideLengths(ith_poly)*[0 0; 1 0; 1 1; 0 1; 0 0];
end
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
end % Ends fcn_INTERNAL_makeSquares

% fcn_INTERNAL_toPolyshapes
function shapes = fcn_INTERNAL_toPolyshapes(polytopes)
% The polytopes as MATLAB polyshapes, to check areas in another way
shapes = repmat(polyshape, 1, length(polytopes));
for ith_poly = 1:length(polytopes)
    shapes(ith_poly) = polyshape(polytopes(ith_poly).vertices(1:end-1,:));
end
end % Ends fcn_INTERNAL_toPolyshapes
