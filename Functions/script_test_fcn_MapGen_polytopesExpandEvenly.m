% script_test_fcn_MapGen_polytopesExpandEvenly
% Tests: fcn_MapGen_polytopesExpandEvenly
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2018_11_17, Seth Tau
% - first write of script
% 
% 2021_04_28, Seth Tau
% - Adjusted example code ,
% 
% 2021_06_26 by Sean Brennan, sbrennan@psu.edu
% - Rebased code
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20001 to 20003: every edge moves by the whole
%   % distance (B015). The expected area and radius in the DEMO and FAST
%   % cases are those of moved edges, no longer those of a scaled shape
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs
%   % that are not allowed
% - Checks each case's own figure, not the current one
% - DEMO case 10002 draws into its own figure, not into figure 7
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20007 and 20008: costs are kept (B040), and column arrays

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

%% DEMO case: expansion of a single polytope
figNum = 10001;
titleString = sprintf('DEMO case: expansion of a single polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);

polytopes.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
polytopes.xv = [1 1 0.9300 0.8472 0.8921];
polytopes.yv = [0.5217 0.5242 0.6329 0.6479 0.5627];
polytopes.distances = [
    0.0025
    0.1293
    0.0842
    0.0963
    0.1154];
polytopes.mean = [0.9204 0.5894];
polytopes.area = 0.0079;
polytopes.max_radius = 0.1045;

% Set parameters
% delta = 0.01; % Set the delta value (what is this used for?)
expansionDistance = 0.04; % Set the expansion distance

% The call, exactly as you would type it:
%   polytopes         - the polytopes to expand
%   expansionDistance - how far every edge moves outward
%   FigNum            - the figure to plot into (omit it for no plot)
expandedPolytopes = fcn_MapGen_polytopesExpandEvenly(polytopes, expansionDistance, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(expandedPolytopes));
assert(isfield(expandedPolytopes,'vertices'));
assert(isfield(expandedPolytopes,'xv'));
assert(isfield(expandedPolytopes,'yv'));
assert(isfield(expandedPolytopes,'distances'));
assert(isfield(expandedPolytopes,'mean'));
assert(isfield(expandedPolytopes,'area'));
assert(isfield(expandedPolytopes,'max_radius'));
assert(isfield(expandedPolytopes,'min_radius'));
assert(isfield(expandedPolytopes,'mean_radius'));
assert(isfield(expandedPolytopes,'radii'));
assert(isfield(expandedPolytopes,'cost'));
assert(isfield(expandedPolytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(expandedPolytopes))); 

% Check variable values
assert(isequal(round(expandedPolytopes.area,4),0.0323)); % the same as MATLAB's polybuffer
assert(isequal(round(expandedPolytopes.max_radius,4),0.1848));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: expansion of a polytope field
figNum = 10002;
titleString = sprintf('DEMO case: expansion of a polytope field');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

map_name = "HST 30 450 SQT 0 1 0 1 SMV 0.02 0.005 1e-6 1234";
plot_flag = 1; disp_name = [1, 0.05 -0.05, 0.5 0.5 0.5, 10];
line_style = '-'; line_width = 2; color = [0 0 1];
axis_limits = [0 1 -0.1 1]; axis_style = 'square';
fill_info = [1 1 0 1 0.5];

[polytopes,~] =fcn_MapGen_generatePolysFromName(...
    map_name,...
    plot_flag,...
    disp_name,...
    -1,...
    line_style,...
    line_width,....
    color,...
    axis_limits,...
    axis_style,...
    fill_info);

% Set expansion parameters
expansionDistance = 0.01; % Set the expansion distance

% The call, exactly as you would type it:
%   polytopes         - the polytopes to expand
%   expansionDistance - how far every edge moves outward
%   FigNum            - the figure to plot into (omit it for no plot)
expandedPolytopes = fcn_MapGen_polytopesExpandEvenly(polytopes, expansionDistance, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(expandedPolytopes));
assert(isfield(expandedPolytopes,'vertices'));
assert(isfield(expandedPolytopes,'xv'));
assert(isfield(expandedPolytopes,'yv'));
assert(isfield(expandedPolytopes,'distances'));
assert(isfield(expandedPolytopes,'mean'));
assert(isfield(expandedPolytopes,'area'));
assert(isfield(expandedPolytopes,'max_radius'));
assert(isfield(expandedPolytopes,'min_radius'));
assert(isfield(expandedPolytopes,'mean_radius'));
assert(isfield(expandedPolytopes,'radii'));
assert(isfield(expandedPolytopes,'cost'));
assert(isfield(expandedPolytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(expandedPolytopes))); 

% Check variable values
% Too many values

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

%% TEST case: a bar grows by the same distance on every side (B015)
figNum = 20001;
titleString = sprintf('TEST case: a bar grows by the same distance on every side');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

bar4x08 = struct('vertices',[0 0; 4 0; 4 0.8; 0 0.8; 0 0]);
bar4x08 = fcn_MapGen_polytopesFillFieldsFromVertices(bar4x08, 0, -1);
grownBar = fcn_MapGen_polytopesExpandEvenly(bar4x08, 0.4, -1);

% Each corner moves out by 0.4 in x and in y, and stays in its place in the list
expectedVertices = [-0.4 -0.4; 4.4 -0.4; 4.4 1.2; -0.4 1.2; -0.4 -0.4];
assert(max(abs(grownBar.vertices-expectedVertices),[],'all')<1e-12);
assert(abs(grownBar.area-4.8*1.6)<1e-12);

%% TEST case: every edge of every polytope moves by the whole distance (B015)
figNum = 20002;
titleString = sprintf('TEST case: every edge of every polytope moves by the whole distance');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 60], [0 0 1 1], [1 1], -1);
expansionDistance = 0.02;
expandedPolytopes = fcn_MapGen_polytopesExpandEvenly(polytopes, expansionDistance, -1);
assert(isequal(length(polytopes),length(expandedPolytopes)));
for ith_poly = 1:length(polytopes)
    oldVertices = polytopes(ith_poly).vertices;
    newVertices = expandedPolytopes(ith_poly).vertices;
    assert(isequal(size(oldVertices),size(newVertices)));
    for ith_edge = 1:size(oldVertices,1)-1
        % The unit vector that points out of a counter-clockwise polytope
        alongEdge = oldVertices(ith_edge+1,:)-oldVertices(ith_edge,:);
        outward = [alongEdge(2) -alongEdge(1)]/norm(alongEdge);
        movedBy = (newVertices(ith_edge+[0 1],:)-oldVertices(ith_edge,:))*outward';
        assert(max(abs(movedBy-expansionDistance))<1e-7);
    end
end

%% TEST case: corners listed clockwise also move outward (B015)
figNum = 20003;
titleString = sprintf('TEST case: corners listed clockwise also move outward');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

square = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[0 0; 0 1; 1 1; 1 0; 0 0]), 1, -1);
square.vertices = [0 0; 0 1; 1 1; 1 0; 0 0]; % clockwise again: the line above turns them around
grownSquare = fcn_MapGen_polytopesExpandEvenly(square, 0.5, -1);
assert(max(abs(sortrows(grownSquare.vertices(1:4,:))-[-0.5 -0.5; -0.5 1.5; 1.5 -0.5; 1.5 1.5]),[],'all')<1e-12);
assert(abs(grownSquare.area-4)<1e-12);


%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20004;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The random numbers start the same before each call: some functions use them
rng(1);
[outByName{1:1}] = fcn_MapGen_polytopesExpandEvenly(polytopes, 0.3, FigNum=figNum);
NdrawnByName = numel(findobj(figHandle,'Type','line'));

clf(figHandle);
rng(1);
[outByPosition{1:1}] = fcn_MapGen_polytopesExpandEvenly(polytopes, 0.3, figNum);
NdrawnByPosition = numel(findobj(figHandle,'Type','line'));

assert(isequaln(outByPosition,outByName));
assert(isequal(NdrawnByPosition,NdrawnByName));
assert(NdrawnByName>0);

% Without a plot, and in fast mode, the results are the same too
for noPlot = {[], -1}
    rng(1);
    [outNoPlotByName{1:1}] = fcn_MapGen_polytopesExpandEvenly(polytopes, 0.3, FigNum=noPlot{1});
    rng(1);
    [outNoPlotByPosition{1:1}] = fcn_MapGen_polytopesExpandEvenly(polytopes, 0.3, noPlot{1});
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
        fcn_MapGen_polytopesExpandEvenly(polytopes, 0.3, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesExpandEvenly:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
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
goodInputs = {polytopes, 0.3};

% Which input is wrong, the wrong values to try, and the end of the error ID
wrongInputs = {
    1, {[], 5, 'text', struct()}, 'badPolytopes';
    2, {[], [1 1], [1; 1], NaN, -1, 'a', true, {1}, struct()}, 'badExpansionDistance'};
for ith_row = 1:size(wrongInputs,1)
    wrongValues = wrongInputs{ith_row,2};
    for ith_value = 1:numel(wrongValues)
        theseInputs = goodInputs;
        theseInputs{wrongInputs{ith_row,1}} = wrongValues{ith_value};
        errorID = '';
        try
            fcn_MapGen_polytopesExpandEvenly(theseInputs{:});
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,['MapGen:polytopesExpandEvenly:' wrongInputs{ith_row,3}]), ...
            'input %.0f, value %.0f: error ID "%s"', wrongInputs{ith_row,1}, ith_value, errorID);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: the obstacles keep their cost (B040)
figNum = 20007;
titleString = sprintf('TEST case: the obstacles keep their cost (B040)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Two obstacles, each with its own cost
polytopes = struct('vertices',{[0 0; 4 0; 4 1; 0 1; 0 0], [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.25;  polytopes(1).parent_poly_id = 7;
polytopes(2).cost = 0.75;  polytopes(2).parent_poly_id = 9;

result = fcn_MapGen_polytopesExpandEvenly(polytopes, 0.1);
assert(isequal([result.cost],[0.25 0.75]));
assert(isequal([result.parent_poly_id],[7 9]));
assert(max(abs([result.area]-[4.2*1.2 2.2*2.2]))<1e-12);

%% TEST case: column arrays, polytopes without some of the fields, and none
figNum = 20008;
titleString = sprintf('TEST case: column arrays, polytopes without some of the fields, and none');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Two obstacles, each with its own cost
polytopes = struct('vertices',{[0 0; 4 0; 4 1; 0 1; 0 0], [6 0; 8 0; 8 2; 6 2; 6 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).cost = 0.25;  polytopes(1).parent_poly_id = 7;
polytopes(2).cost = 0.75;  polytopes(2).parent_poly_id = 9;
leanPolytopes = rmfield(polytopes,{'radii','mean_radius','min_radius','parent_poly_id'});

expected = fcn_MapGen_polytopesExpandEvenly(polytopes, 0.1);
result   = fcn_MapGen_polytopesExpandEvenly(polytopes', 0.1);
assert(isequal(result,expected'));
result   = fcn_MapGen_polytopesExpandEvenly(leanPolytopes, 0.1);
assert(isequal([result.area],[expected.area]) && isequal([result.cost],[0.25 0.75]));
assert(isempty(fcn_MapGen_polytopesExpandEvenly(polytopes([]), 0.1)));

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

polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);

polytopes.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
polytopes.xv = [1 1 0.9300 0.8472 0.8921];
polytopes.yv = [0.5217 0.5242 0.6329 0.6479 0.5627];
polytopes.distances = [
    0.0025
    0.1293
    0.0842
    0.0963
    0.1154];
polytopes.mean = [0.9204 0.5894];
polytopes.area = 0.0079;
polytopes.max_radius = 0.1045;

% Set parameters
% delta = 0.01; % Set the delta value (what is this used for?)
expansionDistance = 0.04; % Set the expansion distance

% Call the function
expandedPolytopes = fcn_MapGen_polytopesExpandEvenly(polytopes, expansionDistance, []);

% Check variable types
assert(isstruct(expandedPolytopes));
assert(isfield(expandedPolytopes,'vertices'));
assert(isfield(expandedPolytopes,'xv'));
assert(isfield(expandedPolytopes,'yv'));
assert(isfield(expandedPolytopes,'distances'));
assert(isfield(expandedPolytopes,'mean'));
assert(isfield(expandedPolytopes,'area'));
assert(isfield(expandedPolytopes,'max_radius'));
assert(isfield(expandedPolytopes,'min_radius'));
assert(isfield(expandedPolytopes,'mean_radius'));
assert(isfield(expandedPolytopes,'radii'));
assert(isfield(expandedPolytopes,'cost'));
assert(isfield(expandedPolytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(expandedPolytopes))); 

% Check variable values
assert(isequal(round(expandedPolytopes.area,4),0.0323)); % the same as MATLAB's polybuffer
assert(isequal(round(expandedPolytopes.max_radius,4),0.1848));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);

polytopes.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
polytopes.xv = [1 1 0.9300 0.8472 0.8921];
polytopes.yv = [0.5217 0.5242 0.6329 0.6479 0.5627];
polytopes.distances = [
    0.0025
    0.1293
    0.0842
    0.0963
    0.1154];
polytopes.mean = [0.9204 0.5894];
polytopes.area = 0.0079;
polytopes.max_radius = 0.1045;

% Set parameters
% delta = 0.01; % Set the delta value (what is this used for?)
expansionDistance = 0.04; % Set the expansion distance

% Call the function
expandedPolytopes = fcn_MapGen_polytopesExpandEvenly(polytopes, expansionDistance, -1);

% Check variable types
assert(isstruct(expandedPolytopes));
assert(isfield(expandedPolytopes,'vertices'));
assert(isfield(expandedPolytopes,'xv'));
assert(isfield(expandedPolytopes,'yv'));
assert(isfield(expandedPolytopes,'distances'));
assert(isfield(expandedPolytopes,'mean'));
assert(isfield(expandedPolytopes,'area'));
assert(isfield(expandedPolytopes,'max_radius'));
assert(isfield(expandedPolytopes,'min_radius'));
assert(isfield(expandedPolytopes,'mean_radius'));
assert(isfield(expandedPolytopes,'radii'));
assert(isfield(expandedPolytopes,'cost'));
assert(isfield(expandedPolytopes,'parent_poly_id'));

% Check variable sizes
assert(isequal(length(polytopes),length(expandedPolytopes))); 

% Check variable values
assert(isequal(round(expandedPolytopes.area,4),0.0323)); % the same as MATLAB's polybuffer
assert(isequal(round(expandedPolytopes.max_radius,4),0.1848));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);

polytopes.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
polytopes.xv = [1 1 0.9300 0.8472 0.8921];
polytopes.yv = [0.5217 0.5242 0.6329 0.6479 0.5627];
polytopes.distances = [
    0.0025
    0.1293
    0.0842
    0.0963
    0.1154];
polytopes.mean = [0.9204 0.5894];
polytopes.area = 0.0079;
polytopes.max_radius = 0.1045;

% Set parameters
% delta = 0.01; % Set the delta value (what is this used for?)
expansionDistance = 0.04; % Set the expansion distance

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    expandedPolytopes = fcn_MapGen_polytopesExpandEvenly(polytopes, expansionDistance, []);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    expandedPolytopes = fcn_MapGen_polytopesExpandEvenly(polytopes, expansionDistance, []);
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