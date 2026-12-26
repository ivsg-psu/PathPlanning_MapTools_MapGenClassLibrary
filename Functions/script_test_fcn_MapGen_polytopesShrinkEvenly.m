% script_test_fcn_MapGen_polytopesShrinkEvenly
% Tests: fcn_MapGen_polytopesShrinkEvenly
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_07_29 by Sean Brennan, sbrennan@psu.edu
% - first write of script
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
% - DEMO case 10002 draws into its own figure, not into figure 7
% - Added TEST cases 20010 to 20012: maps that 'convex' could not shrink
%   % (B039), the error for one that is not convex, and the cost (B040)
% - Added DEMO case 10003 and TEST cases 20004 to 20009, for the option
%   % SkeletonMethod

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

%% DEMO case: shrinkage of a single polytope
figNum = 10001;
titleString = sprintf('DEMO case: shrinkage of a single polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
unshrunkPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

% Set parameters
cutDistance = 0.01; % Set the shrinkage distance

% The call, exactly as you would type it:
%   unshrunkPolytopes - the polytopes to shrink
%   cutDistance       - how much is cut from every side
%   FigNum            - the figure to plot into (omit it for no plot)
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(unshrunkPolytopes, cutDistance, FigNum=figNum);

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

% Check variable sizes
assert(isequal(length(unshrunkPolytopes),length(shrunkPolytopes))); 

% Check variable values
assert(shrunkPolytopes.area<unshrunkPolytopes.area); 
assert(all(shrunkPolytopes.max_radius<unshrunkPolytopes.max_radius)); 
assert(all(shrunkPolytopes.mean_radius<unshrunkPolytopes.mean_radius)); 

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: shrinkage of a polytope field
figNum = 10002;
titleString = sprintf('DEMO case: shrinkage of a polytope field');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

map_name = "HST 30 450 SQT 0 1 0 1 SMV 0.02 0.005 1e-6 1234";
plot_flag = 1; disp_name = [1, 0.05 -0.05, 0.5 0.5 0.5, 10];
line_style = '-'; line_width = 2; color = [0 0 1];
axis_limits = [0 1 -0.1 1]; axis_style = 'square';
fill_info = [1 1 0 1 0.5];

[unshrunkPolytopes,~] =fcn_MapGen_generatePolysFromName(...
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

% Set shrinkage parameters
cutDistance = 0.01; % Set the shrinkage distance

% The call, exactly as you would type it:
%   unshrunkPolytopes - the polytopes to shrink
%   cutDistance       - how much is cut from every side
%   FigNum            - the figure to plot into (omit it for no plot)
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(unshrunkPolytopes, cutDistance, FigNum=figNum);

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

% Check variable sizes
assert(isequal(length(unshrunkPolytopes),length(shrunkPolytopes))); 

% Check variable values
% Too many values

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: shrinkage of polytopes with inward corners, where one splits
figNum = 10003;
titleString = sprintf('DEMO case: shrinkage of polytopes with inward corners, where one splits');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A square, and a bar with a narrow middle
unshrunkPolytopes = struct('vertices',{...
    [-3 0; -1 0; -1 2; -3 2; -3 0], ...
    [0 0; 2 0; 2 0.8; 3 0.8; 3 0; 5 0; 5 2; 3 2; 3 1.2; 2 1.2; 2 2; 0 2; 0 0]});
unshrunkPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopes, 1, -1); % the 1 allows inward corners
cutDistance = 0.3;

% The call, exactly as you would type it:
%   unshrunkPolytopes - the polytopes to shrink
%   cutDistance       - how much is cut from every side
%   SkeletonMethod    - 'nonconvex' allows inward corners
%   FigNum            - the figure to plot into (omit it for no plot)
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(unshrunkPolytopes, cutDistance, SkeletonMethod='nonconvex', FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: the square gives one piece, the bar two
assert(isequal(size(shrunkPolytopes),[1 3]));
assert(isequal([shrunkPolytopes.parent_poly_id],[1 2 2]));
assert(max(abs([shrunkPolytopes.area]-1.96))<1e-10); % three squares of 1.4 by 1.4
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
[outByName{1:1}] = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.2, FigNum=figNum);
NdrawnByName = numel(findobj(figHandle,'Type','line'));

clf(figHandle);
rng(1);
[outByPosition{1:1}] = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.2, figNum);
NdrawnByPosition = numel(findobj(figHandle,'Type','line'));

assert(isequaln(outByPosition,outByName));
assert(isequal(NdrawnByPosition,NdrawnByName));
assert(NdrawnByName>0);

% Without a plot, and in fast mode, the results are the same too
for noPlot = {[], -1}
    rng(1);
    [outNoPlotByName{1:1}] = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.2, FigNum=noPlot{1});
    rng(1);
    [outNoPlotByPosition{1:1}] = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.2, noPlot{1});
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
        fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.2, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesShrinkEvenly:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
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
goodInputs = {polytopes, 0.2};

% Which input is wrong, the wrong values to try, and the end of the error ID
wrongInputs = {
    1, {[], 5, 'text', struct()}, 'badPolytopes';
    2, {[], [1 1], [1; 1], NaN, -1, 'a', true, {1}, struct()}, 'badCutDistance'};
for ith_row = 1:size(wrongInputs,1)
    wrongValues = wrongInputs{ith_row,2};
    for ith_value = 1:numel(wrongValues)
        theseInputs = goodInputs;
        theseInputs{wrongInputs{ith_row,1}} = wrongValues{ith_value};
        errorID = '';
        try
            fcn_MapGen_polytopesShrinkEvenly(theseInputs{:});
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,['MapGen:polytopesShrinkEvenly:' wrongInputs{ith_row,3}]), ...
            'input %.0f, value %.0f: error ID "%s"', wrongInputs{ith_row,1}, ith_value, errorID);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: both methods agree on a map of convex cells
figNum = 20004;
titleString = sprintf('TEST case: both methods agree on a map of convex cells');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 60], [0 0 1 1], [1 1], -1);
convexResult    = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.005);
nonconvexResult = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.005, SkeletonMethod='nonconvex');

% The cut is small, so every cell is left, and in the same place
assert(isequal(numel(nonconvexResult),numel(polytopes)));
assert(isequal([nonconvexResult.parent_poly_id],1:numel(polytopes)));
assert(isequal(fieldnames(nonconvexResult),fieldnames(convexResult)));
assert(max(abs([nonconvexResult.area]-[convexResult.area]))<1e-10);

% The word 'convex' gives the same as leaving the option out
rng(1); byDefault = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.005);
rng(1); byName    = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.005, SkeletonMethod='convex');
assert(isequaln(byDefault,byName));

%% TEST case: a split, a vanished and a kept polytope keep their order
figNum = 20005;
titleString = sprintf('TEST case: a split, a vanished and a kept polytope keep their order');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

bar = [0 0; 2 0; 2 0.8; 3 0.8; 3 0; 5 0; 5 2; 3 2; 3 1.2; 2 1.2; 2 2; 0 2; 0 0];
square = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes = struct('vertices',{0.5*square+[7 0], bar, square+[9 0]}); % the first is only 0.5 wide
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, -1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.3, SkeletonMethod='nonconvex');
assert(isequal([shrunkPolytopes.parent_poly_id],[2 2 3]));
assert(max(abs([shrunkPolytopes.area]-[1.96 1.96 0.16]))<1e-10);

% A column of polytopes gives the same row of results
fromColumn = fcn_MapGen_polytopesShrinkEvenly(polytopes', 0.3, SkeletonMethod='nonconvex');
assert(isequal({fromColumn.vertices},{shrunkPolytopes.vertices}));

%% TEST case: a map where nothing is left
figNum = 20006;
titleString = sprintf('TEST case: a map where nothing is left');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = struct('vertices',{[0 0; 1 0; 1 1; 0 1; 0 0], [2 0; 3 0; 3 1; 2 1; 2 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes, 2, SkeletonMethod='nonconvex', FigNum=figNum);
assert(isstruct(shrunkPolytopes));
assert(isequal(size(shrunkPolytopes),[1 0]));
assert(isequal(fieldnames(shrunkPolytopes),fieldnames(polytopes)));
assert(isscalar(findobj(figHandle,'Type','line'))); % only the input is drawn

% No polytopes in gives no polytopes out
assert(isequal(size(fcn_MapGen_polytopesShrinkEvenly(polytopes(1,[]), 2, SkeletonMethod='nonconvex')),[1 0]));

%% TEST case: a stored map with inward corners, which 'convex' refuses
figNum = 20007;
titleString = sprintf('TEST case: a stored map with inward corners, which ''convex'' refuses');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_MapGen_loadTestMap(3, 0, -1);
cutDistance = 0.1*median([polytopes.max_radius]);

flagWasRefused = false;
try
    evalc('fcn_MapGen_polytopesShrinkEvenly(polytopes, cutDistance, -1);'); % evalc hides its long printout
catch
    flagWasRefused = true;
end
assert(flagWasRefused);

shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes, cutDistance, SkeletonMethod='nonconvex');

% The area left of each polytope, against MATLAB's polybuffer. (Without the
% large MiterLimit, polybuffer cuts sharp corners off)
for ith_poly = 1:numel(polytopes)
    outline = polyshape(polytopes(ith_poly).vertices(1:end-1,:));
    expectedArea = area(polybuffer(outline, -cutDistance, 'JointType','miter', 'MiterLimit',1e4));
    foundArea = sum([shrunkPolytopes([shrunkPolytopes.parent_poly_id]==ith_poly).area]);
    assert(abs(foundArea-expectedArea) < 1e-5*area(outline), 'polytope %.0f: %g, expected %g', ith_poly, foundArea, expectedArea);
end

%% TEST case: a polytope of NaN corners is kept by 'nonconvex'
figNum = 20008;
titleString = sprintf('TEST case: a polytope of NaN corners is kept by ''nonconvex''');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = struct('vertices',{[0 0; 1 0; 1 1; 0 1; 0 0], [2 0; 3 0; 3 1; 2 1; 2 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
polytopes(1).vertices = nan(5,2);
polytopes = rmfield(polytopes,'radii'); % some stored maps lack fields
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.1, SkeletonMethod='nonconvex');
assert(isequal([shrunkPolytopes.parent_poly_id],[1 2]));
assert(all(isnan(shrunkPolytopes(1).vertices),'all'));
assert(abs(shrunkPolytopes(2).area-0.64)<1e-10);

%% TEST case: a method that does not exist is refused, also in fast mode
figNum = 20009;
titleString = sprintf('TEST case: a method that does not exist is refused, also in fast mode');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = struct('vertices',{[0 0; 4 0; 4 2; 0 2; 0 0], [5 0; 8 0; 8 3; 5 3; 5 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
for wrongMethod = {'concave', '', [], 1}
    for thisFigNum = {[], -1}
        errorID = '';
        try
            fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.2, SkeletonMethod=wrongMethod{1}, FigNum=thisFigNum{1});
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,'MapGen:polytopesShrinkEvenly:badSkeletonMethod'), 'error ID "%s"', errorID);
    end
end

%% TEST case: maps that 'convex' could not shrink: missing fields, a column, no polytopes, NaN corners
figNum = 20010;
titleString = sprintf('TEST case: maps that ''convex'' could not shrink: missing fields, a column, no polytopes, NaN corners');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Stored map 8 has no field radii, among others (B039). The area left of each
% polytope, against MATLAB's polybuffer
polytopes = fcn_MapGen_loadTestMap(8, 0, -1);
cutDistance = 0.1*median([polytopes.max_radius]);
for thisMethod = {'convex','nonconvex'}
    shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes, cutDistance, SkeletonMethod=thisMethod{1});
    assert(isequal(size(shrunkPolytopes),[1 numel(polytopes)]));
    for ith_poly = 1:numel(polytopes)
        outline = polyshape(polytopes(ith_poly).vertices(1:end-1,:));
        expectedArea = area(polybuffer(outline, -cutDistance, 'JointType','miter', 'MiterLimit',1e4));
        assert(abs(shrunkPolytopes(ith_poly).area-expectedArea) < 1e-5*area(outline), '%s, polytope %.0f', thisMethod{1}, ith_poly);
    end
end

% Two unit squares, and a polytope of NaN corners. A cut of 0.1 leaves 0.64
% of each square
polytopes = struct('vertices',{nan(5,2), [0 0; 1 0; 1 1; 0 1; 0 0], [2 0; 3 0; 3 1; 2 1; 2 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
fewerFields = rmfield(polytopes,'radii');
for thisMethod = {'convex','nonconvex'}
    for theseInputs = {polytopes, polytopes', fewerFields} % a row, a column, and fields missing
        clf(figHandle);
        shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(theseInputs{1}, 0.1, SkeletonMethod=thisMethod{1}, FigNum=figNum);
        assert(isequal(size(shrunkPolytopes),[1 3]));
        assert(all(isnan(shrunkPolytopes(1).vertices),'all'));
        assert(max(abs([shrunkPolytopes(2:3).area]-0.64))<1e-12);
        assert(isfield(shrunkPolytopes,'radii'));
    end

    % No polytopes: a row, and an empty 0-by-0 list. The plot is empty too
    for theseInputs = {polytopes(1,[]), polytopes([])}
        clf(figHandle);
        shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(theseInputs{1}, 0.1, SkeletonMethod=thisMethod{1}, FigNum=figNum);
        assert(isequal(size(shrunkPolytopes),[1 0]));
        assert(isequal(sort(fieldnames(shrunkPolytopes)),sort(fieldnames(polytopes))));
    end
end

%% TEST case: the error for a polytope that is not convex says which one it is
figNum = 20011;
titleString = sprintf('TEST case: the error for a polytope that is not convex says which one it is');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = struct('vertices',{[0 0; 1 0; 1 1; 0 1; 0 0], [2 0; 4 0; 4 1; 3 1; 3 2; 2 2; 2 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, -1);
errorID = ''; errorMessage = '';
try
    fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.1);
catch ME
    errorID = ME.identifier; errorMessage = ME.message;
end
assert(strcmp(errorID,'MapGen:polytopeShrinkEvenly:notConvex'), 'error ID "%s"', errorID);
assert(startsWith(errorMessage,'Polytope 2 of 2:') && contains(errorMessage,'nonconvex'));

%% TEST case: each polytope keeps its cost, and no random numbers are used
figNum = 20012;
titleString = sprintf('TEST case: each polytope keeps its cost, and no random numbers are used');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A bar that splits in two, a square, and a small square that vanishes (B040)
polytopes = struct('vertices',{...
    [0 0; 2 0; 2 0.8; 3 0.8; 3 0; 5 0; 5 2; 3 2; 3 1.2; 2 1.2; 2 2; 0 2; 0 0], ...
    [6 0; 8 0; 8 2; 6 2; 6 0], [9 0; 9.5 0; 9.5 0.5; 9 0.5; 9 0]});
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, -1);
[polytopes.cost] = deal(0.2, 0.4, 0.7);
rng(1); expectedNext = rand;
rng(1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes, 0.3, SkeletonMethod='nonconvex');
assert(isequal([shrunkPolytopes.cost],[0.2 0.2 0.4]));
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes(2:3), 0.3);
assert(isequal([shrunkPolytopes.cost],[0.4 0.7]));
fcn_MapGen_polytopesShrinkEvenly(polytopes(1,[]), 0.3); % an empty map uses none either
assert(rand==expectedNext); % the random numbers go on where they were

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

unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);

unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
unshrunkPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

% Set parameters

cutDistance = 0.01; % Set the shrinkage distance

% Call the function
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(unshrunkPolytopes, cutDistance, []);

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

% Check variable sizes
assert(isequal(length(unshrunkPolytopes),length(shrunkPolytopes))); 

% Check variable values
assert(shrunkPolytopes.area<unshrunkPolytopes.area); 
assert(all(shrunkPolytopes.max_radius<unshrunkPolytopes.max_radius)); 
assert(all(shrunkPolytopes.mean_radius<unshrunkPolytopes.mean_radius));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);

unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
unshrunkPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));


% Set parameters

cutDistance = 0.01; % Set the shrinkage distance

% Call the function
shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(unshrunkPolytopes, cutDistance, -1);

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

% Check variable sizes
assert(isequal(length(unshrunkPolytopes),length(shrunkPolytopes))); 

% Check variable values
assert(shrunkPolytopes.area<unshrunkPolytopes.area); 
assert(all(shrunkPolytopes.max_radius<unshrunkPolytopes.max_radius)); 
assert(all(shrunkPolytopes.mean_radius<unshrunkPolytopes.mean_radius));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);

unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
unshrunkPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));


% Set parameters

cutDistance = 0.01; % Set the shrinkage distance

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(unshrunkPolytopes, cutDistance, []);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(unshrunkPolytopes, cutDistance, []);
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