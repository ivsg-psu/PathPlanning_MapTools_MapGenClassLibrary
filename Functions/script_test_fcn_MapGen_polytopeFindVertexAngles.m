% script_test_fcn_MapGen_polytopeFindVertexAngles
% Tests: fcn_MapGen_polytopeFindVertexAngles
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_08_01 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan 
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Calls use the new form, with FigNum=
% - Added TEST cases 20001 to 20002: the older form, both forms at once
%   % Checks each case's own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20003 to 20005: angles are real numbers and right in
%   % both directions, the labels in the plot, and inputs that are refused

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

%% DEMO case: Basic example of vertex calculation - a square
figNum = 10001;
titleString = sprintf('DEMO case: Basic example of vertex calculation - a square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0];

% The call, exactly as you would type it:
%   vertices - the corners, defined above, with the first one repeated at the end
%   FigNum   - the figure to plot into (omit it for no plot)
[angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(angles));
assert(isnumeric(unitInVectors));
assert(isnumeric(unitOutVectors));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(isequal(size(angles),[Nvertices-1 1]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));

% Check variable values
assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf


%% DEMO case: Basic example of vertex calculation - a triange
figNum = 10002;
titleString = sprintf('DEMO case: Basic example of vertex calculation - a triangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 1; 0 1; 0 0];

% Call the function
[angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(angles));
assert(isnumeric(unitInVectors));
assert(isnumeric(unitOutVectors));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(isequal(size(angles),[Nvertices-1 1]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));

% Check variable values
assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

%% DEMO case: Random polytope
figNum = 10003;
titleString = sprintf('DEMO case: Random polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Set up polytopes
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


bounding_box = [0,0, 1,1];
trim_polytopes = fcn_MapGen_polytopesDeleteByAABB(polytopes,bounding_box,-1);

% Pick a random polytope
Npolys = length(trim_polytopes);
rand_poly = 1+floor(rand*Npolys);
shrinker = trim_polytopes(rand_poly);

% Call the function
[angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(shrinker.vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(angles));
assert(isnumeric(unitInVectors));
assert(isnumeric(unitOutVectors));

% Check variable sizes
Nvertices = length(shrinker.vertices(:,1));
assert(isequal(size(angles),[Nvertices-1 1]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));

% Check variable values
assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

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

vertices = [0 0; 2 0; 2 1; 0 1; 0 0];
byName = cell(1,3);     % all outputs
byPosition = cell(1,3);

% The same random numbers for each call, for functions that use them
rng(1);
[byName{:}] = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=figNum);
NobjectsByName = numel(findobj(figHandle));

clf(figHandle);
rng(1);
[byPosition{:}] = fcn_MapGen_polytopeFindVertexAngles(vertices, figNum);
assert(isequaln(byPosition,byName));
assert(isequal(numel(findobj(figHandle)),NobjectsByName));
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

% The same without a figure, and in fast mode
for thisFigNum = {[],-1}
    rng(1);
    [byName{:}] = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=thisFigNum{1});
    rng(1);
    [byPosition{:}] = fcn_MapGen_polytopeFindVertexAngles(vertices, thisFigNum{1});
    assert(isequaln(byPosition,byName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 2 1; 0 1; 0 0];
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopeFindVertexAngles(vertices, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeFindVertexAngles:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: angles are real numbers, and right in both directions
figNum = 20003;
titleString = sprintf('TEST case: angles are real numbers, and right in both directions');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% An L shape, turned by many amounts. Rounding made about a fifth of such
% right angles complex numbers before
Lshape = [0 0; 2 0; 2 1; 1 1; 1 2; 0 2; 0 0];
outsideAngles = [90; 90; 90; -90; 90; 90]*pi/180; % the inward corner turns to the right
for turn = linspace(0,2*pi,1000)
    vertices = Lshape*[cos(turn) sin(turn); -sin(turn) cos(turn)];
    angles = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=-1);
    assert(isreal(angles) && max(abs(angles-outsideAngles))<1e-9);
    clockwiseAngles = fcn_MapGen_polytopeFindVertexAngles(flipud(vertices), FigNum=-1);
    assert(isreal(clockwiseAngles) && max(abs(clockwiseAngles+outsideAngles([1 6:-1:2])))<1e-9);
end

% An outline that goes out and straight back turns by 180 degrees at both ends
angles = fcn_MapGen_polytopeFindVertexAngles([0 0; 2 0; 1 0; 0 0], FigNum=-1);
assert(max(abs(angles-[pi; pi; 0]))<1e-12);

% A point that repeats has no angle
assert(all(isnan(fcn_MapGen_polytopeFindVertexAngles([1 1; 1 1; 1 1], FigNum=-1))));

%% TEST case: the plot shows the inside angles in both directions
figNum = 20004;
titleString = sprintf('TEST case: the plot shows the inside angles in both directions');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

Lshape = [0 0; 2 0; 2 1; 1 1; 1 2; 0 2; 0 0];
for vertices = {Lshape, flipud(Lshape)}
    fcn_MapGen_polytopeFindVertexAngles(vertices{1}, FigNum=figNum);
    labels = findobj(figHandle,'Type','text');
    assert(isequal(sort({labels.String}),sort({'90 deg','90 deg','90 deg','270 deg','90 deg','90 deg'})));
end

%% TEST case: inputs that are refused
figNum = 20005;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badVertices = {[]; 'text'; {0 0; 1 1}; [0 0 0; 1 0 0; 0 1 0; 0 0 0]; [1 2]};
for ith_case = 1:numel(badVertices)
    errorID = '';
    try
        fcn_MapGen_polytopeFindVertexAngles(badVertices{ith_case});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeFindVertexAngles:badVertices'), 'case %.0f: error ID "%s"', ith_case, errorID);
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

vertices = [0 0; 1 0; 1 1; 0 1; 0 0];

% Call the function
[angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=[]);

% Check variable types
assert(isnumeric(angles));
assert(isnumeric(unitInVectors));
assert(isnumeric(unitOutVectors));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(isequal(size(angles),[Nvertices-1 1]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));

% Check variable values
assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0];

% Call the function
[angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=-1);

% Check variable types
assert(isnumeric(angles));
assert(isnumeric(unitInVectors));
assert(isnumeric(unitOutVectors));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(isequal(size(angles),[Nvertices-1 1]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));
assert(isequal(size(unitInVectors),[Nvertices-1 2]));

% Check variable values
assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0];

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(vertices, FigNum=-1);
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
  