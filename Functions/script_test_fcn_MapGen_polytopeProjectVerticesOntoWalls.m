% script_test_fcn_MapGen_polytopeProjectVerticesOntoWalls
% Tests: fcn_MapGen_polytopeProjectVerticesOntoWalls
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_08_03 by Sean Brennan, sbrennan@psu.edu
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
% - Added TEST cases 20001 to 20003: the older form, both forms at once, and
%   % refused inputs. Checks each case's own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20004 20005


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

%% DEMO case: self-intersection
figNum = 10001;
titleString = sprintf('DEMO case: self-intersection');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];
verticesIncludingSelfIntersections = fcn_MapGen_polytopeFindSelfIntersections(...
    vertices, -1);

interiorPoint = [0.5 0.5];

% The call, exactly as you would type it:
%   interiorPoint   - a point inside the walls, [x y]
%   2nd input       - the points to project onto the walls
%   3rd, 4th inputs - where each wall starts, and where it ends
%   FigNum          - the figure to plot into (omit it for no plot)
[projectedPoints] = ...
    fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
    interiorPoint,...
    verticesIncludingSelfIntersections,...
    verticesIncludingSelfIntersections(1:end-1,:),...
    verticesIncludingSelfIntersections(2:end,:),...
    FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(projectedPoints));

% Check variable sizes
Nvertices = length(verticesIncludingSelfIntersections(:,1));
assert(size(projectedPoints,1)==Nvertices);
assert(size(projectedPoints,2)==2);

% Check variable values
assert(isequal(round(projectedPoints,4),round(...
    [...
    0         0
    0         0
    1.0000         0
    0.7500    0.7500
    0.6667    1.0000
    0.6667    1.0000
    0.5000    1.0000
    0    1.0000
    ]...
    ,4)));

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

interiorPoint = [0.5 0.5];
vertices = [2 2; -1 2; -1 -1; 2 -1; 0.6 0.6; 2 2];
wall_start = [0 0; 1 0; 1 1; 0 1]; % the walls of a square
wall_end = [1 0; 1 1; 0 1; 0 0];
byName = cell(1,1);     % all outputs
byPosition = cell(1,1);

% The same random numbers for each call, for functions that use them
rng(1);
[byName{:}] = fcn_MapGen_polytopeProjectVerticesOntoWalls(interiorPoint, vertices, wall_start, wall_end, FigNum=figNum);
NobjectsByName = numel(findobj(figHandle));

clf(figHandle);
rng(1);
[byPosition{:}] = fcn_MapGen_polytopeProjectVerticesOntoWalls(interiorPoint, vertices, wall_start, wall_end, figNum);
assert(isequaln(byPosition,byName));
assert(isequal(numel(findobj(figHandle)),NobjectsByName));
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

% The same without a figure, and in fast mode
for thisFigNum = {[],-1}
    rng(1);
    [byName{:}] = fcn_MapGen_polytopeProjectVerticesOntoWalls(interiorPoint, vertices, wall_start, wall_end, FigNum=thisFigNum{1});
    rng(1);
    [byPosition{:}] = fcn_MapGen_polytopeProjectVerticesOntoWalls(interiorPoint, vertices, wall_start, wall_end, thisFigNum{1});
    assert(isequaln(byPosition,byName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

interiorPoint = [0.5 0.5];
vertices = [2 2; -1 2; -1 -1; 2 -1; 0.6 0.6; 2 2];
wall_start = [0 0; 1 0; 1 1; 0 1]; % the walls of a square
wall_end = [1 0; 1 1; 0 1; 0 0];
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopeProjectVerticesOntoWalls(interiorPoint, vertices, wall_start, wall_end, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeProjectVerticesOntoWalls:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20003;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

interiorPoint = [0.5 0.5];
vertices = [2 2; -1 2; -1 -1; 2 -1; 0.6 0.6; 2 2];
wall_start = [0 0; 1 0; 1 1; 0 1]; % the walls of a square
wall_end = [1 0; 1 1; 0 1; 0 0];
goodInputs = {interiorPoint, vertices, wall_start, wall_end};

% Input 1: interiorPoint
badValues = {
    [0 0; 1 1];  % two points
    [1 2 3];     % three numbers
    [NaN 0];     % a NaN
    [];          % nothing
    'ab'         % text
    };
for ith_case = 1:numel(badValues)
    theseInputs = goodInputs;
    theseInputs{1} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeProjectVerticesOntoWalls(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeProjectVerticesOntoWalls:badInteriorPoint'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Input 2: vertices
badValues = {
    'text';                       % text
    {1 2};                        % a cell array
    [];                           % nothing
    [1 2 3];                      % three columns
    [0 0; NaN 1];                 % a NaN
    true(3,2);                    % true and false
    cat(3,[0 0; 1 1],[0 0; 1 1])  % two matrices, stacked
    };
for ith_case = 1:numel(badValues)
    theseInputs = goodInputs;
    theseInputs{2} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeProjectVerticesOntoWalls(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeProjectVerticesOntoWalls:badVertices'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Input 3: wall_start
badValues = {
    'text';                       % text
    {1 2};                        % a cell array
    [];                           % nothing
    [1 2 3];                      % three columns
    [0 0; NaN 1];                 % a NaN
    true(3,2);                    % true and false
    cat(3,[0 0; 1 1],[0 0; 1 1])  % two matrices, stacked
    };
for ith_case = 1:numel(badValues)
    theseInputs = goodInputs;
    theseInputs{3} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeProjectVerticesOntoWalls(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeProjectVerticesOntoWalls:badWallStart'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Input 4: wall_end
badValues = {
    [1 0; 1 1; 0 1];       % one wall fewer than wall_start
    ones(4,3);             % three columns
    [1 0; 1 1; 0 1; NaN 0]; % a NaN
    [];                    % nothing
    'text'                 % text
    };
for ith_case = 1:numel(badValues)
    theseInputs = goodInputs;
    theseInputs{4} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeProjectVerticesOntoWalls(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeProjectVerticesOntoWalls:badWallEnd'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

%% TEST case: the size and place of the walls do not matter
figNum = 20004;
titleString = sprintf('TEST case: the size and place of the walls do not matter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

square = [0 0; 1 0; 1 1; 0 1; 0 0];
interiorPoint = [0.5 0.5];
vertices = [2 0.5; 1.5 1; 0.5 3; -1 0; 0.2 -4];
expectedPoints = fcn_MapGen_polytopeProjectVerticesOntoWalls(interiorPoint, vertices, square(1:4,:), square(2:5,:));
% By hand: straight up hits the middle of the top wall
assert(any(max(abs(expectedPoints-[0.5 1]),[],2)<1e-12));
% All of them are on the walls
assert(all(min(abs([expectedPoints expectedPoints-1]),[],2)<1e-12));
for thisCase = {1e-9 [0 0]; 1e-6 [0 0]; 1e6 [0 0]; 100 [5e5 4e6]}'
    walls = square*thisCase{1}+thisCase{2};
    projectedPoints = fcn_MapGen_polytopeProjectVerticesOntoWalls(interiorPoint*thisCase{1}+thisCase{2}, vertices*thisCase{1}+thisCase{2}, walls(1:4,:), walls(2:5,:));
    assert(max(abs((projectedPoints-thisCase{2})/thisCase{1}-expectedPoints),[],'all')<1e-9, 'size %g', thisCase{1});
end

%% TEST case: a vertex at the interior point, and whole-number classes
figNum = 20005;
titleString = sprintf('TEST case: a vertex at the interior point, and whole-number classes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The last wall is a single point; with the vertex at the interior point,
% this stopped
wall_start = [0 0; 1 0; 1 1; 0 1; 3 3];
wall_end   = [1 0; 1 1; 0 1; 0 0; 3 3];
projectedPoints = fcn_MapGen_polytopeProjectVerticesOntoWalls([0.5 0.5], [0.5 0.5; 2 0.5], wall_start, wall_end);
assert(isequal(sortrows(projectedPoints),[0.5 0.5; 1 0.5]));

projectedPoints = fcn_MapGen_polytopeProjectVerticesOntoWalls(uint8([2 2]), uint8([0 2; 5 2]), uint8(4*wall_start(1:4,:)), uint8(4*wall_end(1:4,:)));
assert(isequal(sortrows(projectedPoints),[0 2; 4 2]));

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

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];
verticesIncludingSelfIntersections = fcn_MapGen_polytopeFindSelfIntersections(...
    vertices, -1);

interiorPoint = [0.5 0.5];

% Call the function
[projectedPoints] = ...
    fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
    interiorPoint,...
    verticesIncludingSelfIntersections,...
    verticesIncludingSelfIntersections(1:end-1,:),...
    verticesIncludingSelfIntersections(2:end,:),...
    FigNum=[]);

% Check variable types
assert(isnumeric(projectedPoints));

% Check variable sizes
Nvertices = length(verticesIncludingSelfIntersections(:,1));
assert(size(projectedPoints,1)==Nvertices);
assert(size(projectedPoints,2)==2);

% Check variable values
assert(isequal(round(projectedPoints,4),round(...
    [...
    0         0
    0         0
    1.0000         0
    0.7500    0.7500
    0.6667    1.0000
    0.6667    1.0000
    0.5000    1.0000
    0    1.0000
    ]...
    ,4)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];
verticesIncludingSelfIntersections = fcn_MapGen_polytopeFindSelfIntersections(...
    vertices, -1);

interiorPoint = [0.5 0.5];

% Call the function
[projectedPoints] = ...
    fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
    interiorPoint,...
    verticesIncludingSelfIntersections,...
    verticesIncludingSelfIntersections(1:end-1,:),...
    verticesIncludingSelfIntersections(2:end,:),...
    FigNum=-1);

% Check variable types
assert(isnumeric(projectedPoints));

% Check variable sizes
Nvertices = length(verticesIncludingSelfIntersections(:,1));
assert(size(projectedPoints,1)==Nvertices);
assert(size(projectedPoints,2)==2);

% Check variable values
assert(isequal(round(projectedPoints,4),round(...
    [...
    0         0
    0         0
    1.0000         0
    0.7500    0.7500
    0.6667    1.0000
    0.6667    1.0000
    0.5000    1.0000
    0    1.0000
    ]...
    ,4)));


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];
verticesIncludingSelfIntersections = fcn_MapGen_polytopeFindSelfIntersections(...
    vertices, -1);

interiorPoint = [0.5 0.5];

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [projectedPoints] = ...
        fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
        interiorPoint,...
        verticesIncludingSelfIntersections,...
        verticesIncludingSelfIntersections(1:end-1,:),...
        verticesIncludingSelfIntersections(2:end,:),...
        FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [projectedPoints] = ...
        fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
        interiorPoint,...
        verticesIncludingSelfIntersections,...
        verticesIncludingSelfIntersections(1:end-1,:),...
        verticesIncludingSelfIntersections(2:end,:),...
        FigNum=-1);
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

%% BUG cases go here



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