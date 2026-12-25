% script_test_fcn_MapGen_polytopeCentroidAndArea
% Tests: fcn_MapGen_polytopeCentroidAndArea
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_07_02 by Sean Brennan, sbrennan@psu.edu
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
% - Added TEST cases 20001 and 20002: corners listed clockwise, and
%   % polytopes with no area (B016)
% - Added TEST case 20003: a polytope far from the origin (B020)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Calls use the new form, with FigNum=
% - Added TEST cases 20004 to 20006: the older form, both forms at once, and
%   % refused inputs. Checks each case's own figure, not gcf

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

x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];

% The call, exactly as you would type it:
%   [x,y]  - the corners, defined above, with the first one repeated at the end
%   FigNum - the figure to plot into (omit it for no plot)
[centroid,area] = fcn_MapGen_polytopeCentroidAndArea([x,y],FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(centroid));
assert(isnumeric(area));

% Check variable sizes
assert(isequal(size(centroid),[1 2])); 
assert(isequal(size(area),[1 1])); 

% Check variable values
assert(isequal(round(centroid,4),[-0.1462,-0.2222]));
assert(isequal(round(area,4),28.5));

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

%% TEST case: the order of the corners does not matter (B016)
figNum = 20001;
titleString = sprintf('TEST case: the order of the corners does not matter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% An L-shape made of two rectangles: 4 x 1 with its center at (2,0.5), and
% 1 x 2 with its center at (0.5,2). By hand, the area is 4 + 2 = 6 and the
% center is (4*[2 0.5] + 2*[0.5 2])/6 = [1.5 1]
counterClockwise = [0 0; 4 0; 4 1; 1 1; 1 3; 0 3; 0 0];
[centroid,area] = fcn_MapGen_polytopeCentroidAndArea(counterClockwise, FigNum=-1);
assert(max(abs(centroid-[1.5 1]))<1e-12);
assert(abs(area-6)<1e-12);

[centroid,area] = fcn_MapGen_polytopeCentroidAndArea(flipud(counterClockwise), FigNum=-1);
assert(max(abs(centroid-[1.5 1]))<1e-12);
assert(abs(area-6)<1e-12);

%% TEST case: with no area, the centroid is the average of the corners
figNum = 20002;
titleString = sprintf('TEST case: with no area, the centroid is the average of the corners');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% One repeated point
[centroid,area] = fcn_MapGen_polytopeCentroidAndArea([2 3; 2 3; 2 3; 2 3], FigNum=-1);
assert(isequal(centroid,[2 3]));
assert(isequal(area,0));

% Corners along a line, in both directions. Rounding may give these a tiny
% area, positive or negative, which must not be divided by
alongLine = [0.1 0.1; 0.3 0.7; 0.7 1.9; 0.1 0.1];
for scaleFactor = [1/3 1 7 1000/3]
    for vertices = {alongLine, flipud(alongLine)}
        lineVertices = vertices{1}*scaleFactor;
        [centroid,area] = fcn_MapGen_polytopeCentroidAndArea(lineVertices, FigNum=-1);
        assert(max(abs(centroid-mean(lineVertices(1:end-1,:),1)))<1e-12*scaleFactor);
        assert(area<1e-12*scaleFactor^2);
    end
end

%% TEST case: a polytope far from the origin (B020)
figNum = 20003;
titleString = sprintf('TEST case: a polytope far from the origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The L-shape of case 20001, made smaller, and moved as far as coordinates in
% UTM meters are. The coordinates themselves are exact to about 1e-9 there
farAway = [450000.123 4500000.457];
scaleFactor = 0.03;
lShape = scaleFactor*[0 0; 4 0; 4 1; 1 1; 1 3; 0 3; 0 0];
for vertices = {lShape, flipud(lShape)}
    [centroid,area] = fcn_MapGen_polytopeCentroidAndArea(vertices{1}+farAway, FigNum=-1);
    assert(max(abs(centroid-(scaleFactor*[1.5 1]+farAway)))<1e-8);
    assert(abs(area-6*scaleFactor^2)<1e-8);
end

% A line far away still counts as a line
alongLine = [0.1 0.1; 0.3 0.7; 0.7 1.9; 0.1 0.1];
[centroid,area] = fcn_MapGen_polytopeCentroidAndArea(alongLine+farAway, FigNum=-1);
assert(max(abs(centroid-([1.1 2.7]/3+farAway)))<1e-8);
assert(area<1e-8);


%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20004;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 0; 2 1; 0 1; 0 0];
byName = cell(1,2);     % all outputs
byPosition = cell(1,2);

% The same random numbers for each call, for functions that use them
rng(1);
[byName{:}] = fcn_MapGen_polytopeCentroidAndArea(vertices, FigNum=figNum);
NobjectsByName = numel(findobj(figHandle));

clf(figHandle);
rng(1);
[byPosition{:}] = fcn_MapGen_polytopeCentroidAndArea(vertices, figNum);
assert(isequaln(byPosition,byName));
assert(isequal(numel(findobj(figHandle)),NobjectsByName));
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

% The same without a figure, and in fast mode
for thisFigNum = {[],-1}
    rng(1);
    [byName{:}] = fcn_MapGen_polytopeCentroidAndArea(vertices, FigNum=thisFigNum{1});
    rng(1);
    [byPosition{:}] = fcn_MapGen_polytopeCentroidAndArea(vertices, thisFigNum{1});
    assert(isequaln(byPosition,byName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20005;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 2 1; 0 1; 0 0];
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopeCentroidAndArea(vertices, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeCentroidAndArea:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20006;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vertices = [0 0; 2 0; 2 1; 0 1; 0 0];
goodInputs = {vertices};

% Input 1: vertices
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
    theseInputs{1} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeCentroidAndArea(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeCentroidAndArea:badVertices'), 'case %.0f: error ID "%s"', ith_case, errorID);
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

x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];

% Call the function
[centroid,area] = fcn_MapGen_polytopeCentroidAndArea([x,y], FigNum=[]);

% Check variable types
assert(isnumeric(centroid));
assert(isnumeric(area));

% Check variable sizes
assert(isequal(size(centroid),[1 2])); 
assert(isequal(size(area),[1 1])); 

% Check variable values
assert(isequal(round(centroid,4),[-0.1462,-0.2222]));
assert(isequal(round(area,4),28.5));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];

% Call the function
[centroid,area] = fcn_MapGen_polytopeCentroidAndArea([x,y], FigNum=-1);

% Check variable types
assert(isnumeric(centroid));
assert(isnumeric(area));

% Check variable sizes
assert(isequal(size(centroid),[1 2])); 
assert(isequal(size(area),[1 1])); 

% Check variable values
assert(isequal(round(centroid,4),[-0.1462,-0.2222]));
assert(isequal(round(area,4),28.5));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [centroid,area] = fcn_MapGen_polytopeCentroidAndArea([x,y], FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [centroid,area] = fcn_MapGen_polytopeCentroidAndArea([x,y], FigNum=-1);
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