% script_test_fcn_MapGen_statsConvexHullOverlapRatio
% Tests: fcn_MapGen_statsConvexHullOverlapRatio
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2024_02_28 by Steve Harnett
% - first write of script
% 
% 2025_04_16 by Steve Harnett
% - remove dependence on test fixture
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
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed
% - Added TEST cases 20004 and 20005: three polytopes with a plot (it was
%   % BUG case 90001), and one polytope (B028)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases, up to figure 20007: see the titles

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

%% DEMO case: basic polytope case, convex obstacles
figNum = 10001;
titleString = sprintf('DEMO case: basic polytope case, convex obstacles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes(1).vertices = [0 0; 10 0; 10 1; 0 1; 0 0];
polytopes(2).vertices = polytopes(1).vertices+[8,0];
is_nonconvex = 0;
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes,(is_nonconvex),(-1));

% Call the function
[convexHullOverlapRatio, areaOverlap, areaOccupied] = ...
    fcn_MapGen_statsConvexHullOverlapRatio( polytopes, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(convexHullOverlapRatio));
assert(isnumeric(areaOverlap));
assert(isnumeric(areaOccupied));

% Check variable sizes
assert(isequal(size(convexHullOverlapRatio),[1 1]));
assert(isequal(size(areaOverlap),[1 1]));
assert(isequal(size(areaOccupied),[1 1]));

% Check variable values
assert(isequal(0.1000            ,round(convexHullOverlapRatio,4)))
assert(isequal(2                 ,round(areaOverlap,4)))
assert(isequal(20                ,round(areaOccupied,4)))

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: more complicated demo, non-convex obstacles
figNum = 10002;
titleString = sprintf('DEMO case: more complicated demo, non-convex obstacles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes(1).vertices = [0 0; 5 0; 7, 0.5; 5 1; 0 1; 0 0];
polytopes(2).vertices = [6 0; 10 0; 10 1; 6 1; 8 0.5; 6 0];
is_nonconvex = 1;
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes,(is_nonconvex),(-1));

% Call the function
[convexHullOverlapRatio, areaOverlap, areaOccupied] = ...
    fcn_MapGen_statsConvexHullOverlapRatio( polytopes, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(convexHullOverlapRatio));
assert(isnumeric(areaOverlap));
assert(isnumeric(areaOccupied));

% Check variable sizes
assert(isequal(size(convexHullOverlapRatio),[1 1]));
assert(isequal(size(areaOverlap),[1 1]));
assert(isequal(size(areaOccupied),[1 1]));

% Check variable values
assert(isequal(0.0278            ,round(convexHullOverlapRatio,4)))
assert(isequal(0.25              ,round(areaOverlap,4)))
assert(isequal(9                 ,round(areaOccupied,4)))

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
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');


%% TEST case: the older form, with the options by position, gives the same
figNum = 20001;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes
polytopes(1).vertices = [0 0; 10 0; 10 1; 0 1; 0 0];
polytopes(2).vertices = polytopes(1).vertices+[8,0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);
clear byName byNameFast byPosition byPositionFast
rng(1); % the same random numbers for each call
[byName{1:3}] = fcn_MapGen_statsConvexHullOverlapRatio(polytopes, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:3}] = fcn_MapGen_statsConvexHullOverlapRatio(polytopes, figNum);
rng(1);
[byNameFast{1:3}] = fcn_MapGen_statsConvexHullOverlapRatio(polytopes, FigNum=-1);
rng(1);
[byPositionFast{1:3}] = fcn_MapGen_statsConvexHullOverlapRatio(polytopes, -1);
assert(isequaln(byPosition,byName));
assert(isequaln(byNameFast,byName));
assert(isequaln(byPositionFast,byName));

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 10 0; 10 1; 0 1; 0 0];
polytopes(2).vertices = polytopes(1).vertices+[8,0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_statsConvexHullOverlapRatio(polytopes, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:statsConvexHullOverlapRatio:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: inputs that are not allowed are errors
figNum = 20003;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

clear polytopes
polytopes(1).vertices = [0 0; 10 0; 10 1; 0 1; 0 0];
polytopes(2).vertices = polytopes(1).vertices+[8,0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);
badCalls = {
    {5}, 'badPolytopes'; % not a structure
    {[]}, 'badPolytopes'; % nothing
    {rmfield(polytopes,'area')}, 'badPolytopes'; % no areas
    };
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_statsConvexHullOverlapRatio(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:statsConvexHullOverlapRatio:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: three polytopes are plotted with all their overlaps (B028)
figNum = 20004;
titleString = sprintf('TEST case: three polytopes are plotted with all their overlaps');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Three bars of 10 x 1, each 8 to the right of the one before: the first
% overlaps the second by 2 x 1, the second the third too, the first and the
% third do not touch
clear polytopes
for ith_poly = 1:3
    polytopes(ith_poly).vertices = [0 0; 10 0; 10 1; 0 1; 0 0] + [8 0]*ith_poly;
end
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);
[convexHullOverlapRatio, areaOverlap, areaOccupied] = fcn_MapGen_statsConvexHullOverlapRatio(polytopes, FigNum=figNum);
assert(abs(areaOverlap-4)<1e-9);
assert(abs(areaOccupied-30)<1e-9);
assert(abs(convexHullOverlapRatio-4/30)<1e-9);

% Drawn: 3 hulls and 3 overlaps, and the red ones cover the overlaps
% (findall, since most of them are kept out of the legend and of findobj)
drawnShapes = findall(figHandle,'Type','polygon');
assert(isequal(numel(drawnShapes),6));
isRed = arrayfun(@(h) isequal(h.FaceColor,[1 0 0]), drawnShapes);
assert(isequal(sum(isRed),3));
assert(abs(sum(arrayfun(@(h) area(h.Shape), drawnShapes(isRed)))-4)<1e-9);

%% TEST case: one polytope has no overlap (B028)
figNum = 20005;
titleString = sprintf('TEST case: one polytope has no overlap');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes
polytopes(1).vertices = [0 0; 10 0; 10 1; 0 1; 0 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);
for thisFigNum = {figNum, [], -1}
    [convexHullOverlapRatio, areaOverlap, areaOccupied] = fcn_MapGen_statsConvexHullOverlapRatio(polytopes, FigNum=thisFigNum{1});
    assert(isequal([convexHullOverlapRatio areaOverlap],[0 0]));
    assert(abs(areaOccupied-10)<1e-9);
end
assert(isscalar(findall(figHandle,'Type','polygon')));

%% TEST case: a matrix of polytopes, vanished ones, and an empty map
figNum = 20006;
titleString = sprintf('TEST case: a matrix of polytopes, vanished ones, and an empty map');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Four squares, of which the first two overlap by a quarter
makeSquare = @(x,y) fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[x y; x+1 y; x+1 y+1; x y+1; x y]), 0, -1);
polytopes = [makeSquare(0,0) makeSquare(5,5); makeSquare(0.5,0.5) makeSquare(9,9)];
for ith_size = 1:2
    [ratio, areaOverlap, areaOccupied] = fcn_MapGen_statsConvexHullOverlapRatio(polytopes);
    assert(abs(areaOverlap-0.25) < 1e-12 && abs(areaOccupied-4) < 1e-12 && abs(ratio-0.0625) < 1e-12);
    % Again, with one that shrank to nothing
    vanished = makeSquare(0,0);
    vanished.vertices = nan(4,2); vanished.xv = nan(1,3); vanished.yv = nan(1,3); vanished.area = 0;
    polytopes = [polytopes(:)' vanished];
end
[ratio, areaOverlap, areaOccupied] = fcn_MapGen_statsConvexHullOverlapRatio(polytopes([]), FigNum=figNum);
assert(isequal([ratio areaOverlap areaOccupied],[0 0 0]));

%% TEST case: where three hulls overlap, each pair counts
figNum = 20007;
titleString = sprintf('TEST case: where three hulls overlap, each pair counts');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

square = fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[0 0; 1 0; 1 1; 0 1; 0 0]), 0, -1);
[ratio, areaOverlap] = fcn_MapGen_statsConvexHullOverlapRatio([square square square]);
assert(abs(areaOverlap-3) < 1e-12 && abs(ratio-1) < 1e-12);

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

polytopes(1).vertices = [0 0; 5 0; 7, 0.5; 5 1; 0 1; 0 0];
polytopes(2).vertices = [6 0; 10 0; 10 1; 6 1; 8 0.5; 6 0];
is_nonconvex = 1;
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes,(is_nonconvex),(-1));

% Call the function
[convexHullOverlapRatio, areaOverlap, areaOccupied] = ...
    fcn_MapGen_statsConvexHullOverlapRatio( polytopes, ([]));

% Check variable types
assert(isnumeric(convexHullOverlapRatio));
assert(isnumeric(areaOverlap));
assert(isnumeric(areaOccupied));

% Check variable sizes
assert(isequal(size(convexHullOverlapRatio),[1 1]));
assert(isequal(size(areaOverlap),[1 1]));
assert(isequal(size(areaOccupied),[1 1]));

% Check variable values
assert(isequal(0.0278            ,round(convexHullOverlapRatio,4)))
assert(isequal(0.25              ,round(areaOverlap,4)))
assert(isequal(9                 ,round(areaOccupied,4)))

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

polytopes(1).vertices = [0 0; 5 0; 7, 0.5; 5 1; 0 1; 0 0];
polytopes(2).vertices = [6 0; 10 0; 10 1; 6 1; 8 0.5; 6 0];
is_nonconvex = 1;
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes,(is_nonconvex),(-1));

% Call the function
[convexHullOverlapRatio, areaOverlap, areaOccupied] = ...
    fcn_MapGen_statsConvexHullOverlapRatio( polytopes, (-1));

% Check variable types
assert(isnumeric(convexHullOverlapRatio));
assert(isnumeric(areaOverlap));
assert(isnumeric(areaOccupied));

% Check variable sizes
assert(isequal(size(convexHullOverlapRatio),[1 1]));
assert(isequal(size(areaOverlap),[1 1]));
assert(isequal(size(areaOccupied),[1 1]));

% Check variable values
assert(isequal(0.0278            ,round(convexHullOverlapRatio,4)))
assert(isequal(0.25              ,round(areaOverlap,4)))
assert(isequal(9                 ,round(areaOccupied,4)))

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 10 0; 10 1; 0 1; 0 0];
polytopes(2).vertices = polytopes(1).vertices+[8,0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 0, -1);

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    ratio = fcn_MapGen_statsConvexHullOverlapRatio(polytopes, FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    ratio = fcn_MapGen_statsConvexHullOverlapRatio(polytopes, FigNum=-1);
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
