% script_test_fcn_MapGen_plotPolytopes
% Tests function: fcn_MapGen_plotPolytopes

% REVISION HISTORY:
% 
% 2021_06_07 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan.
% 
% 2023_02_22 by Sean Brennan, sbrennan@psu.edu
% - better examples
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST case 20001: plots into figNum even when another figure is
%   % current (W007, MUST 11)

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

%% DEMO case: basic plotting demo
figNum = 10001;
titleString = sprintf('DEMO case: basic plotting demo');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

plotFormat.LineWidth = 3;
plotFormat.MarkerSize = 10;
plotFormat.LineStyle = '-';

fillFormat = [];

% Call the function
h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat),(fillFormat),(figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(ishandle(h_plot));

% Check variable sizes
assert(size(h_plot,1)==1);
assert(size(h_plot,2)==1);

% Check variable values
assert(isequal(h_plot.Parent.Parent.Number, figNum));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: advanced example
figNum = 10002;
titleString = sprintf('DEMO case: advanced example');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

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

plotFormat.LineWidth = 3;
plotFormat.MarkerSize = 10;
plotFormat.LineStyle = '-';
plotFormat.Color = [0.5 0 0];

fillFormat = [];

% Call the function
h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat),(fillFormat),(figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(ishandle(h_plot));

% Check variable sizes
assert(size(h_plot,1)==1);
assert(size(h_plot,2)==1);

% Check variable values
assert(isequal(h_plot.Parent.Parent.Number, figNum));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: advanced example with fill
figNum = 10003;
titleString = sprintf('DEMO case: advanced example with fill');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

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

plotFormat.LineWidth = 3;
plotFormat.MarkerSize = 10;
plotFormat.LineStyle = '-';
plotFormat.Color = [0 0 0];

fillFormat = [1 0 0 0 0.5];

% Call the function
h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat),(fillFormat),(figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(ishandle(h_plot));

% Check variable sizes
assert(size(h_plot,1)==1);
assert(size(h_plot,2)==1);

% Check variable values
assert(isequal(h_plot.Parent.Parent.Number, figNum));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% DEMO case: advanced example with fill and overlap
figNum = 10004;
titleString = sprintf('DEMO case: advanced example with fill and overlap');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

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

seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [101 200];
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[polytopes2] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));

plotFormat.LineWidth = 3;
plotFormat.MarkerSize = 10;
plotFormat.LineStyle = '-';
plotFormat.Color = [0 0 0];

fillFormat = [1 0 0 0 0.5];

% Call the function once
h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat),(fillFormat),(figNum));

% Call it again
fillFormat = [0 0 0 0 0];
fcn_MapGen_plotPolytopes(polytopes2, ('g-'),(fillFormat),(figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(ishandle(h_plot));

% Check variable sizes
assert(size(h_plot,1)==1);
assert(size(h_plot,2)==1);

% Check variable values
assert(isequal(h_plot.Parent.Parent.Number, figNum));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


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

%% TEST case: plots into figNum even when another figure is current
% The function names the axes of figure figNum by their handle (MUST 11),
% so another figure that is current when it is called stays empty.
figNum = 20001;
titleString = sprintf('TEST case: plots into figNum even when another figure is current');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;
otherFigNum = 20002;
otherFigHandle = figure(otherFigNum); clf; % for automatic testing only: makes another figure current

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% Call the function
h_plot = fcn_MapGen_plotPolytopes(polytopes, ('r'),([]),(figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(ishandle(h_plot));

% Check variable values: the line is in figNum, and the other figure has
% no lines
assert(isequal(h_plot.Parent.Parent.Number, figNum));
assert(isempty(findobj(otherFigHandle,'Type','line')));
close(otherFigHandle);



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
fprintf(1,'Figure: 8XXXXXX: FAST mode cases (NONE for plotting!)\n');

% %% Basic example - NO FIGURE
% figNum = 80001;
% fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
% figure(figNum); close(figNum);
% 
% vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];
% verticesIncludingSelfIntersections = fcn_MapGen_polytopeFindSelfIntersections(...
%     vertices, -1);
% 
% interiorPoint = [0.5 0.5];
% 
% % Call the function
% [projectedPoints] = ...
%     fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
%     interiorPoint,...
%     verticesIncludingSelfIntersections,...
%     verticesIncludingSelfIntersections(1:end-1,:),...
%     verticesIncludingSelfIntersections(2:end,:),...
%     ([]));
% 
% % Check variable types
% assert(isnumeric(projectedPoints));
% 
% % Check variable sizes
% Nvertices = length(verticesIncludingSelfIntersections(:,1));
% assert(size(projectedPoints,1)==Nvertices);
% assert(size(projectedPoints,2)==2);
% 
% % Check variable values
% assert(isequal(round(projectedPoints,4),round(...
%     [...
%     0         0
%     0         0
%     1.0000         0
%     0.7500    0.7500
%     0.6667    1.0000
%     0.6667    1.0000
%     0.5000    1.0000
%     0    1.0000
%     ]...
%     ,4)));
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% 
% %% Basic fast mode - NO FIGURE, FAST MODE
% figNum = 80002;
% fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
% figure(figNum); close(figNum);
% 
% vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];
% verticesIncludingSelfIntersections = fcn_MapGen_polytopeFindSelfIntersections(...
%     vertices, -1);
% 
% interiorPoint = [0.5 0.5];
% 
% % Call the function
% [projectedPoints] = ...
%     fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
%     interiorPoint,...
%     verticesIncludingSelfIntersections,...
%     verticesIncludingSelfIntersections(1:end-1,:),...
%     verticesIncludingSelfIntersections(2:end,:),...
%     (-1));
% 
% % Check variable types
% assert(isnumeric(projectedPoints));
% 
% % Check variable sizes
% Nvertices = length(verticesIncludingSelfIntersections(:,1));
% assert(size(projectedPoints,1)==Nvertices);
% assert(size(projectedPoints,2)==2);
% 
% % Check variable values
% assert(isequal(round(projectedPoints,4),round(...
%     [...
%     0         0
%     0         0
%     1.0000         0
%     0.7500    0.7500
%     0.6667    1.0000
%     0.6667    1.0000
%     0.5000    1.0000
%     0    1.0000
%     ]...
%     ,4)));
% 
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% 
% %% Compare speeds of pre-calculation versus post-calculation versus a fast variant
% figNum = 80003;
% fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
% figure(figNum);
% close(figNum);
% 
% vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];
% verticesIncludingSelfIntersections = fcn_MapGen_polytopeFindSelfIntersections(...
%     vertices, -1);
% 
% interiorPoint = [0.5 0.5];
% 
% Niterations = 100;
% 
% % Do calculation without pre-calculation
% tic;
% for ith_test = 1:Niterations
%     % Call the function
%     [projectedPoints] = ...
%         fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
%         interiorPoint,...
%         verticesIncludingSelfIntersections,...
%         verticesIncludingSelfIntersections(1:end-1,:),...
%         verticesIncludingSelfIntersections(2:end,:),...
%         ([]));
% end
% slow_method = toc;
% 
% % Do calculation with pre-calculation, FAST_MODE on
% tic;
% for ith_test = 1:Niterations
%     % Call the function
%     [projectedPoints] = ...
%         fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
%         interiorPoint,...
%         verticesIncludingSelfIntersections,...
%         verticesIncludingSelfIntersections(1:end-1,:),...
%         verticesIncludingSelfIntersections(2:end,:),...
%         (-1));
% end
% fast_method = toc;
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));
% 
% % Plot results as bar chart
% figure(373737);
% clf;
% hold on;
% 
% X = categorical({'Normal mode','Fast mode'});
% X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
% Y = [slow_method fast_method ]*1000/Niterations;
% bar(X,Y)
% ylabel('Execution time (Milliseconds)')
% 
% 
% % Make sure plot did NOT open up
% figHandles = get(groot, 'Children');
% assert(~any(figHandles==figNum));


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