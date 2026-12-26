% script_test_fcn_MapGen_polytopeRemoveColinearVertices
% Tests: fcn_MapGen_polytopeRemoveColinearVertices
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_08_03 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Calls use the new form, with FigNum=
% - Added TEST cases 20001 to 20003: the older form, both forms at once, and
%   % refused inputs. Checks each case's own figure, not gcf
% - Added TEST cases 20004 and 20005: polytopes of any size and place (B031),
%   % fine circles, and points without corners

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


close all;


%% Basic example of self-intersection being "cleaned"

% script_test_fcn_MapGen_polytopeFindSelfIntersections
% Tests function: fcn_MapGen_polytopeFindSelfIntersections

% REVISION HISTORY:
% 2021_08_03
% - first written by S. Brennan
% 2025_07_11 - S. Brennan, sbrennan@psu.edu
% - updated script testing to standard form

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

%% DEMO case: colinear points being removed
figNum = 10001;
titleString = sprintf('DEMO case: colinear points being removed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];

vertices_with_self_intersects = fcn_MapGen_polytopeFindSelfIntersections(vertices,-1);

interior_point = [0.5 0.5];
[inputVertices] = ...
    fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
    interior_point,...
    vertices_with_self_intersects,...
    vertices_with_self_intersects(1:end-1,:),...
    vertices_with_self_intersects(2:end,:),...
    -1);

% assert(isequal(round(inputVertices,4),[0,0; 0,0; 1,0; 0.75,0.75; 0.6667,1; 0.6667,1; 0.5,1; 0,1]));
    
% The call, exactly as you would type it:
%   inputVertices - the corners, some of them on a straight side
%   FigNum        - the figure to plot into (omit it for no plot)
[cleanedVertices] = ...
    fcn_MapGen_polytopeRemoveColinearVertices(...,
    inputVertices,...
    FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cleanedVertices));

% Check variable sizes
Nvertices = length(inputVertices(:,1));
assert(size(cleanedVertices,1)<=Nvertices);
assert(size(cleanedVertices,2)==2);

% Check variable values
assert(isequal(round(cleanedVertices,4),[0,0; 1,0; 0.6667,1; 0,1]));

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

inputVertices = [0 0; 1 0; 2 0; 2 1; 0 1; 0 0]; % [1 0] is on a straight side
byName = cell(1,1);     % all outputs
byPosition = cell(1,1);

% The same random numbers for each call, for functions that use them
rng(1);
[byName{:}] = fcn_MapGen_polytopeRemoveColinearVertices(inputVertices, FigNum=figNum);
NobjectsByName = numel(findobj(figHandle));

clf(figHandle);
rng(1);
[byPosition{:}] = fcn_MapGen_polytopeRemoveColinearVertices(inputVertices, figNum);
assert(isequaln(byPosition,byName));
assert(isequal(numel(findobj(figHandle)),NobjectsByName));
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

% The same without a figure, and in fast mode
for thisFigNum = {[],-1}
    rng(1);
    [byName{:}] = fcn_MapGen_polytopeRemoveColinearVertices(inputVertices, FigNum=thisFigNum{1});
    rng(1);
    [byPosition{:}] = fcn_MapGen_polytopeRemoveColinearVertices(inputVertices, thisFigNum{1});
    assert(isequaln(byPosition,byName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

inputVertices = [0 0; 1 0; 2 0; 2 1; 0 1; 0 0]; % [1 0] is on a straight side
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopeRemoveColinearVertices(inputVertices, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeRemoveColinearVertices:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20003;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

inputVertices = [0 0; 1 0; 2 0; 2 1; 0 1; 0 0]; % [1 0] is on a straight side
goodInputs = {inputVertices};

% Input 1: inputVertices
badValues = {
    'text';                       % text
    {1 2};                        % a cell array
    [];                           % nothing
    [1 2 3];                      % three columns
    [0 0; NaN 1];                 % a NaN
    [0 0; 1 0; Inf Inf];          % an infinite corner
    true(3,2);                    % true and false
    cat(3,[0 0; 1 1],[0 0; 1 1])  % two matrices, stacked
    };
for ith_case = 1:numel(badValues)
    theseInputs = goodInputs;
    theseInputs{1} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeRemoveColinearVertices(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeRemoveColinearVertices:badInputVertices'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

%% TEST case: polytopes of any size and place keep their corners, and only those (B031)
figNum = 20004;
titleString = sprintf('TEST case: polytopes of any size and place keep their corners, and only those (B031)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The corners, and the same with extra points on every side, one of them
% right next to a corner, and a repeated corner
corners   = [0 0; 1 0; 1 0.999; 0.999 1; 0 1];
withExtra = [0.3 0; 1 0; 1 0; 1 0.2; 1 0.7; 1 0.999; 0.9995 0.9995; 0.999 1; 0.5 1; 0 1; 0 0.6; 0 0; 0.3 0];
for polytopeSize = 10.^(-6:2:6)
    for place = {[0 0],[500000 4500000]} % the second is UTM meters
        if any(place{1}) && polytopeSize<1
            continue % the numbers are too coarse there for such small corners
        end
        cleanedVertices = fcn_MapGen_polytopeRemoveColinearVertices(withExtra*polytopeSize+place{1});
        result = (cleanedVertices-place{1})/polytopeSize;
        message = sprintf('size %g at %s', polytopeSize, mat2str(place{1}));
        assert(isequal(size(result),size(corners)), message);
        assert(max(abs(sortrows(round(result,6))-sortrows(corners)),[],'all')<1E-6, message);
    end
end

%% TEST case: circles of many points, points on one line, and a single point
figNum = 20005;
titleString = sprintf('TEST case: circles of many points, points on one line, and a single point');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Each point of a fine circle is almost on the line between its neighbors.
% The circle must stay a circle all the same
angles = linspace(0,2*pi,20001)';
cleanedVertices = fcn_MapGen_polytopeRemoveColinearVertices([cos(angles) sin(angles)]);
assert(abs(polyarea(cleanedVertices(:,1),cleanedVertices(:,2))-pi)<1E-5);

assert(isempty(fcn_MapGen_polytopeRemoveColinearVertices([0 0; 1 1; 3 3; 2 2])));
assert(isempty(fcn_MapGen_polytopeRemoveColinearVertices([4 5])));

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

vertices_with_self_intersects = fcn_MapGen_polytopeFindSelfIntersections(vertices,-1);

interior_point = [0.5 0.5];
[inputVertices] = ...
    fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
    interior_point,...
    vertices_with_self_intersects,...
    vertices_with_self_intersects(1:end-1,:),...
    vertices_with_self_intersects(2:end,:),...
    -1);

% assert(isequal(round(inputVertices,4),[0,0; 0,0; 1,0; 0.75,0.75; 0.6667,1; 0.6667,1; 0.5,1; 0,1]));
    
% Call the function
[cleanedVertices] = ...
    fcn_MapGen_polytopeRemoveColinearVertices(...,
    inputVertices,...
    FigNum=[]);

% Check variable types
assert(isnumeric(cleanedVertices));

% Check variable sizes
Nvertices = length(inputVertices(:,1));
assert(size(cleanedVertices,1)<=Nvertices);
assert(size(cleanedVertices,2)==2);

% Check variable values
assert(isequal(round(cleanedVertices,4),[0,0; 1,0; 0.6667,1; 0,1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];

vertices_with_self_intersects = fcn_MapGen_polytopeFindSelfIntersections(vertices,-1);

interior_point = [0.5 0.5];
[inputVertices] = ...
    fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
    interior_point,...
    vertices_with_self_intersects,...
    vertices_with_self_intersects(1:end-1,:),...
    vertices_with_self_intersects(2:end,:),...
    -1);

% assert(isequal(round(inputVertices,4),[0,0; 0,0; 1,0; 0.75,0.75; 0.6667,1; 0.6667,1; 0.5,1; 0,1]));
    
% Call the function
[cleanedVertices] = ...
    fcn_MapGen_polytopeRemoveColinearVertices(...,
    inputVertices,...
    FigNum=-1);

% Check variable types
assert(isnumeric(cleanedVertices));

% Check variable sizes
Nvertices = length(inputVertices(:,1));
assert(size(cleanedVertices,1)<=Nvertices);
assert(size(cleanedVertices,2)==2);

% Check variable values
assert(isequal(round(cleanedVertices,4),[0,0; 1,0; 0.6667,1; 0,1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];

vertices_with_self_intersects = fcn_MapGen_polytopeFindSelfIntersections(vertices,-1);

interior_point = [0.5 0.5];
[inputVertices] = ...
    fcn_MapGen_polytopeProjectVerticesOntoWalls(...,
    interior_point,...
    vertices_with_self_intersects,...
    vertices_with_self_intersects(1:end-1,:),...
    vertices_with_self_intersects(2:end,:),...
    -1);

% assert(isequal(round(inputVertices,4),[0,0; 0,0; 1,0; 0.75,0.75; 0.6667,1; 0.6667,1; 0.5,1; 0,1]));

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [cleanedVertices] = ...
        fcn_MapGen_polytopeRemoveColinearVertices(...,
        inputVertices,...
        FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [cleanedVertices] = ...
        fcn_MapGen_polytopeRemoveColinearVertices(...,
        inputVertices,...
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