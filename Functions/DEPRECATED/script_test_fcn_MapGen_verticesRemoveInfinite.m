% script_test_fcn_MapGen_verticesRemoveInfinite
% Tests: fcn_MapGen_verticesRemoveInfinite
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
% - The demo shows the new form of the call, with FigNum=
% - Added TEST cases 20101 to 20103: the older form, both forms at once,
%   % and inputs that are not allowed
% - Checks each case's own figure, not the current one
% - Moved to Functions/DEPRECATED with its function. Added TEST case 20104:
%   % the warning to use another function (B046)

% TO-DO:
%
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.

% The function warns that it is kept only for existing code. That warning is
% tested in TEST case 20104, and is off in all other cases
warning('off','MapGen:verticesRemoveInfinite:useCropCell');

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

%% DEMO case: Remove infinite vertices
figNum = 10001;
titleString = sprintf('DEMO case: Remove infinite vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

rng(1);

[all_vertices, seed_points, AABB, Nvertices_per_poly] = fcn_INTERNAL_loadExampleData;

% Call the function
boundedVertices = fcn_MapGen_verticesRemoveInfinite(all_vertices, seed_points, AABB, Nvertices_per_poly, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(boundedVertices));

% Check variable sizes
Nvertices = length(all_vertices(:,1));
assert(size(boundedVertices,1)==Nvertices);
assert(size(boundedVertices,2)==3);

% Check variable values
assert(~any(isinf(boundedVertices),'all'));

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
%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20101;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

rng(1);
[all_vertices, seed_points, AABB, Nvertices_per_poly] = fcn_INTERNAL_loadExampleData;

boundedByName = fcn_MapGen_verticesRemoveInfinite(all_vertices, seed_points, AABB, Nvertices_per_poly, FigNum=figNum);
assert(any(isinf(all_vertices),'all') && ~any(isinf(boundedByName),'all'));
assert(isequal(numel(findobj(figHandle,'Type','line')),4));

sameCalls = {{figNum}, {}, {[]}, {-1}, {'FigNum',-1}, {'FigNum',[]}};
for ith_case = 1:numel(sameCalls)
    boundedVertices = fcn_MapGen_verticesRemoveInfinite(all_vertices, seed_points, AABB, Nvertices_per_poly, sameCalls{ith_case}{:});
    assert(isequaln(boundedVertices,boundedByName), 'case %.0f', ith_case);
end
assert(isequal(numel(findobj(figHandle,'Type','line')),4));

%% TEST case: the figure number given both ways is an error
figNum = 20102;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% One triangle, with no corner at infinity
all_vertices = [1 0 0; 1 1 0; 1 0 1; 1 0 0];
errorID = '';
try
    fcn_MapGen_verticesRemoveInfinite(all_vertices, [0.2 0.2], [0 0 1 1], 4, -1, FigNum=figNum);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:verticesRemoveInfinite:bothForms'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed
figNum = 20103;
titleString = sprintf('TEST case: inputs that are not allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% One triangle, with no corner at infinity, is returned as it is
goodVertices = [1 0 0; 1 1 0; 1 0 1; 1 0 0];
goodSeed = [0.2 0.2];
goodBox = [0 0 1 1];
assert(isequal(fcn_MapGen_verticesRemoveInfinite(goodVertices, goodSeed, goodBox, 4),goodVertices));

badInputs = {
    [0 0; 1 1],    goodSeed,            goodBox,     4,     'badAllVertices';     % two columns
    [],            goodSeed,            goodBox,     4,     'badAllVertices';     % nothing
    goodVertices,  [goodSeed; 0.5 0.5], goodBox,     4,     'badSeedPoints';      % two seeds, one polytope
    goodVertices,  [NaN 0.2],           goodBox,     4,     'badSeedPoints';      % a NaN
    goodVertices,  goodSeed,            [0 0 1],     4,     'badAABB';            % three numbers
    goodVertices,  goodSeed,            [0 0 NaN 1], 4,     'badAABB';            % a NaN
    goodVertices,  goodSeed,            goodBox,     [4 4], 'badNverticesPerPoly';% two numbers
    goodVertices,  goodSeed,            goodBox,     NaN,   'badNverticesPerPoly'};% NaN
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_verticesRemoveInfinite(badInputs{ith_case,1:4});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:verticesRemoveInfinite:' badInputs{ith_case,5}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: the first call warns, and names the function to use instead (B046)
figNum = 20104;
titleString = sprintf('TEST case: the first call warns, and names the function to use instead (B046)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

triangle = [1 0 0; 1 1 0; 1 0 1; 1 0 0];
warningID = 'MapGen:verticesRemoveInfinite:useCropCell';
clear fcn_MapGen_verticesRemoveInfinite % so that the next call is a first call
warning('on',warningID);
lastwarn('');
fcn_MapGen_verticesRemoveInfinite(triangle, [0.2 0.2], [0 0 1 1], 4, -1);
[warningText, foundID] = lastwarn;
assert(strcmp(foundID,warningID));
assert(contains(warningText,'fcn_MapGen_verticesCropCellToAABB(seedPoints, seedIndex, AABB)'));

% Only the first call warns
lastwarn('');
fcn_MapGen_verticesRemoveInfinite(triangle, [0.2 0.2], [0 0 1 1], 4, -1);
assert(isempty(lastwarn));
warning('off',warningID);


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

rng(1);

[all_vertices, seed_points, AABB, Nvertices_per_poly] = fcn_INTERNAL_loadExampleData;

% Call the function
boundedVertices = fcn_MapGen_verticesRemoveInfinite(all_vertices, seed_points, AABB, Nvertices_per_poly, ([]));

% Check variable types
assert(isnumeric(boundedVertices));

% Check variable sizes
Nvertices = length(all_vertices(:,1));
assert(size(boundedVertices,1)==Nvertices);
assert(size(boundedVertices,2)==3);

% Check variable values
assert(~any(isinf(boundedVertices),'all'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

rng(1);

[all_vertices, seed_points, AABB, Nvertices_per_poly] = fcn_INTERNAL_loadExampleData;

% Call the function
boundedVertices = fcn_MapGen_verticesRemoveInfinite(all_vertices, seed_points, AABB, Nvertices_per_poly, (-1));

% Check variable types
assert(isnumeric(boundedVertices));

% Check variable sizes
Nvertices = length(all_vertices(:,1));
assert(size(boundedVertices,1)==Nvertices);
assert(size(boundedVertices,2)==3);

% Check variable values
assert(~any(isinf(boundedVertices),'all'));
% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

rng(1);

[all_vertices, seed_points, AABB, Nvertices_per_poly] = fcn_INTERNAL_loadExampleData;

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    boundedVertices = fcn_MapGen_verticesRemoveInfinite(all_vertices, seed_points, AABB, Nvertices_per_poly, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    boundedVertices = fcn_MapGen_verticesRemoveInfinite(all_vertices, seed_points, AABB, Nvertices_per_poly, (-1));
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

%% Turn the warning back on
warning('on','MapGen:verticesRemoveInfinite:useCropCell');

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


%% fcn_INTERNAL_loadExampleData
function [all_vertices, seed_points, AABB, Nvertices_per_poly] = fcn_INTERNAL_loadExampleData

% pull halton set
halton_points = haltonset(2);
points_scrambled = scramble(halton_points,'RR2'); % scramble values

% pick values from halton set
Halton_range = [101        201];
low_pt = Halton_range(1,1);
high_pt = Halton_range(1,2);
seed_points = points_scrambled(low_pt:high_pt,:);
[V,C] = voronoin(seed_points);
% V = V.*stretch;


AABB = [0 0 1 1];
% stretch = [1 1];

num_poly = size(seed_points,1);
clear polytopes
polytopes(num_poly) = fcn_MapGen_polytopeFillEmptyPoly((-1));

Npolys = length(polytopes);
Nvertices_per_poly = 20; % Maximum estimate
Nvertices_per_map = Npolys*Nvertices_per_poly;
all_vertices = nan(Nvertices_per_map,3);
% all_neighbors = nan(Nvertices_per_map,1);

% Loop through the polytopes, filling all_vertices matrix
for ith_poly = 1:Npolys
    vertices_open = V(C{ith_poly},:); 
    vertices = [vertices_open; vertices_open(1,:)]; % Close off the vertices
    Nvertices = length(vertices(:,1));
    if Nvertices>Nvertices_per_poly
        error('Need to resize the number of allowable vertices');
    else
        row_offset = (ith_poly-1)*Nvertices_per_poly;
        all_vertices(row_offset+1:row_offset+Nvertices,1) = ith_poly;
        all_vertices(row_offset+1:row_offset+Nvertices,2:3) = vertices;
    end       
end

end % Ends fcn_INTERNAL_loadExampleData