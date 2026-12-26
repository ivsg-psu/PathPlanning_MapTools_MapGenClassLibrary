% script_test_fcn_MapGen_polytopeMapGen
% Tests: fcn_MapGen_polytopeMapGen
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_06_06 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan.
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
% - Added TEST cases 20004 and 20005: the same seed gives the same map (B050),
%   % and 20006: a box with nothing inside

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

%% DEMO case: basic example
figNum = 10001;
titleString = sprintf('DEMO case: basic example');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% generate Voronoi tiling from Halton points
haltonRange = [1 200]; % range of Halton points to use to generate the tiling
% remove the edge polytope that extend past the high and low points
xlow = 0; xhigh = 1; ylow = 0; yhigh = 1;
boundingBox = [xlow ylow, xhigh yhigh];

% shink the polytopes so that they are no longer tiled
des_radius = 0.03; % desired average maximum radius
sigma_radius = 0.002; % desired standard deviation in maximum radii
min_rad = 0.0001; % minimum possible maximum radius for any obstacle
shrink_seed = 1111; % seed used for randomizing the shrinking process

% The call, exactly as you would type it:
%   haltonRange  - which Halton points to use, [low high]
%   boundingBox  - keep only polytopes inside it, [xlow ylow xhigh yhigh]
%   des_radius   - the average radius wanted
%   sigma_radius - the standard deviation of the radius
%   min_rad      - the smallest radius allowed
%   shrink_seed  - the seed of the random numbers for the radii
%   FigNum       - the figure to plot into (omit it for no plot)
[map_polytopes,all_pts,mu_rad_final,sigma_rad_final] = ...
    fcn_MapGen_polytopeMapGen(...
    haltonRange,boundingBox,...
    des_radius,sigma_radius,min_rad,shrink_seed,FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(map_polytopes));
assert(isfield(map_polytopes,'vertices'));
assert(isfield(map_polytopes,'xv'));
assert(isfield(map_polytopes,'yv'));
assert(isfield(map_polytopes,'distances'));
assert(isfield(map_polytopes,'mean'));
assert(isfield(map_polytopes,'area'));
assert(isfield(map_polytopes,'max_radius'));
assert(isfield(map_polytopes,'min_radius'));
assert(isfield(map_polytopes,'mean_radius'));
assert(isfield(map_polytopes,'radii'));
assert(isfield(map_polytopes,'cost'));
assert(isfield(map_polytopes,'parent_poly_id'));
assert(isnumeric(all_pts));
assert(isnumeric(mu_rad_final));
assert(isnumeric(sigma_rad_final));

% Check variable sizes
assert(isequal(200,length(map_polytopes))); 
assert(size(all_pts,1)>200);
assert(size(all_pts,2)==5);
assert(isequal(size(mu_rad_final),[1 1]));
assert(isequal(size(sigma_rad_final),[1 1]));

% Check variable values
assert(isequal(round(des_radius,3),round(mu_rad_final,3)));
assert(isequal(round(sigma_radius,3),round(sigma_rad_final,3)));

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

haltonRange = [1 60];
boundingBox = [0 0 1 1];
byName = cell(1,4);     % all outputs
byPosition = cell(1,4);

% The same random numbers for each call, for functions that use them
rng(1);
[byName{:}] = fcn_MapGen_polytopeMapGen(haltonRange, boundingBox, 0.03, 0.005, 0.001, 3, FigNum=figNum);
NobjectsByName = numel(findobj(figHandle));

clf(figHandle);
rng(1);
[byPosition{:}] = fcn_MapGen_polytopeMapGen(haltonRange, boundingBox, 0.03, 0.005, 0.001, 3, figNum);
assert(isequaln(byPosition,byName));
assert(isequal(numel(findobj(figHandle)),NobjectsByName));
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

% The same without a figure, and in fast mode
for thisFigNum = {[],-1}
    rng(1);
    [byName{:}] = fcn_MapGen_polytopeMapGen(haltonRange, boundingBox, 0.03, 0.005, 0.001, 3, FigNum=thisFigNum{1});
    rng(1);
    [byPosition{:}] = fcn_MapGen_polytopeMapGen(haltonRange, boundingBox, 0.03, 0.005, 0.001, 3, thisFigNum{1});
    assert(isequaln(byPosition,byName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

haltonRange = [1 60];
boundingBox = [0 0 1 1];
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopeMapGen(haltonRange, boundingBox, 0.03, 0.005, 0.001, 3, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeMapGen:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20003;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

haltonRange = [1 60];
boundingBox = [0 0 1 1];
goodInputs = {haltonRange, boundingBox, 0.03, 0.005, 0.001, 3};

% Input 1: haltonRange
badValues = {
    [1.5 60];   % not integers
    [1 60 3];   % three numbers
    [1; 60];    % a column
    [1 NaN];    % a NaN
    [];         % nothing
    'ab'        % text
    };
for ith_case = 1:numel(badValues)
    theseInputs = goodInputs;
    theseInputs{1} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeMapGen(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeMapGen:badHaltonRange'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Input 2: boundingBox
badValues = {
    [0 0 1];                  % three numbers
    [0; 0; 1; 1];             % a column
    [0 0 NaN 1];              % a NaN
    [];                       % nothing
    'abcd';                   % text
    cat(3,[0 0],[1 1])        % 2 numbers, stacked
    };
for ith_case = 1:numel(badValues)
    theseInputs = goodInputs;
    theseInputs{2} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeMapGen(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeMapGen:badBoundingBox'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

%% TEST case: the same shrink seed gives exactly the same map, costs included (B050)
figNum = 20004;
titleString = sprintf('TEST case: the same shrink seed gives exactly the same map, costs included (B050)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

rng(5);  firstMap = fcn_MapGen_polytopeMapGen([1 100],[0 0 1 1],0.03,0.002,1e-4,1111);
rng(6);  rand(1,10); % other random numbers in between
secondMap = fcn_MapGen_polytopeMapGen([1 100],[0 0 1 1],0.03,0.002,1e-4,1111);
assert(isequal(firstMap,secondMap));

% Another seed gives other costs
otherMap = fcn_MapGen_polytopeMapGen([1 100],[0 0 1 1],0.03,0.002,1e-4,1112);
assert(~isequal([firstMap.cost],[otherMap.cost]));

%% TEST case: a shrink seed gives the same costs as in earlier releases (B050)
figNum = 20005;
titleString = sprintf('TEST case: a shrink seed gives the same costs as in earlier releases (B050)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The numbers come from release MapGenClass_v2026_12_25
polytopes = fcn_MapGen_polytopeMapGen([1 100],[0 0 1 1],0.03,0.002,1e-4,1111);
expectedCosts = [0.834302388878400 0.649246948283128 0.124141711680993 0.227104532123558 0.981418009506825];
assert(max(abs([polytopes(1:4).cost polytopes(end).cost]-expectedCosts))<1e-12);

%% TEST case: a bounding box with no polytope inside gives an empty map
figNum = 20006;
titleString = sprintf('TEST case: a bounding box with no polytope inside gives an empty map');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[polytopes, allPoints] = fcn_MapGen_polytopeMapGen([1 100],[5 5 6 6],0.03,0.002,1e-4,1111);
assert(isempty(polytopes));
assert(isequal(size(allPoints),[0 5]));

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

% generate Voronoi tiling from Halton points
haltonRange = [1 200]; % range of Halton points to use to generate the tiling
% remove the edge polytope that extend past the high and low points
xlow = 0; xhigh = 1; ylow = 0; yhigh = 1;
boundingBox = [xlow ylow, xhigh yhigh];

% shink the polytopes so that they are no longer tiled
des_radius = 0.03; % desired average maximum radius
sigma_radius = 0.002; % desired standard deviation in maximum radii
min_rad = 0.0001; % minimum possible maximum radius for any obstacle
shrink_seed = 1111; % seed used for randomizing the shrinking process

% Call the function
[map_polytopes,all_pts,mu_rad_final,sigma_rad_final] = ...
    fcn_MapGen_polytopeMapGen(...
    haltonRange,boundingBox,...
    des_radius,sigma_radius,min_rad,shrink_seed,FigNum=[]);

% Check variable types
assert(isstruct(map_polytopes));
assert(isfield(map_polytopes,'vertices'));
assert(isfield(map_polytopes,'xv'));
assert(isfield(map_polytopes,'yv'));
assert(isfield(map_polytopes,'distances'));
assert(isfield(map_polytopes,'mean'));
assert(isfield(map_polytopes,'area'));
assert(isfield(map_polytopes,'max_radius'));
assert(isfield(map_polytopes,'min_radius'));
assert(isfield(map_polytopes,'mean_radius'));
assert(isfield(map_polytopes,'radii'));
assert(isfield(map_polytopes,'cost'));
assert(isfield(map_polytopes,'parent_poly_id'));
assert(isnumeric(all_pts));
assert(isnumeric(mu_rad_final));
assert(isnumeric(sigma_rad_final));

% Check variable sizes
assert(isequal(200,length(map_polytopes))); 
assert(size(all_pts,1)>200);
assert(size(all_pts,2)==5);
assert(isequal(size(mu_rad_final),[1 1]));
assert(isequal(size(sigma_rad_final),[1 1]));

% Check variable values
assert(isequal(round(des_radius,3),round(mu_rad_final,3)));
assert(isequal(round(sigma_radius,3),round(sigma_rad_final,3)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% generate Voronoi tiling from Halton points
haltonRange = [1 200]; % range of Halton points to use to generate the tiling
% remove the edge polytope that extend past the high and low points
xlow = 0; xhigh = 1; ylow = 0; yhigh = 1;
boundingBox = [xlow ylow, xhigh yhigh];

% shink the polytopes so that they are no longer tiled
des_radius = 0.03; % desired average maximum radius
sigma_radius = 0.002; % desired standard deviation in maximum radii
min_rad = 0.0001; % minimum possible maximum radius for any obstacle
shrink_seed = 1111; % seed used for randomizing the shrinking process

% Call the function
[map_polytopes,all_pts,mu_rad_final,sigma_rad_final] = ...
    fcn_MapGen_polytopeMapGen(...
    haltonRange,boundingBox,...
    des_radius,sigma_radius,min_rad,shrink_seed,FigNum=-1);

% Check variable types
assert(isstruct(map_polytopes));
assert(isfield(map_polytopes,'vertices'));
assert(isfield(map_polytopes,'xv'));
assert(isfield(map_polytopes,'yv'));
assert(isfield(map_polytopes,'distances'));
assert(isfield(map_polytopes,'mean'));
assert(isfield(map_polytopes,'area'));
assert(isfield(map_polytopes,'max_radius'));
assert(isfield(map_polytopes,'min_radius'));
assert(isfield(map_polytopes,'mean_radius'));
assert(isfield(map_polytopes,'radii'));
assert(isfield(map_polytopes,'cost'));
assert(isfield(map_polytopes,'parent_poly_id'));
assert(isnumeric(all_pts));
assert(isnumeric(mu_rad_final));
assert(isnumeric(sigma_rad_final));

% Check variable sizes
assert(isequal(200,length(map_polytopes))); 
assert(size(all_pts,1)>200);
assert(size(all_pts,2)==5);
assert(isequal(size(mu_rad_final),[1 1]));
assert(isequal(size(sigma_rad_final),[1 1]));

% Check variable values
assert(isequal(round(des_radius,3),round(mu_rad_final,3)));
assert(isequal(round(sigma_radius,3),round(sigma_rad_final,3)));


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% generate Voronoi tiling from Halton points
haltonRange = [1 200]; % range of Halton points to use to generate the tiling
% remove the edge polytope that extend past the high and low points
xlow = 0; xhigh = 1; ylow = 0; yhigh = 1;
boundingBox = [xlow ylow, xhigh yhigh];

% shink the polytopes so that they are no longer tiled
des_radius = 0.03; % desired average maximum radius
sigma_radius = 0.002; % desired standard deviation in maximum radii
min_rad = 0.0001; % minimum possible maximum radius for any obstacle
shrink_seed = 1111; % seed used for randomizing the shrinking process

Niterations = 5;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [map_polytopes,all_pts,mu_rad_final,sigma_rad_final] = ...
        fcn_MapGen_polytopeMapGen(...
        haltonRange,boundingBox,...
        des_radius,sigma_radius,min_rad,shrink_seed,FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
   % Call the function
    [map_polytopes,all_pts,mu_rad_final,sigma_rad_final] = ...
        fcn_MapGen_polytopeMapGen(...
        haltonRange,boundingBox,...
        des_radius,sigma_radius,min_rad,shrink_seed,FigNum=-1);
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
% haltonRange = [1801 1901];
% low_pt = haltonRange(1,1);
% high_pt = haltonRange(1,2);
% seed_points = points_scrambled(low_pt:high_pt,:);
% [V,C] = voronoin(seed_points);
% % V = V.*stretch;
% end % Ends fcn_INTERNAL_loadExampleData