% script_test_fcn_MapGen_generatePolysFromSeedGeneratorNames
% Tests function: fcn_MapGen_generatePolysFromSeedGeneratorNames
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_06_06 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan for fcn_MapGen_mixedSetVoronoiTiling
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Each plotting case keeps its figure in figHandle and checks that
%   % figure for axes, instead of checking gcf (template test script
%   % v1.2). In hidden runs gcf jumps to an older figure at random, which
%   % made case 20004 fail although the plot was right (B003)
% - TEST case 20005 (default inputs, no figure number) now checks that
%   % nothing is drawn; its old check passed only by accident
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The DEMO cases show the new form of the call, with options by name
% - Added TEST cases: the older form gives the same, both forms at once are
%   % an error, and which inputs are refused
% - Each plotting case checks its own figure, not gcf
% - Added TEST case 20011: a cell array of names alone (B023)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20012 and 20013: 1, 2 and 3 seed points (B032), and
%   % names in a string array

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

%% DEMO case: basic example of multiple tilings on same map
figNum = 10001;
titleString = sprintf('DEMO case: basic example of multiple tilings on same map');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);


mapStretch = [1 1];
set_range = [1 100];

rng(1234);

Nsets = 3;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

ith_set = ith_set+1;
seedGeneratorNames{ith_set,1} = 'haltonset';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0 0 1 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 0 2 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 1 2 2];
mapStretchs{ith_set,1} = mapStretch;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    AABBs=AABBs,...         % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    MapStretch=mapStretchs,... % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    FigNum=figNum);         % figure to plot into (omit it for no plot)

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Create overlapping sets
figNum = 10002;
titleString = sprintf('DEMO case: Create overlapping sets');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);


mapStretch = [1 1];
set_range = [1 100];

rng(1234);

Nsets = 2;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

ith_set = ith_set+1;
seedGeneratorNames{ith_set,1} = 'haltonset';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0 0 1 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'rand';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0.5 0 0.75 1];
mapStretchs{ith_set,1} = mapStretch;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    AABBs=AABBs,...         % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    MapStretch=mapStretchs,... % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    FigNum=figNum);         % figure to plot into (omit it for no plot)

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Animate a set moving sideways
close all;
figNum = 10003;
titleString = sprintf('DEMO case: Animate a set moving sideways');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);


mapStretch = [1 1];
set_range = [1 100];

rng(1234);

Nsets = 3;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

% mixedSet(ith_set).name = 'haltonset'; %#ok<*SAGROW>
% mixedSet(ith_set).settings = set_range+[100 100]*(ith_set-1);
% mixedSet(ith_set).AABB = [ith_set-1 0 ith_set 1];
for ith_generator = 1:Nsets
    ith_set = ith_set+1;
    seedGeneratorNames{ith_set,1} = 'haltonset';
    seedGeneratorRanges{ith_set,1} = set_range+[100 100]*(ith_set-1);
    AABBs{ith_set,1} = [ith_set-1 0 ith_set 1];
    mapStretchs{ith_set,1} = mapStretch;
end

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    AABBs=AABBs,...         % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    MapStretch=mapStretchs,... % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    FigNum=figNum);         % figure to plot into (omit it for no plot)

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets);

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%%
if 1==1
    % Animate the polytopes
    axis([0 1 0 1]);
    axis equal;
    step = 0.01;
    for ith_step = 0:step:2
        axis([ith_step ith_step+1 0 1]);
        pause(0.02);
    end
end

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

%% TEST case: Show that the mapStretch works with multiple generators
figNum = 20001;
titleString = sprintf('TEST case: Show that the mapStretch works with multiple generators');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapStretch = [100 200];
set_range = [1 100];

rng(1234);

Nsets = 3;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

ith_set = ith_set+1;
seedGeneratorNames{ith_set,1} = 'haltonset';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0 0 1 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 0 2 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 1 2 2];
mapStretchs{ith_set,1} = mapStretch;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Single set test
figNum = 20006;
titleString = sprintf('TEST case: Single set test');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapStretch = [1 1];
set_range = [1 100];

rng(1234);

Nsets = 1;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

ith_set = ith_set+1;
seedGeneratorNames{ith_set,1} = 'haltonset';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0 0 1 1];
mapStretchs{ith_set,1} = mapStretch;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Single set test with sobolset
figNum = 20002;
titleString = sprintf('TEST case: Single set test with sobolset');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapStretch = [1 1];
set_range = [1 100];

rng(123);

Nsets = 1;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

ith_set = ith_set+1;
seedGeneratorNames{ith_set,1} = 'sobolset';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0 0 1 1];
mapStretchs{ith_set,1} = mapStretch;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Single set test with non cell inputs
figNum = 20003;
titleString = sprintf('TEST case: Single set test with non cell inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);



rng(1234);

% seedGeneratorNames  = cell(Nsets,1);
% seedGeneratorRanges = cell(Nsets,1);
% AABBs               = cell(Nsets,1);
% mapStretchs        = cell(Nsets,1);
Nsets = 1;
mapStretch = [1 1];
set_range = [1 100];
seedGeneratorNames = 'haltonset';
seedGeneratorRanges = set_range;
AABBs = [0 0 1 1];
mapStretchs = mapStretch;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Test of all generator types
figNum = 20004;
titleString = sprintf('TEST case: Test of all generator types');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

allGeneratorTypes = {'haltonset', 'sobolset','lhsdesign','rand','randn'};

mapStretch = [1 1];
set_range = [1 21];

% BUG: Produces error! set_range = [1 20];

rng(1234);

Nsets = 1; 

seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

for ith_set = 1:length(allGeneratorTypes)

    seedGeneratorNames{1,1} = allGeneratorTypes{ith_set};
    seedGeneratorRanges{1,1} = set_range;
    AABBs{1,1} = [0 0 1 1];
    mapStretchs{1,1} = mapStretch;

    figure(figNum);
    nexttile;

    [polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
        seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
        seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
        (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
        (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
        (figNum));
    title(allGeneratorTypes{ith_set})

    sgtitle(figHandle, titleString, 'Interpreter','none');
    legend('off');
    axis equal

    % Check variable types
    assert(isstruct(polytopes));
    assert(isfield(polytopes,'vertices'));
    assert(isfield(polytopes,'xv'));
    assert(isfield(polytopes,'yv'));
    assert(isfield(polytopes,'distances'));
    assert(isfield(polytopes,'mean'));
    assert(isfield(polytopes,'area'));
    assert(isfield(polytopes,'max_radius'));
    assert(isfield(polytopes,'min_radius'));
    assert(isfield(polytopes,'mean_radius'));
    assert(isfield(polytopes,'radii'));
    assert(isfield(polytopes,'cost'));
    assert(isfield(polytopes,'parent_poly_id'));

    % Check variable sizes
    NinSet = set_range(2)-set_range(1)+1;
    assert(length(polytopes)== NinSet * Nsets);

    % Check variable values
    assert(size(polytopes(1).vertices,2) == 2);
    assert(size(polytopes(1).xv,2) >= 2);
    assert(size(polytopes(1).yv,2) >= 2);
    assert(size(polytopes(1).distances,2) == 1);
    assert(isequal(size(polytopes(1).mean), [1 2]));
    assert(isequal(size(polytopes(1).area), [1 1]));
    assert(isequal(size(polytopes(1).max_radius), [1 1]));
    assert(isequal(size(polytopes(1).min_radius), [1 1]));
    assert(isequal(size(polytopes(1).mean_radius), [1 1]));
    assert(size(polytopes(1).radii,2) == 1);
    assert(isequal(size(polytopes(1).cost), [1 1]));
    assert(isempty(polytopes(1).parent_poly_id));

    % Check variable values
    % (these change randomly)

    % Make sure plot opened up
    assert(~isempty(findobj(figHandle,'Type','axes')));
end

%% TEST case: default inputs
figNum = 20005;
titleString = sprintf('TEST case: default inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);


set_range = [1 100];

rng(1234);

Nsets = 1;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    'haltonset',...  % string or cellArrayOf_strings with the name of the seed generator to use
    set_range...    % vector or cellArrayOf_vectors with the range of points from generator to use
    );

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure nothing was drawn: the call gives no figure number, and the
% function's default is no plot. (The old check, gcf equal to figNum,
% passed only because this case had made figure figNum current.)
assert(isempty(findobj(figHandle,'Type','axes')));

%% TEST case: the older form, with the options by position, gives the same
figNum = 20007;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% One generator, by text; and two, by cell arrays
allNames   = {'rand',        {'haltonset'; 'randn'}};
allRanges  = {[1 30],        {[1 30]; [1 20]}};
allBoxes   = {[0 0 2 1],     {[0 0 1 1]; [1 0 2 1]}};
allStretch = {[3 1],         {[1 1]; [1 1]}};
for ith_case = 1:2
    clf(figHandle);
    rng(1);
    [byName, eachByName] = fcn_MapGen_generatePolysFromSeedGeneratorNames(allNames{ith_case}, allRanges{ith_case}, ...
        AABBs=allBoxes{ith_case}, MapStretch=allStretch{ith_case}, FigNum=figNum);
    NlinesByName = numel(findobj(figHandle,'Type','line'));
    clf(figHandle);
    rng(1);
    [byPosition, eachByPosition] = fcn_MapGen_generatePolysFromSeedGeneratorNames(allNames{ith_case}, allRanges{ith_case}, ...
        allBoxes{ith_case}, allStretch{ith_case}, figNum);
    assert(isequaln(byName,byPosition));
    assert(isequaln(eachByName,eachByPosition));
    assert(isequal(NlinesByName, ith_case+1)); % the polytopes, and the seed points of each generator
    assert(isequal(NlinesByName, numel(findobj(figHandle,'Type','line'))));
end

% The options can be left out one by one
rng(1);
onlyStretch = fcn_MapGen_generatePolysFromSeedGeneratorNames('rand', [1 30], MapStretch=[3 1]);
rng(1);
onlyStretchByPosition = fcn_MapGen_generatePolysFromSeedGeneratorNames('rand', [1 30], [], [3 1]);
assert(isequaln(onlyStretch,onlyStretchByPosition));

%% TEST case: a generator name is never read as the name of an option
figNum = 20008;
titleString = sprintf('TEST case: a generator name is never read as the name of an option');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% There is no such generator, and the error must say so
for thisName = {'FigNum','AABBs'}
    errorMessage = '';
    warningState = warning('off','all');
    try
        fcn_MapGen_generatePolysFromSeedGeneratorNames(thisName{1}, [1 30], FigNum=-1);
    catch ME
        errorMessage = ME.message;
    end
    warning(warningState);
    assert(strcmp(errorMessage,'Unknown method given'));
end

%% TEST case: an option given both ways is an error
figNum = 20009;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

bothWays = {
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames('rand',[1 30],[0 0 1 1],AABBs=[0 0 1 1]);
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames('rand',[1 30],[],[1 1],MapStretch=[1 1]);
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames('rand',[1 30],[],[],-1,FigNum=-1)};
fcn_INTERNAL_checkErrors(bothWays, repmat({'bothForms'},3,1));

%% TEST case: a cell array of names, without boxes or stretches (B023)
figNum = 20011;
titleString = sprintf('TEST case: a cell array of names, without boxes or stretches (B023)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

names  = {'rand','latin'};
ranges = {[1 20],[1 30]};
unitBoxes   = {[0 0 1 1],[0 0 1 1]}; % the defaults in the header
noStretches = {[1 1],[1 1]};

% The same random numbers each time, so that the maps must be the same
rng(1); expectedMap = fcn_MapGen_generatePolysFromSeedGeneratorNames(names, ranges, AABBs=unitBoxes, MapStretch=noStretches);
rng(1); assert(isequaln(expectedMap, fcn_MapGen_generatePolysFromSeedGeneratorNames(names, ranges)));
rng(1); assert(isequaln(expectedMap, fcn_MapGen_generatePolysFromSeedGeneratorNames(names, ranges, AABBs=unitBoxes)));
rng(1); assert(isequaln(expectedMap, fcn_MapGen_generatePolysFromSeedGeneratorNames(names, ranges, MapStretch=noStretches)));
rng(1); assert(isequaln(expectedMap, fcn_MapGen_generatePolysFromSeedGeneratorNames(names, ranges, [], [], -1)));

% The cells fill the unit square, or the stretched one
assert(abs(sum([expectedMap.area])-1)<1E-6);
stretchedMap = fcn_MapGen_generatePolysFromSeedGeneratorNames(names, ranges, MapStretch={[2 3],[2 3]});
assert(abs(sum([stretchedMap.area])-6)<1E-6);

%% TEST case: 1, 2 or 3 seed points fill the box (B032)
figNum = 20012;
titleString = sprintf('TEST case: 1, 2 or 3 seed points fill the box (B032)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Before the fix, 1 and 2 points stopped with an error
for thisName = {'haltonset','sobolset','lhsdesign','latin','rand','randn'}
    for Npoints = 1:3
        clf(figHandle);
        polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames(thisName{1}, [5 4+Npoints], AABBs=[1 2 4 3], FigNum=figNum);
        assert(isequal(numel(polytopes),Npoints), '%s, %.0f points', thisName{1}, Npoints);
        assert(abs(sum([polytopes.area])-3)<1E-6, '%s, %.0f points', thisName{1}, Npoints);
    end
end

% One point from each of two generators
[polytopes, eachGeneratorPolytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames({'rand','randn'}, {[1 1],[1 1]});
assert(isequal(numel(polytopes),2));
assert(abs(sum([polytopes.area])-1)<1E-6);
assert(abs(eachGeneratorPolytopes{1}.area-1)<1E-6);
assert(abs(eachGeneratorPolytopes{2}.area-1)<1E-6);

% A small box in UTM meters: this stopped with an error (B049)
polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 50], AABBs=[4.5e5 4.5e6 4.5e5+0.5 4.5e6+0.5]);
assert(isequal(numel(polytopes),50) && abs(sum([polytopes.area])-0.25)<1E-6);

% Two generators that give the same points: this stopped with an error. Each
% place counts once
polytopes = fcn_MapGen_generatePolysFromSeedGeneratorNames({'haltonset','haltonset'}, {[1 9],[5 12]});
assert(isequal(numel(polytopes),12));
assert(abs(sum([polytopes.area])-1)<1E-6);

%% TEST case: names in a string array are the same as in a cell array
figNum = 20013;
titleString = sprintf('TEST case: names in a string array are the same as in a cell array');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

rng(1); fromCells   = fcn_MapGen_generatePolysFromSeedGeneratorNames({'rand','latin'}, {[1 20],[1 30]});
rng(1); fromStrings = fcn_MapGen_generatePolysFromSeedGeneratorNames(["rand","latin"], {[1 20],[1 30]});
assert(isequaln(fromStrings,fromCells));

%% TEST case: inputs that are refused
figNum = 20010;
titleString = sprintf('TEST case: inputs that are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = {
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames(5,[1 30]),                                       'badSeedGeneratorNames';
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames('rand','text'),                                  'badSeedGeneratorRanges';
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames('rand',{[1 30]}),                                'badSeedGeneratorRanges';
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames({'rand'},[1 30]),                                'badSeedGeneratorRanges';
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames({'rand','rand'},{[1 30]}),                       'badSeedGeneratorRanges';
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames('rand',[1 30],AABBs={[0 0 1 1]}),                'badAABBs';
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames({'rand'},{[1 30]},AABBs=[0 0 1 1]),              'badAABBs';
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames('rand',[1 30],MapStretch={[1 1]}),               'badMapStretch';
    @() fcn_MapGen_generatePolysFromSeedGeneratorNames({'rand'},{[1 30]},{[0 0 1 1]},[1 1]),            'badMapStretch'};
fcn_INTERNAL_checkErrors(badCalls(:,1), badCalls(:,2));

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

mapStretch = [1 1];
set_range = [1 100];

rng(1234);

Nsets = 3;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

ith_set = ith_set+1;
seedGeneratorNames{ith_set,1} = 'haltonset';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0 0 1 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 0 2 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 1 2 2];
mapStretchs{ith_set,1} = mapStretch;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    ([]));

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

mapStretch = [1 1];
set_range = [1 100];

rng(1234);

Nsets = 3;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

ith_set = ith_set+1;
seedGeneratorNames{ith_set,1} = 'haltonset';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0 0 1 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 0 2 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 1 2 2];
mapStretchs{ith_set,1} = mapStretch;

[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));

% Check variable types
assert(isstruct(polytopes));
assert(isfield(polytopes,'vertices'));
assert(isfield(polytopes,'xv'));
assert(isfield(polytopes,'yv'));
assert(isfield(polytopes,'distances'));
assert(isfield(polytopes,'mean'));
assert(isfield(polytopes,'area'));
assert(isfield(polytopes,'max_radius'));
assert(isfield(polytopes,'min_radius'));
assert(isfield(polytopes,'mean_radius'));
assert(isfield(polytopes,'radii'));
assert(isfield(polytopes,'cost'));
assert(isfield(polytopes,'parent_poly_id'));

% Check variable sizes
NinSet = set_range(2)-set_range(1)+1;
assert(length(polytopes)== NinSet * Nsets); 

% Check variable values
assert(size(polytopes(1).vertices,2) == 2);
assert(size(polytopes(1).xv,2) >= 2);
assert(size(polytopes(1).yv,2) >= 2);
assert(size(polytopes(1).distances,2) == 1);
assert(isequal(size(polytopes(1).mean), [1 2]));
assert(isequal(size(polytopes(1).area), [1 1]));
assert(isequal(size(polytopes(1).max_radius), [1 1]));
assert(isequal(size(polytopes(1).min_radius), [1 1]));
assert(isequal(size(polytopes(1).mean_radius), [1 1]));
assert(size(polytopes(1).radii,2) == 1);
assert(isequal(size(polytopes(1).cost), [1 1]));
assert(isempty(polytopes(1).parent_poly_id));

% Check variable values
% (these change randomly)


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

mapStretch = [1 1];
set_range = [1 100];

Nsets = 3;
ith_set = 0;
seedGeneratorNames  = cell(Nsets,1);
seedGeneratorRanges = cell(Nsets,1);
AABBs               = cell(Nsets,1);
mapStretchs        = cell(Nsets,1);

ith_set = ith_set+1;
seedGeneratorNames{ith_set,1} = 'haltonset';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [0 0 1 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 0 2 1];
mapStretchs{ith_set,1} = mapStretch;

ith_set = ith_set+1;
seedGeneratorNames{ith_set} = 'randn';
seedGeneratorRanges{ith_set,1} = set_range;
AABBs{ith_set,1} = [1 1 2 2];
mapStretchs{ith_set,1} = mapStretch;

Niterations = 5;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations

    rng(1234);

    % Call the function
    [polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
        seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
        seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
        (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
        (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
        ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    rng(1234);

    % Call the function
    [polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
        seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
        seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
        (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
        (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
        (-1));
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

%% fcn_INTERNAL_checkErrors
function fcn_INTERNAL_checkErrors(functionCalls, errorNames)
% Makes each call, and checks that it stops with the error of this name
for ith_call = 1:numel(functionCalls)
    errorID = '(no error)';
    try
        functionCalls{ith_call}();
    catch ME
        errorID = ME.identifier;
    end
    expectedID = ['MapGen:generatePolysFromSeedGeneratorNames:' errorNames{ith_call}];
    assert(strcmp(errorID,expectedID), 'call %.0f: expected the error "%s", but it was "%s"', ith_call, expectedID, errorID);
end
end % Ends fcn_INTERNAL_checkErrors
