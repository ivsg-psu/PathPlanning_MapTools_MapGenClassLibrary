% script_test_fcn_MapGen_generatePolysFromName
% Tests function: fcn_MapGen_generatePolysFromName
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
% - The demos show the new form of the call, with options by name
% - Added TEST cases 20001 to 20006: the older form, both forms at once, the
%   % axis limits and style, and inputs that are refused
% - Checks each case's own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20007 and 20008: plot_flag decides whether there is a
%   % plot (B037), and extra spaces in the name; and refused disp_name inputs
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20009 and 20010: the same name gives the same map (B050)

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

map_name = "HST 1 100 SQT 0 1 0 1 SMV 0.01 0.001 1e-6 1111";
plot_flag = 1;
disp_name = 0;

% The call, exactly as you would type it:
%   map_name  - the text that describes the map, defined above
%   plot_flag - 1: plot the map
%   disp_name - 0: do not write the name of the map in the plot
%   FigNum    - the figure to plot into (omit it for no plot)
%   LineSpec  - 'r-' for red lines
%   LineWidth - 2 for thick lines
[polytopes, h_fig] = fcn_MapGen_generatePolysFromName(map_name, plot_flag, disp_name, FigNum=figNum, LineSpec='r-', LineWidth=2);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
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
assert(ishandle(h_fig));

% Check variable sizes
Npolys = 100;
assert(isequal(Npolys,length(polytopes))); 
assert(isequal(size(h_fig),[1 1]));

% Check variable values
assert(isequal(h_fig.Number,figNum));


% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: advanced demo
figNum = 10002;
titleString = sprintf('DEMO case: advanced demo');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

map_name = "HST 30 450 SQT 0 1 0 1 SMV 0.02 0.005 1e-6 1234";
plot_flag = 1;
disp_name = [1, 0.05 -0.05, 0.5 0.5 0.5, 10]; % write the name of the map at x = 0.05 and y = -0.05, in gray, with letters of size 10

color = [0 0 1];
axis_limits = [0 1 -0.1 1];
fill_info = [1 1 0 1 0.5];

% The call, exactly as you would type it:
%   Color      - the color of the lines, as [red green blue]
%   AxisLimits - [xstart xend ystart yend], with room for the name below the map
%   AxisStyle  - 'square' for square axes
%   FillInfo   - [1, red, green, blue, 0.5]: fill with this color
[polytopes, h_fig] = fcn_MapGen_generatePolysFromName(map_name, plot_flag, disp_name,...
    FigNum=figNum, LineSpec='-', LineWidth=2, Color=color, AxisLimits=axis_limits, AxisStyle='square', FillInfo=fill_info);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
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
assert(ishandle(h_fig));

% Check variable sizes
Npolys = 421;
assert(isequal(Npolys,length(polytopes))); 
assert(isequal(size(h_fig),[1 1]));

% Check variable values
assert(isequal(h_fig.Number,figNum));

assert(isequal(axis(h_fig.CurrentAxes),axis_limits));

% Make sure plot opened up: this case's figure has axes in it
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

%% TEST case: the older form, by position, gives the same map and plot
figNum = 20001;
titleString = sprintf('TEST case: the older form, by position, gives the same map and plot');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum);

map_name = "HST 1 30 SQT 0 1 0 1 SMV 0.02 0.005 1e-6 1234";
values = {figNum, 'r--', 3, [0 0.5 0], [-1 2 -1 3], 'square', [1 1 0 0 0.5]};
names  = {'FigNum','LineSpec','LineWidth','Color','AxisLimits','AxisStyle','FillInfo'};
for Nvalues = 3:7 % the older form has at least a figure, a line specification and a width
    clf(figHandle);
    namesAndValues = [names(1:Nvalues); values(1:Nvalues)];
    polytopesByName = fcn_MapGen_generatePolysFromName(map_name, 1, 0, namesAndValues{:});
    plotByName = fcn_INTERNAL_plotFacts(figHandle);

    clf(figHandle);
    polytopesByPosition = fcn_MapGen_generatePolysFromName(map_name, 1, 0, values{1:Nvalues});
    plotByPosition = fcn_INTERNAL_plotFacts(figHandle);

    assert(isequal(rmfield(polytopesByName,'cost'),rmfield(polytopesByPosition,'cost'))); % the costs are random
    assert(isequaln(plotByName,plotByPosition));
end

%% TEST case: the axis limits and the axis style, each alone and both together
figNum = 20002;
titleString = sprintf('TEST case: the axis limits and the axis style, each alone and both together');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum);

map_name = "HST 1 30 SQT 0 1 0 1 SMV 0.02 0.005 1e-6 1234";
axis_limits = [-1 2 -1 3];

% The plot without them
clf(figHandle);
fcn_MapGen_generatePolysFromName(map_name, 1, 0, FigNum=figNum);
defaultLimits = axis(figHandle.CurrentAxes);
assert(isequal(figHandle.CurrentAxes.DataAspectRatio,[1 1 1])); % equal lengths on both axes
assert(~isequal(defaultLimits,axis_limits));

% Empty ones change nothing, in both forms
clf(figHandle);
fcn_MapGen_generatePolysFromName(map_name, 1, 0, FigNum=figNum, AxisLimits=[], AxisStyle='');
assert(isequal(axis(figHandle.CurrentAxes),defaultLimits));
clf(figHandle);
fcn_MapGen_generatePolysFromName(map_name, 1, 0, figNum, 'k-', 1, [], [], []);
assert(isequal(axis(figHandle.CurrentAxes),defaultLimits));
assert(isequal(figHandle.CurrentAxes.DataAspectRatio,[1 1 1]));

for ith_form = 1:2 % by name, then by position
    % Limits alone: the lengths stay equal
    clf(figHandle);
    if ith_form==1
        fcn_MapGen_generatePolysFromName(map_name, 1, 0, FigNum=figNum, AxisLimits=axis_limits);
    else
        fcn_MapGen_generatePolysFromName(map_name, 1, 0, figNum, 'k-', 1, [0 0 0], axis_limits);
    end
    assert(isequal(axis(figHandle.CurrentAxes),axis_limits));
    assert(isequal(figHandle.CurrentAxes.DataAspectRatio,[1 1 1]));

    % Style alone: 'square' makes the box square
    clf(figHandle);
    if ith_form==1
        fcn_MapGen_generatePolysFromName(map_name, 1, 0, FigNum=figNum, AxisStyle='square');
    else
        fcn_MapGen_generatePolysFromName(map_name, 1, 0, figNum, 'k-', 1, [0 0 0], [], 'square');
    end
    assert(isequal(figHandle.CurrentAxes.PlotBoxAspectRatio,[1 1 1]));
    assert(isequal(figHandle.CurrentAxes.PlotBoxAspectRatioMode,'manual'));

    % Both together: the box is square, although x is 3 long and y is 4
    clf(figHandle);
    if ith_form==1
        fcn_MapGen_generatePolysFromName(map_name, 1, 0, FigNum=figNum, AxisLimits=axis_limits, AxisStyle='square');
    else
        fcn_MapGen_generatePolysFromName(map_name, 1, 0, figNum, 'k-', 1, [0 0 0], axis_limits, 'square');
    end
    assert(isequal(axis(figHandle.CurrentAxes),axis_limits));
    assert(isequal(figHandle.CurrentAxes.PlotBoxAspectRatio,[1 1 1]));

    % A style that sets the limits itself: the limits given still win
    clf(figHandle);
    if ith_form==1
        fcn_MapGen_generatePolysFromName(map_name, 1, 0, FigNum=figNum, AxisLimits=axis_limits, AxisStyle='tight');
    else
        fcn_MapGen_generatePolysFromName(map_name, 1, 0, figNum, 'k-', 1, [0 0 0], axis_limits, 'tight');
    end
    assert(isequal(axis(figHandle.CurrentAxes),axis_limits));
end

%% TEST case: only a figure number, by name, gives black lines
figNum = 20003;
titleString = sprintf('TEST case: only a figure number, by name, gives black lines');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

[~, h_fig] = fcn_MapGen_generatePolysFromName("HST 1 30", 1, 0, FigNum=figNum);
assert(isequal(h_fig,figHandle));
lineHandle = findobj(figHandle,'Type','line');
assert(isscalar(lineHandle) && isequal(lineHandle.Color,[0 0 0]) && isequal(lineHandle.LineStyle,'-'));

%% TEST case: an option given both ways is an error
figNum = 20004;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

values = {figNum, 'r--', 3, [0 0.5 0], [-1 2 -1 3], 'square', [1 1 0 0 0.5]};
names  = {'FigNum','LineSpec','LineWidth','Color','AxisLimits','AxisStyle','FillInfo'};
for ith_case = 1:numel(names)
    errorID = '';
    try
        fcn_MapGen_generatePolysFromName("HST 1 30", 1, 0, values{:}, names{ith_case}, values{ith_case});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:generatePolysFromName:bothForms'), '%s: error ID "%s"', names{ith_case}, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors, and open no figure
figNum = 20005;
titleString = sprintf('TEST case: inputs that are not allowed are errors, and open no figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

name = "HST 1 30";
badCalls = {
    {5, 1, 0},                                                'badMapName';
    {name, [1 1], 0},                                         'badPlotFlag';
    {name, 'a', 0},                                           'badPlotFlag';
    {name, NaN, 0},                                           'badPlotFlag';
    {name, 1, [], 'FigNum', figNum},                          'badDispName';
    {name, 1, 'a', 'FigNum', figNum},                         'badDispName';
    {name, 1, 1, 'FigNum', figNum},                           'badDispName';
    {name, 1, [1 0 0 1 0 0], 'FigNum', figNum},               'badDispName';
    {name, 1, 0, figNum},                                     'badNumberOfInputs';
    {name, 1, 0, figNum, 'r-'},                               'badNumberOfInputs';
    {name, 1, 0, figNum, 'r-', 1, [0 0 0], [], [], [], 1},    'tooManyInputs';
    {name, 1, 0, figNum, 'red', 1},                           'badPlotFormat';
    {name, 1, 0, 'FigNum', figNum, 'LineSpec', 'red'},        'badPlotFormat';
    {name, 1, 0, 'FigNum', figNum, 'AxisLimits', [0 1 0]},    'badAxisLimits';
    {name, 1, 0, 'FigNum', figNum, 'AxisLimits', [1 0 0 1]},  'badAxisLimits';
    {name, 1, 0, 'FigNum', figNum, 'AxisLimits', [0 1 1 1]},  'badAxisLimits';
    {name, 1, 0, 'FigNum', figNum, 'AxisLimits', [0 NaN 0 1]},'badAxisLimits';
    {name, 1, 0, 'FigNum', figNum, 'AxisLimits', 'abcd'},     'badAxisLimits';
    {name, 1, 0, figNum, 'r-', 1, [], [0; 1; 0; 1]},          'badAxisLimits';
    {name, 1, 0, 'FigNum', figNum, 'AxisStyle', 'round'},     'badAxisStyle';
    {name, 1, 0, 'FigNum', figNum, 'AxisStyle', 1},           'badAxisStyle';
    {name, 1, 0, figNum, 'r-', 1, [], [], 'round'},           'badAxisStyle'};
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_generatePolysFromName(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:generatePolysFromName:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);

    % Make sure plot did NOT open up
    figHandles = get(groot, 'Children');
    assert(~any(figHandles==figNum), 'case %.0f opened a figure', ith_case);
end

%% TEST case: line specifications that look like the start of an option name
figNum = 20006;
titleString = sprintf('TEST case: line specifications that look like the start of an option name');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

fcn_MapGen_generatePolysFromName("HST 1 30", 1, 0, figNum, 'c', 2); % c as in Color, but it means cyan
lineHandle = findobj(figHandle,'Type','line');
assert(isequal(lineHandle.Color,[0 1 1]));
assert(isequal(lineHandle.LineWidth,2));

%% TEST case: plot_flag decides whether the map is plotted (B037)
figNum = 20007;
titleString = sprintf('TEST case: plot_flag decides whether the map is plotted (B037)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for thisFlag = [0 2 -1] % anything but 1 is no plot
    [polytopes, h_fig] = fcn_MapGen_generatePolysFromName("HST 1 30", thisFlag, 0, FigNum=figNum);
    assert(isempty(h_fig) && numel(polytopes)==30);
    [~, h_fig] = fcn_MapGen_generatePolysFromName("HST 1 30", thisFlag, 0, figNum, 'k-', 1);
    assert(isempty(h_fig));
    assert(isempty(findall(groot,'Type','figure','Number',figNum)));
end

[~, h_fig] = fcn_MapGen_generatePolysFromName("HST 1 30", 1, 0, FigNum=figNum);
assert(isequal(h_fig.Number,figNum));

%% TEST case: extra spaces in the name do no harm
figNum = 20008;
titleString = sprintf('TEST case: extra spaces in the name do no harm');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes1 = fcn_MapGen_generatePolysFromName("HST 1 30 SQT 0 1 0 1 SMV 0.02 0.005 1e-6 1234", 0, 0);
polytopes2 = fcn_MapGen_generatePolysFromName(' HST  1 30 SQT 0  1 0 1   SMV 0.02 0.005 1e-6 1234 ', 0, 0);
assert(isequal({polytopes1.vertices},{polytopes2.vertices}));

%% TEST case: the same name gives exactly the same map, costs included (B050)
figNum = 20009;
titleString = sprintf('TEST case: the same name gives exactly the same map, costs included (B050)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% With shrinking, without it, and without trimming
mapNames = ["HST 1 100 SQT 0 1 0 1 SMV 0.01 0.001 1e-6 1111", "HST 1 100 SQT 0 1 0 1", "HST 1 100"];
for map_name = mapNames
    rng(5);  firstMap = fcn_MapGen_generatePolysFromName(map_name, 0, 0);
    rng(6);  rand(1,10); % other random numbers in between
    secondMap = fcn_MapGen_generatePolysFromName(map_name, 0, 0);
    assert(isequal(firstMap,secondMap));
    assert(numel(unique([firstMap.cost]))==numel(firstMap)); % and not all the same cost
end

%% TEST case: a name gives the same costs as in earlier releases (B050)
figNum = 20010;
titleString = sprintf('TEST case: a name gives the same costs as in earlier releases (B050)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The numbers come from release MapGenClass_v2026_12_25
polytopes = fcn_MapGen_generatePolysFromName("HST 1 100 SQT 0 1 0 1 SMV 0.01 0.001 1e-6 1111", 0, 0);
expectedCosts = [0.834302388878400 0.649246948283128 0.124141711680993 0.227104532123558 0.981418009506825];
assert(max(abs([polytopes(1:4).cost polytopes(end).cost]-expectedCosts))<1e-12);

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

map_name = "HST 1 100 SQT 0 1 0 1 SMV 0.01 0.001 1e-6 1111";
plot_flag = 1; 
disp_name = 0; 

line_style = 'r-';
line_width = 2;

% Call the function
[polytopes, h_fig] = fcn_MapGen_generatePolysFromName(map_name, plot_flag, disp_name, FigNum=[], LineSpec=line_style, LineWidth=line_width);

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
assert(isempty(h_fig));

% Check variable sizes
Npolys = 100;
assert(isequal(Npolys,length(polytopes))); 
% assert(isempty((size(h_fig),[1 1]));

% Check variable values
% assert(isequal(h_fig.Number,figNum));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

map_name = "HST 1 100 SQT 0 1 0 1 SMV 0.01 0.001 1e-6 1111";
plot_flag = 1; 
disp_name = 0; 

line_style = 'r-';
line_width = 2;

% Call the function
[polytopes, h_fig] = fcn_MapGen_generatePolysFromName(map_name, plot_flag, disp_name, FigNum=-1, LineSpec=line_style, LineWidth=line_width);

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
assert(isempty(h_fig));

% Check variable sizes
Npolys = 100;
assert(isequal(Npolys,length(polytopes))); 
% assert(isempty((size(h_fig),[1 1]));

% Check variable values
% assert(isequal(h_fig.Number,figNum));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

map_name = "HST 1 100 SQT 0 1 0 1 SMV 0.01 0.001 1e-6 1111";
plot_flag = 1; 
disp_name = 0; 

line_style = 'r-';
line_width = 2;

Niterations = 10;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [polytopes, h_fig] = fcn_MapGen_generatePolysFromName(map_name, plot_flag, disp_name, FigNum=[], LineSpec=line_style, LineWidth=line_width);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [polytopes, h_fig] = fcn_MapGen_generatePolysFromName(map_name, plot_flag, disp_name, FigNum=-1, LineSpec=line_style, LineWidth=line_width);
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

    %% Fails because there is no such axis style
    fcn_MapGen_generatePolysFromName("HST 1 30", 1, 0, FigNum=1, AxisStyle='round');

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


%% fcn_INTERNAL_plotFacts
function facts = fcn_INTERNAL_plotFacts(figHandle)
% What the plot in a figure looks like: its lines, fills and axes
axesHandle = figHandle.CurrentAxes;
lineHandle = findobj(axesHandle,'Type','line');
facts = {lineHandle.XData, lineHandle.YData, lineHandle.Color, lineHandle.LineStyle, lineHandle.LineWidth, ...
    numel(findall(axesHandle,'Type','patch')), axis(axesHandle), axesHandle.PlotBoxAspectRatio, axesHandle.DataAspectRatioMode};
end % Ends fcn_INTERNAL_plotFacts
