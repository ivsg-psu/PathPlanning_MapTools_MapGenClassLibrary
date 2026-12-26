% script_test_fcn_MapGen_plotPolytopes
% Tests function: fcn_MapGen_plotPolytopes
%
% IVSG template: test script v1.2 (2026-12-12)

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
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with options by name
% - Added TEST cases 20003 to 20008: the older form, both forms at once,
%   % text formats that look like option names, the current figure, and
%   % inputs that are refused
% - Checks each case's own figure, not gcf
% - Took out a copy of another function's FAST cases, which was commented out
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20009 to 20011: columns and matrices of polytopes, no
%   % polytopes, one point, a figure without a number, a very small polytope
% - Added FAST case 80001: a figure number of -1 plots nothing (B035)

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
figHandle = figure(figNum); clf(figHandle);

clear polytopes plotFormat
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

plotFormat.LineWidth = 3;
plotFormat.MarkerSize = 10;
plotFormat.LineStyle = '-';

% The call, exactly as you would type it:
%   polytopes  - the polytopes to plot, defined above
%   PlotFormat - how the lines look, defined above
%   FigNum     - the figure to plot into (omit it to use the current one)
h_plot = fcn_MapGen_plotPolytopes(polytopes, PlotFormat=plotFormat, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(ishandle(h_plot));

% Check variable sizes
assert(size(h_plot,1)==1);
assert(size(h_plot,2)==1);

% Check variable values
assert(isequal(h_plot.Parent.Parent.Number, figNum));


% Make sure the plot is in this case's figure
assert(isequal(ancestor(h_plot,'figure'),figHandle));

%% DEMO case: advanced example
figNum = 10002;
titleString = sprintf('DEMO case: advanced example');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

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

clear plotFormat
plotFormat.LineWidth = 3;
plotFormat.MarkerSize = 10;
plotFormat.LineStyle = '-';
plotFormat.Color = [0.5 0 0];

% The call, exactly as you would type it (see the first demo)
h_plot = fcn_MapGen_plotPolytopes(polytopes, PlotFormat=plotFormat, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(ishandle(h_plot));

% Check variable sizes
assert(size(h_plot,1)==1);
assert(size(h_plot,2)==1);

% Check variable values
assert(isequal(h_plot.Parent.Parent.Number, figNum));


% Make sure the plot is in this case's figure
assert(isequal(ancestor(h_plot,'figure'),figHandle));

%% DEMO case: advanced example with fill
figNum = 10003;
titleString = sprintf('DEMO case: advanced example with fill');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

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

clear plotFormat
plotFormat.LineWidth = 3;
plotFormat.MarkerSize = 10;
plotFormat.LineStyle = '-';
plotFormat.Color = [0 0 0];

fillFormat = [1 0 0 0 0.5];

% The call, exactly as you would type it:
%   FillFormat - [1, red, green, blue, 0.5]: fill with this color
h_plot = fcn_MapGen_plotPolytopes(polytopes, PlotFormat=plotFormat, FillFormat=fillFormat, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(ishandle(h_plot));

% Check variable sizes
assert(size(h_plot,1)==1);
assert(size(h_plot,2)==1);

% Check variable values
assert(isequal(h_plot.Parent.Parent.Number, figNum));


% Make sure the plot is in this case's figure, with every polytope filled
assert(isequal(ancestor(h_plot,'figure'),figHandle));
assert(isequal(numel(findall(figHandle,'Type','patch')),numel(polytopes)));


%% DEMO case: advanced example with fill and overlap
figNum = 10004;
titleString = sprintf('DEMO case: advanced example with fill and overlap');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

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

clear plotFormat
plotFormat.LineWidth = 3;
plotFormat.MarkerSize = 10;
plotFormat.LineStyle = '-';
plotFormat.Color = [0 0 0];

fillFormat = [1 0 0 0 0.5];

% Call the function once
h_plot = fcn_MapGen_plotPolytopes(polytopes, PlotFormat=plotFormat, FillFormat=fillFormat, FigNum=figNum);

% Call it again: the second map is drawn over the first, in green
fcn_MapGen_plotPolytopes(polytopes2, PlotFormat='g-', FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(ishandle(h_plot));

% Check variable sizes
assert(size(h_plot,1)==1);
assert(size(h_plot,2)==1);

% Check variable values
assert(isequal(h_plot.Parent.Parent.Number, figNum));


% Make sure the plots are in this case's figure
assert(isequal(ancestor(h_plot,'figure'),figHandle));
assert(isequal(numel(findall(figHandle,'Type','line')),2));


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
figHandle = figure(figNum); clf(figHandle);
otherFigNum = 20002;
otherFigHandle = figure(otherFigNum); clf(otherFigHandle); % for automatic testing only: makes another figure current

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% Call the function
h_plot = fcn_MapGen_plotPolytopes(polytopes, PlotFormat='r', FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(ishandle(h_plot));

% Check variable values: the line is in figNum, and the other figure has
% no lines
assert(isequal(h_plot.Parent.Parent.Number, figNum));
assert(isempty(findobj(otherFigHandle,'Type','line')));
close(otherFigHandle);

%% TEST case: the older form, by position, gives the same plot
figNum = 20003;
titleString = sprintf('TEST case: the older form, by position, gives the same plot');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(1).cost = 0.3;
plotFormat = struct('LineWidth',2,'Color',[0 0.5 1]);

for thisFormat = {'r-', 'p', [0 1 0], plotFormat}
    for thisFill = {[], [1 1 0 0 0.5]}
        clf(figHandle);
        lineByName = fcn_MapGen_plotPolytopes(polytopes, PlotFormat=thisFormat{1}, FillFormat=thisFill{1}, FigNum=figNum);
        byName = {lineByName.XData, lineByName.YData, lineByName.Color, lineByName.LineStyle, lineByName.LineWidth, lineByName.Marker, axis(lineByName.Parent), numel(findall(figHandle,'Type','patch'))};
        clf(figHandle);
        lineByPosition = fcn_MapGen_plotPolytopes(polytopes, thisFormat{1}, thisFill{1}, figNum);
        byPosition = {lineByPosition.XData, lineByPosition.YData, lineByPosition.Color, lineByPosition.LineStyle, lineByPosition.LineWidth, lineByPosition.Marker, axis(lineByPosition.Parent), numel(findall(figHandle,'Type','patch'))};
        assert(isequaln(byName,byPosition));
    end
end

% Some options by position, the rest by name
clf(figHandle);
h_plot = fcn_MapGen_plotPolytopes(polytopes, 'g--', FigNum=figNum);
assert(isequal(h_plot.Color,[0 1 0]));
assert(isequal(h_plot.LineStyle,'--'));
assert(isequal(ancestor(h_plot,'figure'),figHandle));

%% TEST case: an option given both ways is an error
figNum = 20004;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytope = struct('vertices',[0 0; 4 2; 2 4; 0 0],'cost',0.3);
bothWays = {{'r', 'PlotFormat','b'}; {[], [1 1 0 0 1], 'FillFormat',[1 0 0 1 1]}; {'r', [], figNum, 'FigNum',figNum}; {[], [], -1, 'FigNum',-1}};
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_plotPolytopes(polytope, bothWays{ith_case}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:plotPolytopes:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: without a figure number, plots into the current figure
figNum = 20005;
titleString = sprintf('TEST case: without a figure number, plots into the current figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
close all;
figHandle = figure(figNum);

polytope = struct('vertices',[0 0; 4 2; 2 4; 0 0]);
linesPlotted = [fcn_MapGen_plotPolytopes(polytope), ...
    fcn_MapGen_plotPolytopes(polytope, 'r'), ...
    fcn_MapGen_plotPolytopes(polytope, 'p'), ...
    fcn_MapGen_plotPolytopes(polytope, 'p', [])];
for ith_line = 1:numel(linesPlotted)
    assert(isequal(ancestor(linesPlotted(ith_line),'figure'),figHandle));
end
assert(isequal(linesPlotted(1).Color,[0 0 0])); % black, if no format is given
assert(isequal(linesPlotted(2).Color,[1 0 0]));
assert(isequal(linesPlotted(3).Marker,'pentagram'));
assert(isequal(linesPlotted(4).Marker,'pentagram'));

%% TEST case: a polytope that is not closed off is closed in the plot
figNum = 20006;
titleString = sprintf('TEST case: a polytope that is not closed off is closed in the plot');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

h_plot = fcn_MapGen_plotPolytopes(struct('vertices',[0 0; 4 2; 2 4]), FigNum=figNum);
assert(isequaln([h_plot.XData' h_plot.YData'],[0 0; 4 2; 2 4; 0 0; NaN NaN]));

%% TEST case: plot formats that are not allowed are errors, and open no figure
figNum = 20007;
titleString = sprintf('TEST case: plot formats that are not allowed are errors, and open no figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytope = struct('vertices',[0 0; 4 2; 2 4; 0 0]);
badFormats = {'f'; 'red'; 'tooLong'; "r-"; {'r-'}; true};
for ith_case = 1:size(badFormats,1)
    for ith_form = 1:2
        errorID = '';
        try
            if ith_form==1
                fcn_MapGen_plotPolytopes(polytope, PlotFormat=badFormats{ith_case}, FigNum=figNum);
            else
                fcn_MapGen_plotPolytopes(polytope, badFormats{ith_case}, [], figNum);
            end
        catch ME
            errorID = ME.identifier;
        end
        assert(strcmp(errorID,'MapGen:plotPolytopes:badPlotFormat'), 'case %.0f: error ID "%s"', ith_case, errorID);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: too many inputs, and option names that do not exist, are errors
figNum = 20008;
titleString = sprintf('TEST case: too many inputs, and option names that do not exist, are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytope = struct('vertices',[0 0; 4 2; 2 4; 0 0]);
badCalls = {{'r', [], figNum, 1}; {'Format', 'r', 'FigNum', figNum}; {'FigNum', figNum, 'Format', 'r'}; {'PlotFormat'}};
for ith_case = 1:size(badCalls,1)
    flagErrorThrown = false;
    try
        fcn_MapGen_plotPolytopes(polytope, badCalls{ith_case}{:});
    catch
        flagErrorThrown = true;
    end
    assert(flagErrorThrown, 'case %.0f should have been refused', ith_case);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: a row, a column and a matrix of polytopes are all plotted completely (B035)
figNum = 20009;
titleString = sprintf('TEST case: a row, a column and a matrix of polytopes are all plotted completely (B035)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum);

% Four triangles, side by side
clear polytopes
for ith_poly = 1:4
    polytopes(ith_poly).vertices = [0 0; 1 0; 1 1; 0 0] + [2*ith_poly 0]; %#ok<SAGROW>
    polytopes(ith_poly).cost = 0.5;
end
expectedX = [];
for ith_poly = 1:4
    expectedX = [expectedX, polytopes(ith_poly).vertices(:,1)', NaN]; %#ok<AGROW>
end
for thisArray = {polytopes, polytopes', reshape(polytopes,2,2)}
    clf(figHandle);
    h_plot = fcn_MapGen_plotPolytopes(thisArray{1}, FillFormat=[1 1 0 0 0.5], FigNum=figNum);
    assert(isequaln(h_plot.XData,expectedX));
    assert(isequal(numel(findall(figHandle,'Type','patch')),4));
end

%% TEST case: no polytopes give an empty plot, and one point gives a dot
figNum = 20010;
titleString = sprintf('TEST case: no polytopes give an empty plot, and one point gives a dot');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

h_plot = fcn_MapGen_plotPolytopes(struct('vertices',{}), FillFormat=[1 1 0 0 0.5], FigNum=figNum);
assert(isscalar(h_plot) && all(isnan(h_plot.XData)));

h_plot = fcn_MapGen_plotPolytopes(struct('vertices',[1 2]), FigNum=figNum);
assert(isequal(h_plot.Marker,'.'));
h_plot = fcn_MapGen_plotPolytopes(struct('vertices',[1 2]), 'ro', [], figNum); % a marker that is given is kept
assert(isequal(h_plot.Marker,'o'));

% A very small polytope that is not closed off is closed too
h_plot = fcn_MapGen_plotPolytopes(struct('vertices',1e-8*[0 0; 1 0; 1 1]), FigNum=figNum);
assert(isequaln(h_plot.XData,1e-8*[0 1 1 0 NaN]));

%% TEST case: works in a current figure that has no number
figNum = 20011;
titleString = sprintf('TEST case: works in a current figure that has no number');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
close all;
figHandle = figure('IntegerHandle','off');

h_plot = fcn_MapGen_plotPolytopes(struct('vertices',[0 0; 4 2; 2 4; 0 0]));
assert(isequal(ancestor(h_plot,'figure'),figHandle));
close(figHandle);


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

%% FAST case: a figure number of -1 plots nothing (B035)
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
close all;

polytope = struct('vertices',[0 0; 4 2; 2 4; 0 0]);
assert(isempty(fcn_MapGen_plotPolytopes(polytope, FigNum=-1)));
assert(isempty(fcn_MapGen_plotPolytopes(polytope, 'r', [], -1)));
assert(isempty(findall(groot,'Type','figure')));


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

    %% Fails because 'red' is not a plot format
    fcn_MapGen_plotPolytopes(struct('vertices',[0 0; 1 0; 1 1; 0 0]), PlotFormat='red');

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

