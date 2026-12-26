% script_test_fcn_MapGen_plotFormatFromText
% Tests: fcn_MapGen_plotFormatFromText
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of script
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20005 20006


% TO-DO:
%
% (none)


%% Set up the workspace
close all

%% Code demos start here
% DEMO figures start with 1

fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: read a red dashed line with circles
figNum = 10001;
titleString = sprintf('DEMO case: read a red dashed line with circles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The call, exactly as you would type it:
%   'r--o'          - the plot format to read
%   'myOwnFunction' - the name of the function that asks, for the error
plotFormat = fcn_MapGen_plotFormatFromText('r--o', 'myOwnFunction');

% For automatic testing only: check the results
assert(isequal(plotFormat,struct('LineStyle','--','Color',[1 0 0],'Marker','o')));

%% Test cases start here. These are very simple, usually trivial
% Figures start with 2

fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: every format gives what MATLAB's plot command gives
figNum = 20001;
titleString = sprintf('TEST case: every format gives what MATLAB''s plot command gives');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes('Parent',figHandle);

for thisColor = {'','b','g','r','c','m','y','k','w'}
    for thisLine = {'','--','-.','-',':'}
        for thisMarker = {'','.','o','x','+','*','s','d','v','^','<','>','p','h'}
            formatText = [thisColor{1} thisLine{1} thisMarker{1}];
            if isempty(formatText) || strcmp(formatText,'-.') && strcmp(thisLine{1},'-')
                continue % nothing to read, or '-' and '.', which together mean '-.'
            end
            plotFormat = fcn_MapGen_plotFormatFromText(formatText, 'test');
            lineHandle = plot(axesHandle, [0 1], [0 1], formatText);

            assert(isequal(isfield(plotFormat,'Color'),~isempty(thisColor{1})));
            if isfield(plotFormat,'Color')
                assert(isequal(plotFormat.Color,lineHandle.Color), '%s', formatText);
            end
            if isfield(plotFormat,'LineStyle')
                assert(isequal(plotFormat.LineStyle,lineHandle.LineStyle), '%s', formatText);
            end
            if isfield(plotFormat,'Marker')
                % MATLAB gives the long names of some markers
                longNames = {'s','square'; 'd','diamond'; 'p','pentagram'; 'h','hexagram'};
                markerName = plotFormat.Marker;
                if any(strcmp(markerName,longNames(:,1)))
                    markerName = longNames{strcmp(markerName,longNames(:,1)),2};
                end
                assert(isequal(markerName,lineHandle.Marker), '%s', formatText);
            end
        end
    end
end
close(figHandle);

%% TEST case: the order of the parts does not matter, and text can be a string
figNum = 20002;
titleString = sprintf('TEST case: the order of the parts does not matter, and text can be a string');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

expected = fcn_MapGen_plotFormatFromText('b-.s', 'test');
assert(isequal(fcn_MapGen_plotFormatFromText('-.sb', 'test'),expected));
assert(isequal(fcn_MapGen_plotFormatFromText('sb-.', 'test'),expected));
assert(isequal(fcn_MapGen_plotFormatFromText("b-.s", 'test'),expected));

%% TEST case: no format gives an empty result
figNum = 20003;
titleString = sprintf('TEST case: no format gives an empty result');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(isempty(fcn_MapGen_plotFormatFromText('', 'test')));
assert(isempty(fcn_MapGen_plotFormatFromText([], 'test')));

%% TEST case: text that is not a plot format is an error
figNum = 20004;
titleString = sprintf('TEST case: text that is not a plot format is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badFormats = {'red'; 'q'; 'r 1'; 'B'; 5; {'r-'}; struct('Color',[1 0 0]); ["r" "b"]};
for ith_case = 1:size(badFormats,1)
    errorID = '';
    try
        fcn_MapGen_plotFormatFromText(badFormats{ith_case}, 'plotPolytopes');
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:plotPolytopes:badPlotFormat'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

%% TEST case: the same part twice is an error, as in MATLAB's plot
figNum = 20005;
titleString = sprintf('TEST case: the same part twice is an error, as in MATLAB''s plot');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% (each of these is an error in plot(0,0,...) as well)
badFormats = {'rg','rr','ox','---','-:','r-r','o_'};
for ith_case = 1:numel(badFormats)
    errorID = '';
    try
        fcn_MapGen_plotFormatFromText(badFormats{ith_case}, "plotPolytopes"); % the name can be a string
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:plotPolytopes:badPlotFormat'), 'case %.0f: error ID "%s"', ith_case, errorID);
    plotAlsoStops = false;
    try
        testFigure = figure('Visible','off');
        plot(axes('Parent',testFigure),0,0,badFormats{ith_case});
    catch
        plotAlsoStops = true;
    end
    close(testFigure);
    assert(plotAlsoStops, 'case %.0f', ith_case);
end

%% TEST case: the markers _ and |
figNum = 20006;
titleString = sprintf('TEST case: the markers _ and |');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

plotFormat = fcn_MapGen_plotFormatFromText('b_', 'plotPolytopes');
assert(isequal(plotFormat.Marker,'_') && isequal(plotFormat.Color,[0 0 1]));
plotFormat = fcn_MapGen_plotFormatFromText('-|', 'plotPolytopes');
assert(isequal(plotFormat.Marker,'|') && isequal(plotFormat.LineStyle,'-'));

%% Fast Mode Tests
% Figures start with 8

fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');
% (none: this function has no fast mode)

%% BUG cases
% All bug case figures start with the number 9

%% Fail conditions
if 1==0

    %% Fails because 'e' is not part of a plot format
    fcn_MapGen_plotFormatFromText('red', 'myOwnFunction');

end

%% Functions follow
% (none)
