% script_test_fcn_MapGen_polytopeGenerateOneRandomPoly
% Tests: fcn_MapGen_polytopeGenerateOneRandomPoly
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_06_27 by Sean Brennan, sbrennan@psu.edu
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
% - Calls use the new form, with FigNum=
% - Added TEST cases 20001 to 20002: the older form, both forms at once
%   % Checks each case's own figure, not gcf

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

% The call, exactly as you would type it:
%   FigNum - the figure to plot into (omit it for no plot)
onePolytope = fcn_MapGen_polytopeGenerateOneRandomPoly(FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(onePolytope));
assert(isfield(onePolytope,'vertices'));
assert(isfield(onePolytope,'xv'));
assert(isfield(onePolytope,'yv'));
assert(isfield(onePolytope,'distances'));
assert(isfield(onePolytope,'mean'));
assert(isfield(onePolytope,'area'));
assert(isfield(onePolytope,'max_radius'));
assert(isfield(onePolytope,'min_radius'));
assert(isfield(onePolytope,'mean_radius'));
assert(isfield(onePolytope,'radii'));
assert(isfield(onePolytope,'cost'));
assert(isfield(onePolytope,'parent_poly_id'));

% Check variable sizes
assert(isequal(1,length(onePolytope))); 

% Check variable values
% (can't - randomly generated!)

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

% (this function has no required inputs)
byName = cell(1,1);     % all outputs
byPosition = cell(1,1);

% The same random numbers for each call, for functions that use them
rng(1);
[byName{:}] = fcn_MapGen_polytopeGenerateOneRandomPoly(FigNum=figNum);
NobjectsByName = numel(findobj(figHandle));

clf(figHandle);
rng(1);
[byPosition{:}] = fcn_MapGen_polytopeGenerateOneRandomPoly(figNum);
assert(isequaln(byPosition,byName));
assert(isequal(numel(findobj(figHandle)),NobjectsByName));
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

% The same without a figure, and in fast mode
for thisFigNum = {[],-1}
    rng(1);
    [byName{:}] = fcn_MapGen_polytopeGenerateOneRandomPoly(FigNum=thisFigNum{1});
    rng(1);
    [byPosition{:}] = fcn_MapGen_polytopeGenerateOneRandomPoly(thisFigNum{1});
    assert(isequaln(byPosition,byName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20002;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% (this function has no required inputs)
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopeGenerateOneRandomPoly(bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeGenerateOneRandomPoly:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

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

% Call the function
onePolytope = fcn_MapGen_polytopeGenerateOneRandomPoly(FigNum=[]);

% Check variable types
assert(isstruct(onePolytope));
assert(isfield(onePolytope,'vertices'));
assert(isfield(onePolytope,'xv'));
assert(isfield(onePolytope,'yv'));
assert(isfield(onePolytope,'distances'));
assert(isfield(onePolytope,'mean'));
assert(isfield(onePolytope,'area'));
assert(isfield(onePolytope,'max_radius'));
assert(isfield(onePolytope,'min_radius'));
assert(isfield(onePolytope,'mean_radius'));
assert(isfield(onePolytope,'radii'));
assert(isfield(onePolytope,'cost'));
assert(isfield(onePolytope,'parent_poly_id'));

% Check variable sizes
assert(isequal(1,length(onePolytope))); 

% Check variable values
% (can't - randomly generated!)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Call the function
onePolytope = fcn_MapGen_polytopeGenerateOneRandomPoly(FigNum=-1);

% Check variable types
assert(isstruct(onePolytope));
assert(isfield(onePolytope,'vertices'));
assert(isfield(onePolytope,'xv'));
assert(isfield(onePolytope,'yv'));
assert(isfield(onePolytope,'distances'));
assert(isfield(onePolytope,'mean'));
assert(isfield(onePolytope,'area'));
assert(isfield(onePolytope,'max_radius'));
assert(isfield(onePolytope,'min_radius'));
assert(isfield(onePolytope,'mean_radius'));
assert(isfield(onePolytope,'radii'));
assert(isfield(onePolytope,'cost'));
assert(isfield(onePolytope,'parent_poly_id'));

% Check variable sizes
assert(isequal(1,length(onePolytope))); 

% Check variable values
% (can't - randomly generated!)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    onePolytope = fcn_MapGen_polytopeGenerateOneRandomPoly(FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    onePolytope = fcn_MapGen_polytopeGenerateOneRandomPoly(FigNum=-1);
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