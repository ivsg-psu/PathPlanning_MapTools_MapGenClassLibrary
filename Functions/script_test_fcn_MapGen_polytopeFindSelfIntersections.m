% script_test_fcn_MapGen_polytopeFindSelfIntersections
% Tests: fcn_MapGen_polytopeFindSelfIntersections
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_08_02 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan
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
% - Added TEST cases 20005 to 20008: the older form, both forms at once, and
%   % refused inputs. Checks each case's own figure, not gcf
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20009 20010 20011 20012 20013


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

%% DEMO case: self-intersection
figNum = 10001;
titleString = sprintf('DEMO case: self-intersection');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];

[verticesIncludingSelfIntersections, flag_wasIntersection] = ...
    fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(verticesIncludingSelfIntersections));
assert(isnumeric(flag_wasIntersection));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(size(verticesIncludingSelfIntersections,1)>=Nvertices); 
assert(size(verticesIncludingSelfIntersections,2)==2); 
assert(size(flag_wasIntersection,1)==1); 
assert(size(flag_wasIntersection,2)==1); 

% Check variable values
assert(isequal(round(verticesIncludingSelfIntersections,4),round(...
    [...
    0         0
    1.0000         0
    0.6667    1.0000
    0.5000    1.5000
    1.0000    1.0000
    0.6667    1.0000
         0    1.0000
         0         0]...
    ,4)));
assert(isequal(flag_wasIntersection,1));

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

%% TEST case: simple crossing at origin
figNum = 20001;
titleString = sprintf('TEST case: simple crossing at origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [-1 0; 1 0; 0 -1; 0 1; -1 0];

[verticesIncludingSelfIntersections, flag_wasIntersection] = ...
    fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(verticesIncludingSelfIntersections));
assert(isnumeric(flag_wasIntersection));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(size(verticesIncludingSelfIntersections,1)>=Nvertices); 
assert(size(verticesIncludingSelfIntersections,2)==2); 
assert(size(flag_wasIntersection,1)==1); 
assert(size(flag_wasIntersection,2)==1); 

% Check variable values
assert(isequal(round(verticesIncludingSelfIntersections,4),round(...
    [...
    -1     0
    0     0
    1     0
    0    -1
    0     0
    0     1
    -1     0
    ]...
    ,4)));
assert(isequal(flag_wasIntersection,1));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

%% TEST case: no crossings
figNum = 20002;
titleString = sprintf('TEST case: no crossings');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [-1 0; 0 -1; 1 0; 0 1; -1 0];

[verticesIncludingSelfIntersections, flag_wasIntersection] = ...
    fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(verticesIncludingSelfIntersections));
assert(isnumeric(flag_wasIntersection));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(size(verticesIncludingSelfIntersections,1)>=Nvertices); 
assert(size(verticesIncludingSelfIntersections,2)==2); 
assert(size(flag_wasIntersection,1)==1); 
assert(size(flag_wasIntersection,2)==1); 

% Check variable values
assert(isequal(verticesIncludingSelfIntersections,vertices));
assert(isequal(flag_wasIntersection,0));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

%% TEST case: touch crossing at start/end
figNum = 20003;
titleString = sprintf('TEST case: touch crossing at start/end');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 0 -1; 0 1; -1 0; 0 0];

[verticesIncludingSelfIntersections, flag_wasIntersection] = ...
    fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(verticesIncludingSelfIntersections));
assert(isnumeric(flag_wasIntersection));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(size(verticesIncludingSelfIntersections,1)>=Nvertices); 
assert(size(verticesIncludingSelfIntersections,2)==2); 
assert(size(flag_wasIntersection,1)==1); 
assert(size(flag_wasIntersection,2)==1); 

% Check variable values
assert(isequal(round(verticesIncludingSelfIntersections,4),round(...
    [...
     0     0
     1     0
     0    -1
     0     0
     0     1
    -1     0
     0     0
    ]...
    ,4)));
assert(isequal(flag_wasIntersection,1));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

%% TEST case: Double crossing at origin
figNum = 20003;
titleString = sprintf('TEST case: Double crossing at origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [-1 0; 1 0; 1 -1; -2 2; -2 -2; 2 2; -1 0];

[verticesIncludingSelfIntersections, flag_wasIntersection] = ...
    fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(verticesIncludingSelfIntersections));
assert(isnumeric(flag_wasIntersection));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(size(verticesIncludingSelfIntersections,1)>=Nvertices); 
assert(size(verticesIncludingSelfIntersections,2)==2); 
assert(size(flag_wasIntersection,1)==1); 
assert(size(flag_wasIntersection,2)==1); 

% Check variable values
assert(isequal(round(verticesIncludingSelfIntersections,4),round(...
    [...
   -1.0000         0
         0         0
    1.0000         0
    1.0000   -1.0000
         0         0
   -0.4000    0.4000
   -2.0000    2.0000
   -2.0000   -2.0000
         0         0
    2.0000    2.0000
   -0.4000    0.4000
   -1.0000         0
    ]...
    ,4)));
assert(isequal(flag_wasIntersection,1));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20005;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 1; 1 0; 0 1; 0 0]; % two edges cross
byName = cell(1,2);     % all outputs
byPosition = cell(1,2);

% The same random numbers for each call, for functions that use them
rng(1);
[byName{:}] = fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=figNum);
NobjectsByName = numel(findobj(figHandle));

clf(figHandle);
rng(1);
[byPosition{:}] = fcn_MapGen_polytopeFindSelfIntersections(vertices, figNum);
assert(isequaln(byPosition,byName));
assert(isequal(numel(findobj(figHandle)),NobjectsByName));
assert(~isempty(findobj(figHandle,'Type','axes'))); % in this case's own figure, not gcf

% The same without a figure, and in fast mode
for thisFigNum = {[],-1}
    rng(1);
    [byName{:}] = fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=thisFigNum{1});
    rng(1);
    [byPosition{:}] = fcn_MapGen_polytopeFindSelfIntersections(vertices, thisFigNum{1});
    assert(isequaln(byPosition,byName));
end

%% TEST case: the figure number given both ways is an error
figNum = 20006;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 1 1; 1 0; 0 1; 0 0]; % two edges cross
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_polytopeFindSelfIntersections(vertices, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeFindSelfIntersections:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed are errors
figNum = 20007;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vertices = [0 0; 1 1; 1 0; 0 1; 0 0]; % two edges cross
goodInputs = {vertices};

% Input 1: vertices
badValues = {
    'text';                       % text
    {1 2};                        % a cell array
    [];                           % nothing
    [1 2 3];                      % three columns
    [0 0; NaN 1];                 % a NaN
    true(3,2);                    % true and false
    cat(3,[0 0; 1 1],[0 0; 1 1])  % two matrices, stacked
    };
for ith_case = 1:numel(badValues)
    theseInputs = goodInputs;
    theseInputs{1} = badValues{ith_case};
    errorID = '';
    try
        fcn_MapGen_polytopeFindSelfIntersections(theseInputs{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopeFindSelfIntersections:badVertices'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

%% TEST case: debug mode plots each step, and gives the same result
figNum = 20008;
titleString = sprintf('TEST case: debug mode plots each step, and gives the same result');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vertices = [0 0; 1 1; 1 0; 0 1; 0 0];
expectedVertices = fcn_MapGen_polytopeFindSelfIntersections(vertices);

% Debug mode is on only if both settings are given. Put them back afterward
oldCheck = getenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS');
oldDebug = getenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG');
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS','1');
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG','1');
errorMessage = '';
try
    debugVertices = fcn_MapGen_polytopeFindSelfIntersections(vertices);
catch ME
    errorMessage = ME.message;
end
setenv('MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS',oldCheck);
setenv('MATLABFLAG_MAPGEN_FLAG_DO_DEBUG',oldDebug);
assert(isempty(errorMessage), 'Debug mode stopped: %s', errorMessage);
assert(isequal(debugVertices,expectedVertices));

%% TEST case: the size and place of the outline do not matter
figNum = 20009;
titleString = sprintf('TEST case: the size and place of the outline do not matter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

bowTie = [0 0; 1 1; 1 0; 0 1; 0 0];
expectedVertices = [0 0; 0.5 0.5; 1 1; 1 0; 0.5 0.5; 0 1; 0 0];
house = [0 0; 2 0; 2 1; 1 1.7; 0 1; 0 0]; % does not cross itself
for thisCase = {1e-9 [0 0]; 1e-5 [0 0]; 1e6 [0 0]; 100 [5e5 4e6]}'
    [withCrossings, flagCrosses] = fcn_MapGen_polytopeFindSelfIntersections(bowTie*thisCase{1}+thisCase{2});
    assert(isequal(size(withCrossings),[7 2]) && flagCrosses==1, 'size %g', thisCase{1});
    assert(max(abs((withCrossings-thisCase{2})/thisCase{1}-expectedVertices),[],'all')<1e-9);
    outline = house*thisCase{1}+thisCase{2};
    [withCrossings, flagCrosses] = fcn_MapGen_polytopeFindSelfIntersections(outline);
    assert(isequal(withCrossings,outline) && flagCrosses==0, 'size %g', thisCase{1});
end

%% TEST case: an outline that is not closed keeps all its points
figNum = 20010;
titleString = sprintf('TEST case: an outline that is not closed keeps all its points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for thisCase = {[1 2]; [0 0; 1 1]; [0 0; 1 0; 1 1]}'
    [withCrossings, flagCrosses] = fcn_MapGen_polytopeFindSelfIntersections(thisCase{1});
    assert(isequal(withCrossings,thisCase{1}) && flagCrosses==0);
end
[withCrossings, flagCrosses] = fcn_MapGen_polytopeFindSelfIntersections([0 0; 1 1; 1 0; 0 1]);
assert(max(abs(withCrossings-[0 0; 0.5 0.5; 1 1; 1 0; 0.5 0.5; 0 1]),[],'all')<1e-12 && flagCrosses==1);

%% TEST case: a corner repeated right after itself is not a self-intersection
figNum = 20011;
titleString = sprintf('TEST case: a corner repeated right after itself is not a self-intersection');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

square = [0 0; 1 0; 1 1; 0 1; 0 0];
[withCrossings, flagCrosses] = fcn_MapGen_polytopeFindSelfIntersections(square([1 2 2 3 3 3 4 5],:));
assert(isequal(withCrossings,square) && flagCrosses==0);
% With a real crossing too
[withCrossings, flagCrosses] = fcn_MapGen_polytopeFindSelfIntersections([0 0; 1 1; 1 1; 1 0; 0 1; 0 0]);
assert(isequal(size(withCrossings),[7 2]) && flagCrosses==1);

%% TEST case: whole-number classes give the same result
figNum = 20012;
titleString = sprintf('TEST case: whole-number classes give the same result');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

expectedVertices = fcn_MapGen_polytopeFindSelfIntersections([0 0; 3 3; 3 0; 0 3; 0 0]);
assert(isequal(expectedVertices(2,:),[1.5 1.5]));
assert(isequal(fcn_MapGen_polytopeFindSelfIntersections(uint8([0 0; 3 3; 3 0; 0 3; 0 0])), expectedVertices));

%% TEST case: every crossing of random outlines is found, checked pair by pair
figNum = 20013;
titleString = sprintf('TEST case: every crossing of random outlines is found, checked pair by pair');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

randomStream = RandStream('mt19937ar','Seed',6);
for ith_outline = 1:50
    Nwalls = 4 + mod(ith_outline,8);
    vertices = rand(randomStream,Nwalls,2);
    vertices = [vertices; vertices(1,:)]; %#ok<AGROW>
    Ncrossings = 0;
    for ith_wall = 1:Nwalls
        for jth_wall = ith_wall+2:Nwalls
            if ith_wall==1 && jth_wall==Nwalls, continue; end % neighbors
            bothWalls = [vertices(ith_wall+1,:)-vertices(ith_wall,:); vertices(jth_wall,:)-vertices(jth_wall+1,:)]';
            fractions = bothWalls\(vertices(jth_wall,:)-vertices(ith_wall,:))';
            Ncrossings = Ncrossings + all(fractions>0 & fractions<1);
        end
    end
    [withCrossings, flagCrosses] = fcn_MapGen_polytopeFindSelfIntersections(vertices);
    assert(isequal(size(withCrossings,1),Nwalls+1+2*Ncrossings)); % each is on two walls
    assert(isequal(flagCrosses,double(Ncrossings>0)));
end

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

[verticesIncludingSelfIntersections, flag_wasIntersection] = ...
    fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=[]);

% Check variable types
assert(isnumeric(verticesIncludingSelfIntersections));
assert(isnumeric(flag_wasIntersection));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(size(verticesIncludingSelfIntersections,1)>=Nvertices); 
assert(size(verticesIncludingSelfIntersections,2)==2); 
assert(size(flag_wasIntersection,1)==1); 
assert(size(flag_wasIntersection,2)==1); 

% Check variable values
assert(isequal(round(verticesIncludingSelfIntersections,4),round(...
    [...
    0         0
    1.0000         0
    0.6667    1.0000
    0.5000    1.5000
    1.0000    1.0000
    0.6667    1.0000
         0    1.0000
         0         0]...
    ,4)));
assert(isequal(flag_wasIntersection,1));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];

[verticesIncludingSelfIntersections, flag_wasIntersection] = ...
    fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=-1);

% Check variable types
assert(isnumeric(verticesIncludingSelfIntersections));
assert(isnumeric(flag_wasIntersection));

% Check variable sizes
Nvertices = length(vertices(:,1));
assert(size(verticesIncludingSelfIntersections,1)>=Nvertices); 
assert(size(verticesIncludingSelfIntersections,2)==2); 
assert(size(flag_wasIntersection,1)==1); 
assert(size(flag_wasIntersection,2)==1); 

% Check variable values
assert(isequal(round(verticesIncludingSelfIntersections,4),round(...
    [...
    0         0
    1.0000         0
    0.6667    1.0000
    0.5000    1.5000
    1.0000    1.0000
    0.6667    1.0000
         0    1.0000
         0         0]...
    ,4)));
assert(isequal(flag_wasIntersection,1));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

vertices = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0];

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % The call, exactly as you would type it:
%   vertices - the corners, defined above, with the first one repeated at the end
%   FigNum   - the figure to plot into (omit it for no plot)
    [verticesIncludingSelfIntersections, flag_wasIntersection] = ...
        fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=[]);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [verticesIncludingSelfIntersections, flag_wasIntersection] = ...
        fcn_MapGen_polytopeFindSelfIntersections(vertices, FigNum=-1);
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