% script_test_fcn_MapGen_ugvSensorErrorBubble.m
% tests fcn_MapGen_ugvSensorErrorBubble.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20003 to 20005: the bubble depends on the distance
%   % and direction of each corner from the sensor (B013)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases, up to figure 20011: see the titles

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The function draws nothing: a figure number only opens an empty
%   % figure.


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
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Error bubbles around a field of obstacles
figNum = 10001;
titleString = sprintf('DEMO case: Error bubbles around a field of obstacles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A field of obstacles from Halton points 1 to 100, stretched to 200 m by
% 200 m, keeping only those inside, and shrunk to leave 2 m gaps
seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [1 100];
AABBs = [0 0 1 1];
mapStretchs = [200 200];
[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));
trimmedPolytopes = fcn_MapGen_polytopesDeleteByAABB(polytopes, [0 0 200 200], -1);
shrunkPolytopes = fcn_MapGen_polytopesShrinkToGapSize(trimmedPolytopes, 2, -1);

% The robot's heading, and how many points to put around each vertex
headingAngle = 0;      % degrees
bubbleResolution = 5;  % points around each vertex (4 to 6 suggested)

% The call, exactly as you would type it:
%   shrunkPolytopes  - the obstacles, made above
%   headingAngle     - the robot's heading [deg]
%   bubbleResolution - points around each vertex
%   FigNum           - a figure to open (the function draws nothing)
err = fcn_MapGen_ugvSensorErrorBubble(shrunkPolytopes, headingAngle, bubbleResolution, FigNum=figNum);

% For automatic testing only: make sure the figure opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));

% Show the result: obstacles in black, their error bubbles in red
fcn_MapGen_plotPolytopes(shrunkPolytopes, [0 0 0], [], figNum);
axesHandle = get(findall(groot,'Type','figure','Number',figNum),'CurrentAxes');
for ith_poly = 1:length(err)
    plot(axesHandle, err(ith_poly).circ_x(err(ith_poly).bubble), err(ith_poly).circ_y(err(ith_poly).bubble), 'r-');
end

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(err));
assert(isfield(err,'x'));
assert(isfield(err,'y'));
assert(isfield(err,'circ_x'));
assert(isfield(err,'circ_y'));
assert(isfield(err,'bubble'));

% Check variable sizes: one bubble per obstacle, bubbleResolution points
% around each vertex
assert(length(err)==length(shrunkPolytopes));
for ith_poly = 1:length(err)
    Nvertices = length(shrunkPolytopes(ith_poly).xv);
    assert(isequal(size(err(ith_poly).circ_x),[1 Nvertices*bubbleResolution]));
    assert(isequal(size(err(ith_poly).circ_y),[1 Nvertices*bubbleResolution]));
end

% Check variable values: every vertex lies inside its bubble
for ith_poly = 1:length(err)
    bubbleX = err(ith_poly).circ_x(err(ith_poly).bubble);
    bubbleY = err(ith_poly).circ_y(err(ith_poly).bubble);
    assert(all(inpolygon(shrunkPolytopes(ith_poly).xv, shrunkPolytopes(ith_poly).yv, bubbleX, bubbleY)));
end


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Two squares give two closed bubbles around their corners
figNum = 20001;
titleString = sprintf('TEST case: Two squares give two closed bubbles around their corners');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([10 10; 13 10], 1);
err = fcn_MapGen_ugvSensorErrorBubble(squares, 0, 5, []);

assert(length(err)==2);
for ith_poly = 1:2
    assert(isequal(size(err(ith_poly).circ_x),[1 4*5]));
    bubbleIndices = err(ith_poly).bubble;
    % convhull returns a closed loop of valid point indices
    assert(bubbleIndices(1)==bubbleIndices(end));
    assert(all(bubbleIndices>=1 & bubbleIndices<=4*5));
    assert(all(inpolygon(squares(ith_poly).xv, squares(ith_poly).yv, ...
        err(ith_poly).circ_x(bubbleIndices), err(ith_poly).circ_y(bubbleIndices))));
end

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: A finer bubble resolution gives more points
figNum = 20002;
titleString = sprintf('TEST case: A finer bubble resolution gives more points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([10 10], 1);
err = fcn_MapGen_ugvSensorErrorBubble(squares, 0, 8, []);

assert(isequal(size(err.circ_x),[1 4*8]));
assert(isequal(size(err.circ_y),[1 4*8]));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));


%% TEST case: The bubble grows with the distance from the sensor (B013)
figNum = 20003;
titleString = sprintf('TEST case: The bubble grows with the distance from the sensor');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

squares = fcn_INTERNAL_makeSquares([10 0; 100 0; 500 0], 1);
err = fcn_MapGen_ugvSensorErrorBubble(squares, 0, 5, []);
assert(max(err(1).y)<min(err(2).y));
assert(max(err(2).y)<min(err(3).y));

% One error for each corner, not a table
assert(isequal(size(err(3).x),[1 4]));
assert(isequal(size(err(3).y),[1 4]));

% At 500 m, by hand: the heading error (0.04 degrees) moves a corner
% sideways by 500*0.04*pi/180 = 0.349 m, the beam angle error (0.02 degrees)
% by 0.175 m, and the position error is 0.08 m. Together:
expectedError = sqrt(0.349^2 + 0.175^2 + 0.08^2);
assert(abs(err(3).y(1)-expectedError)<0.001);

%% TEST case: Each corner has the error of its own distance and direction (B013)
figNum = 20004;
titleString = sprintf('TEST case: Each corner has the error of its own distance and direction');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

headingAngle = 30;
squares = fcn_INTERNAL_makeSquares([200 100; -300 50; -80 -400], 1);
err = fcn_MapGen_ugvSensorErrorBubble(squares, headingAngle, 5, []);
for ith_poly = 1:3
    for ith_corner = 1:4
        [cornerAngle, cornerRange] = cart2pol(squares(ith_poly).xv(ith_corner), squares(ith_poly).yv(ith_corner));
        [errorX, errorY] = fcn_MapGen_ugvSensorError({cornerRange, cornerAngle*180/pi-headingAngle, headingAngle}, ...
            {0.08, 0.08, 0.08}, {0.03, 0.03, 0.04}, {0.02, -0.05});
        assert(abs(err(ith_poly).x(ith_corner)-errorX)<1e-9);
        assert(abs(err(ith_poly).y(ith_corner)-errorY)<1e-9);
    end
end

%% TEST case: A corner at the sensor itself gives a finite bubble (B013)
figNum = 20005;
titleString = sprintf('TEST case: A corner at the sensor itself gives a finite bubble');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

err = fcn_MapGen_ugvSensorErrorBubble(fcn_INTERNAL_makeSquares([0 0], 1), 0, 5, []);
assert(all(isfinite([err.x err.y err.circ_x err.circ_y])));


%% TEST case: the older form, with the options by position, gives the same
figNum = 20006;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopes = fcn_INTERNAL_makeSquares([10 10; 13 10], 1);
clear byName byNameFast byPosition byPositionFast
rng(1); % the same random numbers for each call
[byName{1:1}] = fcn_MapGen_ugvSensorErrorBubble(polytopes, 30, 5, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:1}] = fcn_MapGen_ugvSensorErrorBubble(polytopes, 30, 5, figNum);
rng(1);
[byNameFast{1:1}] = fcn_MapGen_ugvSensorErrorBubble(polytopes, 30, 5, FigNum=-1);
rng(1);
[byPositionFast{1:1}] = fcn_MapGen_ugvSensorErrorBubble(polytopes, 30, 5, -1);
assert(isequaln(byPosition,byName));
assert(isequaln(byNameFast,byName));
assert(isequaln(byPositionFast,byName));

%% TEST case: the figure number given both ways is an error
figNum = 20007;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopes = fcn_INTERNAL_makeSquares([10 10; 13 10], 1);
bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_ugvSensorErrorBubble(polytopes, 30, 5, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:ugvSensorErrorBubble:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: inputs that are not allowed are errors
figNum = 20008;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytopes = fcn_INTERNAL_makeSquares([10 10; 13 10], 1);
badCalls = {
    {5, 30, 5}, 'badPolytopes'; % not a structure
    {rmfield(polytopes,'area'), 30, 5}, 'badPolytopes'; % no areas
    {polytopes, [0 1], 5}, 'badHeadingAngle'; % two headings
    {polytopes, NaN, 5}, 'badHeadingAngle'; % a NaN
    {polytopes, 30, []}, 'badBubbleResolution'; % no resolution
    };
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_ugvSensorErrorBubble(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:ugvSensorErrorBubble:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: an empty map, a matrix of polytopes, and one that vanished
figNum = 20009;
titleString = sprintf('TEST case: an empty map, a matrix of polytopes, and one that vanished');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

makeSquare = @(x,y) fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[x y; x+1 y; x+1 y+1; x y+1; x y]), 0, -1);
polytopes = [makeSquare(1,0) makeSquare(3,0); makeSquare(5,0) makeSquare(7,0)];
err = fcn_MapGen_ugvSensorErrorBubble(polytopes, 0, 5);
assert(isequal(size(err),[1 4]));
assert(isequal(err, fcn_MapGen_ugvSensorErrorBubble(polytopes(:)', 0, 5)));
assert(isempty(fcn_MapGen_ugvSensorErrorBubble(polytopes([]), 0, 5)));

vanished = polytopes(1);
vanished.vertices = nan(4,2); vanished.xv = nan(1,3); vanished.yv = nan(1,3); vanished.area = 0;
errWithVanished = fcn_MapGen_ugvSensorErrorBubble([polytopes(:)' vanished], 0, 5);
assert(isequal(errWithVanished(1:4),err) && isempty(errWithVanished(5).bubble));

%% TEST case: the resolution must be a whole number
figNum = 20010;
titleString = sprintf('TEST case: the resolution must be a whole number');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for badResolution = [0 -1 4.5 NaN Inf]
    errorID = '';
    try
        fcn_MapGen_ugvSensorErrorBubble(fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[1 0; 2 0; 2 1; 1 1; 1 0]), 0, -1), 0, badResolution);
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:ugvSensorErrorBubble:badBubbleResolution'), '%g: error ID "%s"', badResolution, errorID);
end

%% TEST case: the figure shows the polytopes and their bubbles
figNum = 20011;
titleString = sprintf('TEST case: the figure shows the polytopes and their bubbles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_MapGen_ugvSensorErrorBubble([fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[1 0; 2 0; 2 1; 1 1; 1 0]), 0, -1) fcn_MapGen_polytopesFillFieldsFromVertices(struct('vertices',[1 0; 2 0; 2 1; 1 1; 1 0]), 0, -1)], 0, 5, FigNum=figNum);
assert(numel(findobj(findall(groot,'Type','figure','Number',figNum),'Type','patch'))==4); % 2 polytopes, 2 bubbles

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

squares = fcn_INTERNAL_makeSquares([10 10; 13 10], 1);
err = fcn_MapGen_ugvSensorErrorBubble(squares, 0, 5, []);

assert(length(err)==2);
assert(isequal(size(err(1).circ_x),[1 4*5]));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

squares = fcn_INTERNAL_makeSquares([10 10; 13 10], 1);
err = fcn_MapGen_ugvSensorErrorBubble(squares, 0, 5, -1);

assert(length(err)==2);
assert(isequal(size(err(1).circ_x),[1 4*5]));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));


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
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because Heading_Angle is not a single number
    squares = fcn_INTERNAL_makeSquares([10 10], 1);
    fcn_MapGen_ugvSensorErrorBubble(squares, [0 1], 5);

    %% Fails because Bubble_Resolution is missing (too few inputs)
    squares = fcn_INTERNAL_makeSquares([10 10], 1);
    fcn_MapGen_ugvSensorErrorBubble(squares, 0);

end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% fcn_INTERNAL_makeSquares
function polytopes = fcn_INTERNAL_makeSquares(lowerLeftCorners, sideLength)
% Makes one square polytope for each row of lowerLeftCorners ([x y] of the
% lower-left corner), each side sideLength long, with all fields filled in
emptyPolytope = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes = repmat(emptyPolytope, 1, size(lowerLeftCorners,1));
for ith_poly = 1:size(lowerLeftCorners,1)
    polytopes(ith_poly).vertices = lowerLeftCorners(ith_poly,:) + sideLength*[0 0; 1 0; 1 1; 0 1; 0 0];
end
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);
end % Ends fcn_INTERNAL_makeSquares
