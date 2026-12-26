% script_test_fcn_MapGen_ugvSensorError.m
% tests fcn_MapGen_ugvSensorError.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W006)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases, up to figure 20008: see the titles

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

%% DEMO case: Error of one lidar return
figNum = 10001;
titleString = sprintf('DEMO case: Error of one lidar return');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Each input is a cell array (see TO-DO). Units are meters and degrees.
scanningResults     = {10, 30, 0};          % {R range, beta scan angle, kappa heading}
positionUncertainty = {0.08, 0.08, 0.08};   % {dx0, dy0, dz0}: sensor position
angularUncertainty  = {0.03, 0.03, 0.04};   % {domega roll, dpsi pitch, dkappa yaw}
laserUncertainty    = {0.02, -0.05};        % {dbeta scan angle, dR range}

% The call, exactly as you would type it:
%   scanningResults     - where the lidar point was seen, defined above
%   positionUncertainty - how well the sensor's position is known
%   angularUncertainty  - how well the sensor's pointing angles are known
%   laserUncertainty    - how well the laser's angle and range are known
%   FigNum              - a figure to open (the function draws nothing)
[DX_err, DY_err, DZ_err] = fcn_MapGen_ugvSensorError(scanningResults, positionUncertainty, angularUncertainty, laserUncertainty, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isnumeric(DX_err));
assert(isnumeric(DY_err));
assert(isnumeric(DZ_err));

% Check variable sizes: one value per lidar return
assert(isscalar(DX_err));
assert(isscalar(DY_err));
assert(isscalar(DZ_err));

% Check variable values: the total error is at least the position error,
% and the z error is a placeholder of zero
assert(DX_err >= 0.08);
assert(DY_err >= 0.08);
assert(DZ_err == 0);

% Make sure the figure opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));

%% DEMO case: Error over a grid of points in front of the vehicle
figNum = 10002;
titleString = sprintf('DEMO case: Error over a grid of points in front of the vehicle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A grid of points ahead of the vehicle: x from 1 to 200 m, y from -100 to 100 m
x = linspace(1,200,50);
y = linspace(100,-100,50);
[X,Y] = meshgrid(x,y);
R = sqrt(X.^2+Y.^2);          % range to each point [m]
beta = rad2deg(atan(Y./X));   % scan angle to each point [deg]
kappa = zeros(size(R));       % vehicle heading [deg]

% The call, exactly as you would type it:
%   {R, beta, kappa}      - the scanning results, one entry per grid point
%   {0.08, 0.08, 0.08}    - sensor position uncertainty {dx0, dy0, dz0} [m]
%   {0.03, 0.03, 0.4}     - pointing uncertainty {domega, dpsi, dkappa} [deg]
%   {0.02, -0.05}         - laser uncertainty {dbeta [deg], dR [m]}
%   FigNum                - a figure to open (the function draws nothing)
[DX_err, DY_err, DZ_err] = fcn_MapGen_ugvSensorError({R, beta, kappa}, {0.08, 0.08, 0.08}, {0.03, 0.03, 0.4}, {0.02, -0.05}, FigNum=figNum);

% For automatic testing only: make sure the figure opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));

% Show the result: contours of the total error (the bubble radius)
totalError = sqrt(DX_err.^2 + DY_err.^2);
axesHandle = axes(findall(groot,'Type','figure','Number',figNum));
contour(axesHandle, x, y, totalError, 'ShowText','on');
xlabel(axesHandle, 'X [m]');
ylabel(axesHandle, 'Y [m]');
title(axesHandle, 'Total error (bubble radius) [m]');

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable sizes: one value per grid point
assert(isequal(size(DX_err),size(R)));
assert(isequal(size(DY_err),size(R)));
assert(isequal(size(DZ_err),size(R)));

% Check variable values: the yaw error grows with range, so the farthest
% point has more error than the nearest
[~, nearestIndex] = min(R(:));
[~, farthestIndex] = max(R(:));
assert(totalError(farthestIndex) > totalError(nearestIndex));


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

%% TEST case: Only position uncertainty gives exactly dx0 and dy0
figNum = 20001;
titleString = sprintf('TEST case: Only position uncertainty gives exactly dx0 and dy0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[DX_err, DY_err, DZ_err] = fcn_MapGen_ugvSensorError({10, 30, 0}, {0.08, 0.05, 0.08}, {0, 0, 0}, {0, 0}, []);

assert(abs(DX_err - 0.08) < 1e-12);
assert(abs(DY_err - 0.05) < 1e-12);
assert(DZ_err == 0);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: Only range uncertainty, looking straight ahead, is all in x
figNum = 20002;
titleString = sprintf('TEST case: Only range uncertainty, looking straight ahead, is all in x');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[DX_err, DY_err] = fcn_MapGen_ugvSensorError({10, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, -0.05}, []);

assert(abs(DX_err - 0.05) < 1e-12);
assert(abs(DY_err) < 1e-12);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: A 90 degree yaw error moves a point at range 1 by 1 in x and y
figNum = 20003;
titleString = sprintf('TEST case: A 90 degree yaw error moves a point at range 1 by 1 in x and y');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The point at (1,0) moves to (0,1): 1 in x and 1 in y
[DX_err, DY_err] = fcn_MapGen_ugvSensorError({1, 0, 0}, {0, 0, 0}, {0, 0, 90}, {0, 0}, []);

assert(abs(DX_err - 1) < 1e-12);
assert(abs(DY_err - 1) < 1e-12);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: A column of returns gives a column of errors
figNum = 20004;
titleString = sprintf('TEST case: A column of returns gives a column of errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

R = [5; 10; 20];
[DX_err, DY_err, DZ_err] = fcn_MapGen_ugvSensorError({R, zeros(3,1), zeros(3,1)}, {0.08, 0.08, 0.08}, {0.03, 0.03, 0.04}, {0.02, -0.05}, []);

assert(isequal(size(DX_err),[3 1]));
assert(isequal(size(DY_err),[3 1]));
assert(isequal(size(DZ_err),[3 1]));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));


%% TEST case: the older form, with the options by position, gives the same
figNum = 20005;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear byName byNameFast byPosition byPositionFast
rng(1); % the same random numbers for each call
[byName{1:3}] = fcn_MapGen_ugvSensorError({10,30,0}, {0.08,0.08,0.08}, {0.03,0.03,0.04}, {0.02,-0.05}, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:3}] = fcn_MapGen_ugvSensorError({10,30,0}, {0.08,0.08,0.08}, {0.03,0.03,0.04}, {0.02,-0.05}, figNum);
rng(1);
[byNameFast{1:3}] = fcn_MapGen_ugvSensorError({10,30,0}, {0.08,0.08,0.08}, {0.03,0.03,0.04}, {0.02,-0.05}, FigNum=-1);
rng(1);
[byPositionFast{1:3}] = fcn_MapGen_ugvSensorError({10,30,0}, {0.08,0.08,0.08}, {0.03,0.03,0.04}, {0.02,-0.05}, -1);
assert(isequaln(byPosition,byName));
assert(isequaln(byNameFast,byName));
assert(isequaln(byPositionFast,byName));

%% TEST case: the figure number given both ways is an error
figNum = 20006;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_ugvSensorError({10,30,0}, {0.08,0.08,0.08}, {0.03,0.03,0.04}, {0.02,-0.05}, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:ugvSensorError:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: inputs that are not allowed are errors
figNum = 20007;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = {
    {[10 30 0], {0.08,0.08,0.08}, {0.03,0.03,0.04}, {0.02,-0.05}}, 'badScanningResults'; % a matrix
    {{10,30}, {0.08,0.08,0.08}, {0.03,0.03,0.04}, {0.02,-0.05}}, 'badScanningResults'; % no heading
    {{10,30,0}, 0.08, {0.03,0.03,0.04}, {0.02,-0.05}}, 'badPositionUncertainty'; % a number
    {{10,30,0}, {0.08,0.08,0.08}, {0.03,0.03}, {0.02,-0.05}}, 'badAngularUncertainty'; % no yaw
    {{10,30,0}, {0.08,0.08,0.08}, {0.03,0.03,0.04}, {0.02}}, 'badLaserUncertainty'; % no range
    };
for ith_case = 1:size(badCalls,1)
    errorID = '';
    try
        fcn_MapGen_ugvSensorError(badCalls{ith_case,1}{:});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:ugvSensorError:' badCalls{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: the figure shows every point with its errors
figNum = 20008;
titleString = sprintf('TEST case: the figure shows every point with its errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[DX_err, DY_err] = fcn_MapGen_ugvSensorError({[1; 2], [0; 60], 30}, {0.1, 0.2, 0}, {0, 0, 0}, {0, 0}, FigNum=figNum);
errorBars = findobj(findall(groot,'Type','figure','Number',figNum),'Type','errorbar');
assert(isscalar(errorBars));
assert(max(abs(errorBars.XData-[cosd(30) 0])) < 1e-12 && max(abs(errorBars.YData-[0.5 2])) < 1e-12);
assert(isequal(errorBars.XPositiveDelta(:),DX_err) && isequal(errorBars.YPositiveDelta(:),DY_err));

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

[DX_err, DY_err] = fcn_MapGen_ugvSensorError({1, 0, 0}, {0, 0, 0}, {0, 0, 90}, {0, 0}, []);

assert(abs(DX_err - 1) < 1e-12);
assert(abs(DY_err - 1) < 1e-12);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[DX_err, DY_err] = fcn_MapGen_ugvSensorError({1, 0, 0}, {0, 0, 0}, {0, 0, 90}, {0, 0}, -1);

assert(abs(DX_err - 1) < 1e-12);
assert(abs(DY_err - 1) < 1e-12);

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

    %% Fails because Laser_Uncertainty is missing (too few inputs)
    fcn_MapGen_ugvSensorError({10, 30, 0}, {0.08, 0.08, 0.08}, {0.03, 0.03, 0.04});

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

% (none)
