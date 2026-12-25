%% script_demo_MapGen_sensorErrorBubble
% Demo: a vehicle sees obstacles with a laser scanner that is never exact.
% Each corner may be a little way off from where it is seen, and more so
% when it is far away. Growing each obstacle by that error keeps a plan safe.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_sensorErrorBubble
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_MapGen_sensorErrorBubble
%
% It shows its work as panels in one figure, played by
% fcn_MapGen_demoPanels: the text at the top narrates each panel, and the
% buttons along the bottom go back and forward, pause, and change speed. It
% ends when the reader presses Close (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_25 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.1 (2026-12-22)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - First write of the script. Takes over
%   % script_demo_fcn_MapGen_ugvSensorError and
%   % script_demo_fcn_MapGen_ugvSensorErrorBubble. The bubbles are made here
%   % from fcn_MapGen_ugvSensorError, with each corner's true distance from
%   % the vehicle: fcn_MapGen_ugvSensorErrorBubble does not use the distance
%   % (MapGen's bug B013)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;        % how long each panel shows while playing
positionError = 0.10;      % error of the vehicle's own position, in m
headingError = 1.5;        % error of the vehicle's heading, in degrees
scanAngleError = 0.2;      % error of each laser beam's angle, in degrees
rangeError = 0.10;         % error of each measured distance, in m
obstacleDistances = [6 16 28 42]; % how far ahead the obstacles are, in m
obstacleSides = [2 -5 6 -6];      % how far to the left (+) or right (-), in m

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_ugvSensorError','file') || ~exist('fcn_MapGen_demoPanels','file')
    error('Run script_demo_MapGen first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
    demoLabel = sprintf('Demo %s', demoMenuChoice);
    clear demoMenuChoice
else
    demoLabel = 'Demo';
end
goalText = sprintf('%s: allow for the error of a vehicle''s sensor', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% The obstacles: the same six-sided shape at each place. The vehicle is at
% (0,0) and faces along x
shape = [1.6 0.2; 0.9 1.3; -0.6 1.4; -1.5 0.3; -0.9 -1.1; 0.7 -1.2; 1.6 0.2];
Nobstacles = numel(obstacleDistances);
clear obstacles bubbles
obstacles(Nobstacles) = struct;
for ith_obstacle = 1:Nobstacles
    obstacles(ith_obstacle).vertices = shape + [obstacleDistances(ith_obstacle), obstacleSides(ith_obstacle)];
end
obstacles = fcn_MapGen_polytopesFillFieldsFromVertices(obstacles, 0, -1);

% For each obstacle: the error at each corner, and the bubble that holds
% every place the obstacle could be
heading = 0; % degrees
circleAngles = linspace(0, 2*pi, 41);
cornerErrors = cell(Nobstacles,1);
bubbles(Nobstacles) = struct;
averageError = zeros(Nobstacles,1);
for ith_obstacle = 1:Nobstacles
    corners = obstacles(ith_obstacle).vertices(1:end-1,:);
    cornerRange = sqrt(sum(corners.^2,2));             % distance from the vehicle
    cornerAngle = atan2d(corners(:,2), corners(:,1));  % direction from the vehicle
    [errorX, errorY] = fcn_MapGen_ugvSensorError(...
        {cornerRange, cornerAngle, heading*ones(size(cornerRange))}, ... % what the scanner measured
        {positionError, positionError, 0}, ...                          % the vehicle's position
        {0, 0, headingError}, ...                                       % the vehicle's angles
        {scanAngleError, rangeError}, ...                               % the laser
        -1);
    cornerErrors{ith_obstacle} = [errorX, errorY];
    averageError(ith_obstacle) = mean(sqrt(errorX.^2 + errorY.^2));

    % An ellipse around each corner; the bubble is the smallest convex
    % shape around them all
    ellipseX = corners(:,1) + errorX.*cos(circleAngles);
    ellipseY = corners(:,2) + errorY.*sin(circleAngles);
    hull = convhull(ellipseX(:), ellipseY(:));
    bubbles(ith_obstacle).vertices = [ellipseX(hull), ellipseY(hull)];
end

% What the drawing function needs, in one structure
sceneData.Obstacles = obstacles;
sceneData.Bubbles = bubbles;
sceneData.CornerErrors = cornerErrors;
sceneData.CircleAngles = circleAngles;
sceneData.AverageError = averageError;
sceneData.MeanDistance = arrayfun(@(p) sqrt(sum(p.mean.^2)), obstacles);

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): plan a safe path, although the sensor does not see exactly where the obstacles are'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): the vehicle measures each corner''s distance (within %.1f m) and direction.', rangeError); ...
    sprintf('Its own position is known within %.1f m, and its heading within %.1f degrees.', positionError, headingError)}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 3: the nearest obstacle, %.0f m away. Each corner could be anywhere in its ellipse.', sceneData.MeanDistance(1)); ...
    sprintf('The error is about %.2f m.', averageError(1))}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 4: the farthest one, %.0f m away, at the same scale. The error is about %.2f m:', sceneData.MeanDistance(end), averageError(end)); ...
    'a small error in heading moves far things more than near ones.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({'Panel 5: around each obstacle, a bubble that holds all its ellipses.'; ...
    'As long as the errors stay within the sizes given, a path outside the bubbles is safe.'}, ...
    1, secondsPerStep, drawStage(5)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): the error grows from %.2f m at %.0f m to %.2f m at %.0f m.', ...
    averageError(1), sceneData.MeanDistance(1), averageError(end), sceneData.MeanDistance(end)); ...
    'Notice: as the vehicle gets closer, the bubbles shrink, so planning again on the way opens up more room.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_sensorErrorBubble', StartPanel=startPanel);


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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_MapGen_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, ~)
% Draws one stage (1 the vehicle and the obstacles, 2 the laser beams, 3 the
% nearest obstacle close up, 4 the farthest, 5 all the bubbles, 6 the error
% against the distance) into cleared axes.
stepLines = {};
obstacleBlue = [0.2 0.4 0.8];
errorOrange = [0.9 0.45 0];
obstacles = sceneData.Obstacles;

if 6 == stage
    plot(demoAxes, sceneData.MeanDistance, sceneData.AverageError, 'o-', 'Color', errorOrange, 'MarkerFaceColor', errorOrange, 'LineWidth', 2);
    xlim(demoAxes, [0 1.1*max(sceneData.MeanDistance)]);
    ylim(demoAxes, [0 1.15*max(sceneData.AverageError)]);
    xlabel(demoAxes, 'distance from the vehicle (m)');
    ylabel(demoAxes, 'average error of the corners (m)');
    grid(demoAxes, 'on');
    return
end

if 5 == stage
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.Bubbles, errorOrange, 'Error bubble');
end
if 2 == stage
    % The laser beams to the corners, as one line (NaN between them)
    corners = vertcat(obstacles.vertices);
    beamX = reshape([zeros(1,size(corners,1)); corners(:,1)'; NaN(1,size(corners,1))],[],1);
    beamY = reshape([zeros(1,size(corners,1)); corners(:,2)'; NaN(1,size(corners,1))],[],1);
    plot(demoAxes, beamX, beamY, '-', 'Color', [0.9 0.5 0.5], 'DisplayName', 'Laser beams');
end
fcn_INTERNAL_drawPolytopes(demoAxes, obstacles, obstacleBlue, 'Obstacles, as seen');

axis(demoAxes,'equal');
if 3 == stage || 4 == stage
    if 3 == stage
        thisOne = 1;
    else
        thisOne = numel(obstacles);
    end
    corners = obstacles(thisOne).vertices(1:end-1,:);
    errors = sceneData.CornerErrors{thisOne};
    for ith_corner = 1:size(corners,1)
        ellipse = plot(demoAxes, corners(ith_corner,1) + errors(ith_corner,1)*cos(sceneData.CircleAngles), ...
            corners(ith_corner,2) + errors(ith_corner,2)*sin(sceneData.CircleAngles), '-', 'Color', errorOrange, 'LineWidth', 2, ...
            'DisplayName', 'Where a corner could be');
        if ith_corner > 1
            set(ellipse, 'HandleVisibility', 'off'); % one legend entry is enough
        end
    end
    center = obstacles(thisOne).mean;
    xlim(demoAxes, center(1) + [-3.5 3.5]);
    ylim(demoAxes, center(2) + [-3.5 3.5]);
else
    plot(demoAxes, 0, 0, '>', 'MarkerSize', 14, 'MarkerFaceColor', [0.2 0.6 0.3], 'MarkerEdgeColor', 'k', 'DisplayName', 'Vehicle');
    xlim(demoAxes, [-3 47]);
    ylim(demoAxes, [-20 20]);
end
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
legend(demoAxes); % fcn_MapGen_demoPanels places it under the plot
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawPolytopes
function patchHandle = fcn_INTERNAL_drawPolytopes(demoAxes, polytopes, faceColor, displayName)
% Draws all the polytopes as one filled object, so the legend has one entry
% and drawing is quick. Each row of faceList lists one polytope's corners;
% shorter rows are filled up with NaN.
patchHandle = [];
if isempty(polytopes)
    return
end
cornerCounts = arrayfun(@(p) size(p.vertices,1), polytopes);
faceList = NaN(numel(polytopes), max(cornerCounts));
lastCorner = 0;
for ith_poly = 1:numel(polytopes)
    faceList(ith_poly, 1:cornerCounts(ith_poly)) = lastCorner + (1:cornerCounts(ith_poly));
    lastCorner = lastCorner + cornerCounts(ith_poly);
end
patchHandle = patch(demoAxes, 'Faces', faceList, 'Vertices', vertcat(polytopes.vertices), 'FaceColor', faceColor, ...
    'FaceAlpha', 0.35, 'EdgeColor', faceColor, 'LineWidth', 1.5, 'DisplayName', displayName);
end % Ends fcn_INTERNAL_drawPolytopes
