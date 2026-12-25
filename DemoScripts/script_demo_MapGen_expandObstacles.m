%% script_demo_MapGen_expandObstacles
% Demo: grow an obstacle by the size of a vehicle, so that a path planner
% can treat the vehicle as a single point. Scaling the obstacle is not the
% same as moving its edges outward, and only the second is safe.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_expandObstacles
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_MapGen_expandObstacles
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
%   % script_demo_comparisonOfPolytopeExpansionMethods, and the two
%   % fcn_MapGen_polytopesExpandEvenly demos of script_demo_MapGen
% - Way 2 uses fcn_MapGen_polytopesExpandEvenly, which now moves every edge
%   % by the whole distance (B015); way 1, scaling, is worked out here

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;  % how long each panel shows while playing
vehicleRadius = 0.4; % the vehicle, drawn as a circle
barLength = 4;       % the first obstacle is a bar this long
barWidth = 0.8;      % and this wide

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_polytopesExpandEvenlyForConcave','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: grow obstacles by the size of the vehicle', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% The first obstacle: a long, thin bar
bar.vertices = [0 0; barLength 0; barLength barWidth; 0 barWidth; 0 0];
bar = fcn_MapGen_polytopesFillFieldsFromVertices(bar, 0, -1);

% Way 1, a tempting one: scale the bar about its center, so that its
% farthest corners move by the vehicle's radius
scaleFactor = (bar.max_radius + vehicleRadius)/bar.max_radius;
scaledBar.vertices = bar.mean + scaleFactor*(bar.vertices - bar.mean);
scaledBar = fcn_MapGen_polytopesFillFieldsFromVertices(scaledBar, 0, -1);

% Way 2: move every edge outward by the vehicle's radius
grownBar = fcn_MapGen_polytopesExpandEvenly(bar, vehicleRadius, -1);

% How far way 1 moved the bar's ends and its long sides
endsMoved  = max(scaledBar.xv) - barLength;
sidesMoved = max(scaledBar.yv) - barWidth;

% The second obstacle: an L, which has a corner that points inward. Way 2
% has its own function for such shapes
isNonconvex = 1;
cornerShape.vertices = [0 0; 4 0; 4 1.2; 1.2 1.2; 1.2 3; 0 3; 0 0];
cornerShape = fcn_MapGen_polytopesFillFieldsFromVertices(cornerShape, isNonconvex, -1);
grownShape = fcn_MapGen_polytopesExpandEvenlyForConcave(cornerShape, vehicleRadius, -1);

% What the drawing function needs, in one structure
sceneData.VehicleRadius = vehicleRadius;
sceneData.Bar = bar;
sceneData.ScaledBar = scaledBar;
sceneData.GrownBar = grownBar;
sceneData.CornerShape = cornerShape;
sceneData.GrownShape = grownShape;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): keep a vehicle clear of an obstacle, while planning a path for its center only'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): a bar, and a vehicle of radius %.1f. If the bar is grown by %.1f on every side,', vehicleRadius, vehicleRadius); ...
    'the vehicle''s center may go anywhere outside the grown bar.'}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 3: way 1 moves every corner away from the center, which scales the bar.'; ...
    sprintf('Its ends move by %.2f, but its long sides by only %.2f.', endsMoved, sidesMoved)}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({'Panel 4: so a vehicle whose center is just outside the scaled bar hits the real one.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 5: way 2 moves every edge outward by %.1f. Now the vehicle only just touches the bar.', vehicleRadius)}, ...
    1, secondsPerStep, drawStage(5)); ...
    fcn_INTERNAL_makePanel({'Panel 6: way 2 also works for an obstacle with a corner that points inward.'}, ...
    1, secondsPerStep, drawStage(6)); ...
    fcn_INTERNAL_makePanel({'Panel 7 (summary): to grow obstacles for a vehicle, move their edges: fcn_MapGen_polytopesExpandEvenly.'; ...
    'Notice: with corners that point inward, use fcn_MapGen_polytopesExpandEvenlyForConcave instead.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(7))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_expandObstacles', StartPanel=startPanel);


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
% Draws one stage (1 the bar and a vehicle, 2 the vehicle's size, 3 the
% scaled bar, 4 a vehicle at its edge, 5 the grown bar, 6 the L, 7 both ways
% together) into cleared axes.
stepLines = {};
radius = sceneData.VehicleRadius;
obstacleGray = [0.45 0.45 0.45];
wayOneOrange = [0.9 0.45 0];
wayTwoBlue = [0.2 0.4 0.8];
middleX = mean(sceneData.Bar.xv);

if 6 == stage
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.GrownShape, wayTwoBlue, 'Way 2: every edge moved');
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.CornerShape, obstacleGray, 'Obstacle');
    % A vehicle in the inward corner, touching both of its edges
    fcn_INTERNAL_drawVehicle(demoAxes, [1.2 1.2] + radius, radius, [0.2 0.6 0.3], 'Vehicle, just touching');
    upperY = 3;
else
    if 3 == stage || 4 == stage || 7 == stage
        fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.ScaledBar, wayOneOrange, 'Way 1: scaled');
    end
    if 5 == stage || 7 == stage
        fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.GrownBar, wayTwoBlue, 'Way 2: every edge moved');
    end
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.Bar, obstacleGray, 'Obstacle');
    upperY = max(sceneData.Bar.yv);
    if stage <= 2
        fcn_INTERNAL_drawVehicle(demoAxes, [middleX, upperY + 2.5*radius], radius, [0.2 0.6 0.3], 'Vehicle');
    end
    if 2 == stage
        center = [middleX, upperY + 2.5*radius];
        plot(demoAxes, center(1)+[0 radius], center(2)*[1 1], 'k-', 'LineWidth', 1.5, 'DisplayName', 'Its radius');
    elseif 4 == stage
        fcn_INTERNAL_drawVehicle(demoAxes, [middleX, max(sceneData.ScaledBar.yv)], radius, [0.8 0.1 0.1], 'Vehicle, hitting the bar');
    elseif 5 == stage
        fcn_INTERNAL_drawVehicle(demoAxes, [middleX, max(sceneData.GrownBar.yv)], radius, [0.2 0.6 0.3], 'Vehicle, just touching');
    end
end

axis(demoAxes,'equal');
xlim(demoAxes, [-1 5]);
ylim(demoAxes, [-1 upperY+1.8]);
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
legend(demoAxes); % fcn_MapGen_demoPanels places it under the plot
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawVehicle
function fcn_INTERNAL_drawVehicle(demoAxes, center, radius, vehicleColor, displayName)
% The vehicle as a circle, with a dot at its center
angles = linspace(0,2*pi,100);
patch(demoAxes, center(1)+radius*cos(angles), center(2)+radius*sin(angles), vehicleColor, 'FaceAlpha', 0.3, ...
    'EdgeColor', vehicleColor, 'LineWidth', 2, 'DisplayName', displayName);
plot(demoAxes, center(1), center(2), '.', 'Color', vehicleColor, 'MarkerSize', 18, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawVehicle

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
