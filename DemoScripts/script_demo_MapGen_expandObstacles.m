%% script_demo_MapGen_expandObstacles
% Demo: grow an obstacle by the size of a vehicle, so that a path planner
% can treat the vehicle as a single point. Two plots side by side show the
% same places: before, the vehicle and the obstacle as they are; after, the
% vehicle shrinking to a point while the obstacle grows, step by step.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_expandObstacles
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_MapGen_expandObstacles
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
% - The vehicle has a length and a width, and may spin in place. It is drawn
%   % apart from the obstacle, and both change together: the vehicle shrinks
%   % to a point while the obstacle grows (W015; the idea is from VDClass's
%   % script_demo_VD_lastMomentSwerve, panel 2)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 6;  % how long each panel shows while playing
vehicleLength = 1.6; % the vehicle, in meters
vehicleWidth = 0.8;
% How far every edge of an obstacle moves outward (EDIT HERE). Every text and
% picture of this demo follows from this one line. Half the diagonal is the
% distance from the vehicle's center to its corners.
growthDistance = hypot(vehicleLength, vehicleWidth)/2;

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
% The vehicle. When it spins in place, no part of it is ever farther from its
% center than its corners are
vehicle.Length = vehicleLength;
vehicle.Width = vehicleWidth;
vehicle.Reach = hypot(vehicleLength, vehicleWidth)/2;

% How much of the change is done at each step, from none to all
fractions = [0 0.25 0.5 0.75 1];

% The first obstacle, a box, and its grown shape at every step
box.vertices = [0 0; 2.4 0; 2.4 1.2; 0 1.2; 0 0];
box = fcn_MapGen_polytopesFillFieldsFromVertices(box, 0, -1);
grownBoxes = cell(size(fractions));
for ith_step = 1:numel(fractions)
    if 0 == fractions(ith_step)
        grownBoxes{ith_step} = box; % not grown yet
    else
        grownBoxes{ith_step} = fcn_MapGen_polytopesExpandEvenly(box, fractions(ith_step)*growthDistance, -1);
    end
end

% The second obstacle: an L, which has a corner that points inward. Such
% shapes have their own function
isNonconvex = 1;
cornerShape.vertices = [0 0; 2.6 0; 2.6 0.9; 0.9 0.9; 0.9 2.4; 0 2.4; 0 0];
cornerShape = fcn_MapGen_polytopesFillFieldsFromVertices(cornerShape, isNonconvex, -1);
grownShapes = cell(size(fractions));
for ith_step = 1:numel(fractions)
    if 0 == fractions(ith_step)
        grownShapes{ith_step} = cornerShape;
    else
        grownShapes{ith_step} = fcn_MapGen_polytopesExpandEvenlyForConcave(cornerShape, fractions(ith_step)*growthDistance, -1);
    end
end

%% The scenes: an obstacle, and a vehicle clear of it
boxScene = fcn_INTERNAL_makeScene(box, grownBoxes, fractions, vehicle, growthDistance);
cornerScene = fcn_INTERNAL_makeScene(cornerShape, grownShapes, fractions, vehicle, growthDistance);

% The same box, with the vehicle in chosen places above it. Each row: x and
% y of its center, and its heading in degrees. A corner points straight down
% when the heading is cornerDown
cornerDown = 90 - atan2d(vehicleWidth, vehicleLength);
middle = mean(box.xv);
top = max(box.yv);
checkPlaces = [middle top+growthDistance+0.5 cornerDown; ...
    middle top+growthDistance cornerDown; ...
    middle top+0.5*growthDistance cornerDown];
sparePlaces = [middle top+growthDistance 0; ...
    -growthDistance top+growthDistance 0];
placesScene = boxScene;
placesScene.XLimits = [-growthDistance-1.7, max(box.xv)+growthDistance+0.3];
placesScene.YLimits = [-growthDistance-0.3, checkPlaces(1,2)+vehicle.Reach+0.4];

%% The words that depend on the distance chosen
if abs(growthDistance - vehicle.Reach) < 1e-9
    choiceText = 'Growing every obstacle by that same distance is safe at any heading.';
elseif growthDistance < vehicle.Reach
    choiceText = sprintf('Growing by only %.2f m is NOT safe at every heading: a corner can still hit.', growthDistance);
else
    choiceText = sprintf('Growing by %.2f m, which is more, is safe at any heading.', growthDistance);
end

%% The panels: one per step of the story
% Each panel's drawing function draws its whole picture from scratch, so any
% panel can be shown again.
Nfractions = numel(fractions);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): plan a path that keeps a whole vehicle clear of an obstacle.'; ...
    'A planner has a much simpler job if the vehicle is only a point.'}, ...
    1, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawGoal(demoAxes, boxScene)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): the vehicle can spin in place. Then its corners reach %.2f m from its center.', vehicle.Reach); ...
    choiceText}, ...
    6, secondsPerStep/6, @(demoAxes, stepIndex) fcn_INTERNAL_drawSpin(demoAxes, boxScene, stepIndex)); ...
    fcn_INTERNAL_makePanel({'Panel 3: a simpler problem. Shrink the vehicle to a point, and grow the obstacle, both together.'}, ...
    Nfractions, [secondsPerStep/2*ones(1,Nfractions-1) secondsPerStep], ...
    @(demoAxes, stepIndex) fcn_INTERNAL_drawShrinkAndGrow(demoAxes, boxScene, stepIndex)); ...
    fcn_INTERNAL_makePanel({'Panel 4: check it. Move the vehicle toward the obstacle, with one corner in front.'}, ...
    size(checkPlaces,1), 0.75*secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawPlace(demoAxes, placesScene, checkPlaces(stepIndex,:))); ...
    fcn_INTERNAL_makePanel({'Panel 5: the price. The obstacle is grown for the worst heading, so at other headings, and at its corners,'; ...
    'some free room is lost. The point is on the edge of the grown obstacle in both steps.'}, ...
    size(sparePlaces,1), 0.75*secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawPlace(demoAxes, placesScene, sparePlaces(stepIndex,:))); ...
    fcn_INTERNAL_makePanel({'Panel 6: the same works for an obstacle with a corner that points inward.'}, ...
    Nfractions, secondsPerStep/3, @(demoAxes, stepIndex) fcn_INTERNAL_drawShrinkAndGrow(demoAxes, cornerScene, stepIndex)); ...
    fcn_INTERNAL_makePanel({'Panel 7 (summary): grow the obstacles by the vehicle''s size, then plan for a point:'; ...
    'fcn_MapGen_polytopesExpandEvenly moves every edge by the same distance.'; ...
    'Notice: with corners that point inward, use fcn_MapGen_polytopesExpandEvenlyForConcave instead.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, boxScene))];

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

%% fcn_INTERNAL_makeScene
function scene = fcn_INTERNAL_makeScene(obstacle, grownObstacles, fractions, vehicle, growthDistance)
% What the plots need, in one structure. The vehicle stands to the left of the
% obstacle, far enough away that the two stay apart at every step
scene.Obstacle = obstacle;
scene.Grown = grownObstacles;
scene.Fractions = fractions;
scene.Vehicle = vehicle;
scene.Growth = growthDistance;
scene.Center = [min(obstacle.xv)-growthDistance-vehicle.Reach-0.4, mean([min(obstacle.yv) max(obstacle.yv)])];
scene.XLimits = [scene.Center(1)-vehicle.Reach-0.3, max(obstacle.xv)+growthDistance+0.3];
scene.YLimits = [min(obstacle.yv)-growthDistance-0.8, max(obstacle.yv)+growthDistance+0.4];
end % Ends fcn_INTERNAL_makeScene

%% fcn_INTERNAL_colors
function colors = fcn_INTERNAL_colors
% One thing keeps one color through all the panels
colors.Vehicle = [0.2 0.6 0.3];
colors.Obstacle = [0.45 0.45 0.45];
colors.Grown = [0.2 0.4 0.8];
colors.Hit = [0.8 0.1 0.1];
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_drawGoal
function stepLines = fcn_INTERNAL_drawGoal(demoAxes, scene)
% The vehicle and the obstacle as they are, and the vehicle's size
stepLines = {};
fcn_INTERNAL_drawBefore(demoAxes, scene);
center = scene.Center;
halfSize = [scene.Vehicle.Length scene.Vehicle.Width]/2;
fcn_INTERNAL_drawMeasure(demoAxes, center + [-halfSize(1) halfSize(2)+0.25], center + [halfSize(1) halfSize(2)+0.25], ...
    sprintf('L = %.1f m', scene.Vehicle.Length));
fcn_INTERNAL_drawMeasure(demoAxes, center + [halfSize(1)+0.2 -halfSize(2)], center + [halfSize(1)+0.2 halfSize(2)], ...
    sprintf('W = %.1f m', scene.Vehicle.Width));
fcn_INTERNAL_finishAxes(demoAxes, scene);
end % Ends fcn_INTERNAL_drawGoal

%% fcn_INTERNAL_drawSpin
function stepLines = fcn_INTERNAL_drawSpin(demoAxes, scene, stepIndex)
% The vehicle at the first stepIndex headings, 30 degrees apart, and the
% distance from its center to a corner
stepLines = {};
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_drawPolytope(demoAxes, scene.Obstacle.vertices, colors.Obstacle, 0.35);
for ith_heading = 1:stepIndex
    corners = fcn_INTERNAL_drawVehicle(demoAxes, scene.Center, 30*(ith_heading-1), scene.Vehicle, 1, colors.Vehicle, 0.1);
end
farCorner = corners(3,:); % the front left corner, at the newest heading
plot(demoAxes, [scene.Center(1) farCorner(1)], [scene.Center(2) farCorner(2)], 'k-', 'LineWidth', 2);
text(demoAxes, scene.Center(1), scene.Center(2)-scene.Vehicle.Reach-0.1, ...
    sprintf('reach: %.2f m', scene.Vehicle.Reach), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
fcn_INTERNAL_labelBelow(demoAxes, scene.Obstacle, 'obstacle', 'k');
fcn_INTERNAL_finishAxes(demoAxes, scene);
end % Ends fcn_INTERNAL_drawSpin

%% fcn_INTERNAL_drawShrinkAndGrow
function stepLines = fcn_INTERNAL_drawShrinkAndGrow(demoAxes, scene, stepIndex)
% Left: the vehicle and the obstacle as they are. Right: the same places, with
% this step's share of the change done to both
colors = fcn_INTERNAL_colors;
fraction = scene.Fractions(stepIndex);
grownBy = fraction*scene.Growth;
reachLeft = (1-fraction)*scene.Vehicle.Reach;
tiles = fcn_INTERNAL_makeTiles(demoAxes);

% Before
fcn_INTERNAL_drawBefore(tiles(1), scene);
fcn_INTERNAL_finishAxes(tiles(1), scene);
title(tiles(1), 'Before: a vehicle and an obstacle', 'FontWeight', 'normal');

% After: the grown obstacle, with the real one over it
fcn_INTERNAL_drawGrown(tiles(2), scene.Obstacle, scene.Grown{stepIndex});
if fraction < 1
    fcn_INTERNAL_drawVehicle(tiles(2), scene.Center, 0, scene.Vehicle, 1-fraction, colors.Vehicle, 0.3);
    vehicleLabel = 'vehicle';
    if fraction > 0
        vehicleLabel = 'shrinking';
    end
else
    plot(tiles(2), scene.Center(1), scene.Center(2), '.', 'Color', colors.Vehicle, 'MarkerSize', 26);
    vehicleLabel = 'a point';
end
text(tiles(2), scene.Center(1), scene.Center(2)-scene.Vehicle.Width/2-0.1, vehicleLabel, ...
    'Color', 0.7*colors.Vehicle, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
if fraction > 0
    fcn_INTERNAL_labelBelow(tiles(2), scene.Grown{stepIndex}, sprintf('grown by %.2f m', grownBy), colors.Grown);
else
    fcn_INTERNAL_labelBelow(tiles(2), scene.Obstacle, 'obstacle', 'k');
end
fcn_INTERNAL_finishAxes(tiles(2), scene);
if 1 == fraction
    title(tiles(2), 'After: a point and a grown obstacle', 'FontWeight', 'normal');
else
    title(tiles(2), sprintf('After: %.0f%% of the way', 100*fraction), 'FontWeight', 'normal');
end

stepLines = {sprintf('The vehicle''s corners reach %.2f m from its center; every edge of the obstacle has moved outward by %.2f m.', reachLeft, grownBy)};
end % Ends fcn_INTERNAL_drawShrinkAndGrow

%% fcn_INTERNAL_drawPlace
function stepLines = fcn_INTERNAL_drawPlace(demoAxes, scene, place)
% One place of the vehicle, twice. Left: the vehicle at its heading, and the
% real obstacle: does it hit? Right: its center, and the grown obstacle: is
% the point inside? Both answers are worked out here, from the shapes.
colors = fcn_INTERNAL_colors;
tolerance = 1e-6;
center = place(1:2);
grown = scene.Grown{end};
tiles = fcn_INTERNAL_makeTiles(demoAxes);

% The answer for the vehicle
vehicleShape = polyshape(fcn_INTERNAL_vehicleCorners(center, place(3), scene.Vehicle, 1));
boxShape = polyshape(scene.Obstacle.vertices(1:end-1,:));
gap = fcn_INTERNAL_smallestGap(vehicleShape.Vertices, boxShape.Vertices);
if area(intersect(vehicleShape, boxShape)) > tolerance
    vehicleState = 'hits';
elseif gap < tolerance
    vehicleState = 'just touches';
else
    vehicleState = 'is clear';
end

% The answer for the point
[isIn, isOn] = inpolygon(center(1), center(2), grown.vertices(:,1), grown.vertices(:,2));
if isOn
    pointState = 'is on the edge';
elseif isIn
    pointState = 'is inside';
else
    pointState = 'is outside';
end

% Do they agree?
isSame = any(strcmp([vehicleState '/' pointState], {'hits/is inside', 'just touches/is on the edge', 'is clear/is outside'}));
if isSame
    verdict = 'Same answer.';
elseif strcmp(vehicleState, 'hits')
    verdict = 'NOT safe: the point does not show the hit.';
else
    verdict = sprintf('Safe, with %.2f m to spare.', gap);
end
stepLines = {sprintf('Before: the vehicle %s. After: the point %s. %s', vehicleState, pointState, verdict)};

% Before
stateColor = colors.Vehicle;
if strcmp(vehicleState, 'hits')
    stateColor = colors.Hit;
end
fcn_INTERNAL_drawPolytope(tiles(1), scene.Obstacle.vertices, colors.Obstacle, 0.35);
corners = fcn_INTERNAL_drawVehicle(tiles(1), center, place(3), scene.Vehicle, 1, stateColor, 0.3);
text(tiles(1), center(1), max(corners(:,2))+0.05, ['vehicle ' vehicleState], 'Color', 0.7*stateColor, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
fcn_INTERNAL_finishAxes(tiles(1), scene);
title(tiles(1), 'Before: a vehicle and an obstacle', 'FontWeight', 'normal');

% After
pointColor = colors.Vehicle;
if strcmp(pointState, 'is inside')
    pointColor = colors.Hit;
end
fcn_INTERNAL_drawGrown(tiles(2), scene.Obstacle, grown);
plot(tiles(2), center(1), center(2), '.', 'Color', pointColor, 'MarkerSize', 26);
text(tiles(2), center(1), max(center(2), max(grown.yv))+0.15, ['point ' pointState], 'Color', 0.7*pointColor, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
fcn_INTERNAL_finishAxes(tiles(2), scene);
title(tiles(2), 'After: a point and a grown obstacle', 'FontWeight', 'normal');
end % Ends fcn_INTERNAL_drawPlace

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, scene)
% The end of panel 3 again, without its line of numbers
fcn_INTERNAL_drawShrinkAndGrow(demoAxes, scene, numel(scene.Fractions));
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_smallestGap
function gap = fcn_INTERNAL_smallestGap(cornersA, cornersB)
% The smallest distance between two closed shapes that do not overlap: from
% every corner of each to every edge of the other
gap = Inf;
shapes = {cornersA, cornersB};
for ith_shape = 1:2
    points = shapes{ith_shape};
    starts = shapes{3-ith_shape};
    ends = starts([2:end 1],:);
    for ith_point = 1:size(points,1)
        for ith_edge = 1:size(starts,1)
            edge = ends(ith_edge,:) - starts(ith_edge,:);
            along = dot(points(ith_point,:) - starts(ith_edge,:), edge)/dot(edge, edge);
            closest = starts(ith_edge,:) + min(max(along,0),1)*edge;
            gap = min(gap, norm(points(ith_point,:) - closest));
        end
    end
end
end % Ends fcn_INTERNAL_smallestGap

%% fcn_INTERNAL_makeTiles
function tiles = fcn_INTERNAL_makeTiles(demoAxes)
% Two plots side by side in the place of the demo's own axes
set(demoAxes, 'Visible', 'off');
plotBox = get(demoAxes, 'InnerPosition');
tileWidth = 0.46*plotBox(3);
tileLefts = [plotBox(1), plotBox(1)+plotBox(3)-tileWidth];
tiles = gobjects(1,2);
for ith_tile = 1:2
    tiles(ith_tile) = axes(ancestor(demoAxes,'figure'), 'Units', 'normalized', ...
        'InnerPosition', [tileLefts(ith_tile) plotBox(2) tileWidth 0.93*plotBox(4)], 'Tag', 'demoPanels_tile');
    hold(tiles(ith_tile), 'on');
end
end % Ends fcn_INTERNAL_makeTiles

%% fcn_INTERNAL_finishAxes
function fcn_INTERNAL_finishAxes(thisAxes, scene)
% Equal scales, the scene's limits, and the axis labels
axis(thisAxes, 'equal');
xlim(thisAxes, scene.XLimits);
ylim(thisAxes, scene.YLimits);
xlabel(thisAxes, 'x (m)');
ylabel(thisAxes, 'y (m)');
end % Ends fcn_INTERNAL_finishAxes

%% fcn_INTERNAL_drawBefore
function fcn_INTERNAL_drawBefore(thisAxes, scene)
% The vehicle and the obstacle as they are, each with its name below it
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_drawPolytope(thisAxes, scene.Obstacle.vertices, colors.Obstacle, 0.35);
fcn_INTERNAL_labelBelow(thisAxes, scene.Obstacle, 'obstacle', 'k');
fcn_INTERNAL_drawVehicle(thisAxes, scene.Center, 0, scene.Vehicle, 1, colors.Vehicle, 0.3);
text(thisAxes, scene.Center(1), scene.Center(2)-scene.Vehicle.Width/2-0.1, 'vehicle', ...
    'Color', 0.7*colors.Vehicle, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end % Ends fcn_INTERNAL_drawBefore

%% fcn_INTERNAL_drawGrown
function fcn_INTERNAL_drawGrown(thisAxes, obstacle, grown)
% The grown obstacle, with the real one over it in light grey
colors = fcn_INTERNAL_colors;
fcn_INTERNAL_drawPolytope(thisAxes, grown.vertices, colors.Grown, 0.35);
patch(thisAxes, obstacle.vertices(:,1), obstacle.vertices(:,2), [0.8 0.8 0.8], 'EdgeColor', colors.Obstacle, 'LineWidth', 1);
end % Ends fcn_INTERNAL_drawGrown

%% fcn_INTERNAL_labelBelow
function fcn_INTERNAL_labelBelow(thisAxes, polytope, label, labelColor)
% A name centered below a shape
text(thisAxes, mean([min(polytope.xv) max(polytope.xv)]), min(polytope.yv)-0.1, label, 'Color', labelColor, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end % Ends fcn_INTERNAL_labelBelow

%% fcn_INTERNAL_vehicleCorners
function corners = fcn_INTERNAL_vehicleCorners(center, headingDegrees, vehicle, scale)
% The vehicle's four corners, counter-clockwise from the rear right, with its
% length and width multiplied by scale
corners = scale/2*[-1 -1; 1 -1; 1 1; -1 1].*[vehicle.Length vehicle.Width];
turn = [cosd(headingDegrees) sind(headingDegrees); -sind(headingDegrees) cosd(headingDegrees)];
corners = corners*turn + center;
end % Ends fcn_INTERNAL_vehicleCorners

%% fcn_INTERNAL_drawVehicle
function corners = fcn_INTERNAL_drawVehicle(thisAxes, center, headingDegrees, vehicle, scale, vehicleColor, faceAlpha)
% The vehicle, turned by its heading, with a dot at its center
corners = fcn_INTERNAL_vehicleCorners(center, headingDegrees, vehicle, scale);
fcn_INTERNAL_drawPolytope(thisAxes, corners, vehicleColor, faceAlpha);
plot(thisAxes, center(1), center(2), '.', 'Color', vehicleColor, 'MarkerSize', 18);
end % Ends fcn_INTERNAL_drawVehicle

%% fcn_INTERNAL_drawMeasure
function fcn_INTERNAL_drawMeasure(thisAxes, from, to, measureText)
% A distance: a line between two short bars, and its value
direction = (to - from)/norm(to - from);
across = 0.08*[-direction(2) direction(1)];
bars = [from - across; from + across; NaN NaN; from; to; NaN NaN; to - across; to + across];
plot(thisAxes, bars(:,1), bars(:,2), 'k-', 'LineWidth', 1.2);
middle = (from + to)/2;
if abs(direction(1)) > 0.5
    text(thisAxes, middle(1), middle(2)+0.1, measureText, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
else
    text(thisAxes, middle(1)+0.12, middle(2), measureText, 'VerticalAlignment', 'middle');
end
end % Ends fcn_INTERNAL_drawMeasure

%% fcn_INTERNAL_drawPolytope
function fcn_INTERNAL_drawPolytope(thisAxes, vertices, faceColor, faceAlpha)
% One closed shape, filled, with a solid edge
patch(thisAxes, vertices(:,1), vertices(:,2), faceColor, 'FaceAlpha', faceAlpha, 'EdgeColor', faceColor, 'LineWidth', 1.5);
end % Ends fcn_INTERNAL_drawPolytope
