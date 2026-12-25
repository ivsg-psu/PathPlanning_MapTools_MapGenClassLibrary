%% script_demo_MapGen_voronoiBetweenObstacles
% Demo: find the paths that run midway between obstacles, as far as possible
% from all of them, by drawing the Voronoi diagram of points placed along
% the obstacles' edges.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_voronoiBetweenObstacles
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_MapGen_voronoiBetweenObstacles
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
%   % script_demo_fcn_MapGen_generateVoronoiDiagramBetweenPolytopes
% - Panel 5 keeps only the lines between two different obstacles. Before, it
%   % kept one that cut through the tip of an obstacle (B017)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;  % how long each panel shows while playing
mapBox = [0 0 10 8]; % the part of the map that is shown: [xmin ymin xmax ymax]
pointSpacing = 0.2;  % the distance between the points placed along the obstacles' edges

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_generateVoronoiDiagramBetweenPolytopes','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: find the paths midway between obstacles', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% Seven obstacles, one of them with a corner that points inward
clear obstacles
obstacles(1).vertices = [1 1; 3 1; 3 2.5; 1 2.5; 1 1];
obstacles(2).vertices = [4.2 0.8; 6.4 1.2; 5.6 2.8; 4.2 0.8];
obstacles(3).vertices = [7.6 1; 9.2 1; 9.2 3.4; 7.6 3.4; 7.6 1];
obstacles(4).vertices = [1 3.8; 3.2 3.8; 3.2 4.8; 2 4.8; 2 6.8; 1 6.8; 1 3.8];
obstacles(5).vertices = [4.6 4; 6.2 3.8; 6.6 5.2; 5.2 5.8; 4.6 4];
obstacles(6).vertices = [3.4 6.2; 4.6 6.6; 4.2 7.4; 3.2 7.2; 3.4 6.2];
obstacles(7).vertices = [7.4 4.8; 9.2 4.6; 8.8 7; 6.6 6.8; 7.4 4.8];
isNonconvex = 1;
obstacles = fcn_MapGen_polytopesFillFieldsFromVertices(obstacles, isNonconvex, -1);

% The Voronoi diagram of the corners only. Each column of the results is one
% line segment
[cornersX, cornersY] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(obstacles, 0, -1);

% Points placed closely along all the edges, each one only once, and the
% number of the obstacle that each point belongs to
edgePoints = fcn_MapGen_polytopesIncreaseVertexCount(obstacles, pointSpacing, -1);
pointOwner = [];
for ith_obstacle = 1:numel(obstacles)
    thesePoints = uniquetol([obstacles(ith_obstacle).vertices; edgePoints(ith_obstacle).vertices], 1e-9, 'ByRows', true);
    edgePoints(ith_obstacle).xv = thesePoints(:,1)';
    edgePoints(ith_obstacle).yv = thesePoints(:,2)';
    pointOwner = [pointOwner repmat(ith_obstacle, 1, size(thesePoints,1))]; %#ok<AGROW>
end
[denseX, denseY] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(edgePoints, 0, -1);

% Each segment runs midway between two points: the two that are nearest to
% its middle. If they belong to different obstacles, it is a road between
% these obstacles
distances = hypot(mean(denseX)' - [edgePoints.xv], mean(denseY)' - [edgePoints.yv]);
[~, nearestPoints] = mink(distances, 2, 2);
isRoad = pointOwner(nearestPoints(:,1)) ~= pointOwner(nearestPoints(:,2));
pathX = denseX(:,isRoad);
pathY = denseY(:,isRoad);

% What the drawing function needs, in one structure
sceneData.MapBox = mapBox;
sceneData.Obstacles = obstacles;
sceneData.CornersXY = {cornersX, cornersY};
sceneData.DenseXY = {denseX, denseY};
sceneData.PathXY = {pathX, pathY};

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): find where to drive to stay as far as possible from every obstacle'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): %.0f obstacles. A Voronoi diagram draws lines midway between points,', numel(obstacles)); ...
    'so the obstacles must first be turned into points.'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({'Panel 3: with only the corners as points, the lines ignore the edges between them,'; ...
    'and many run straight through obstacles.'}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 4: with many points along every edge, the lines between obstacles run midway between them.'; ...
    'Inside and near the obstacles there are many short lines, between points of the same obstacle.'}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({'Panel 5: leave out the lines between points of the same obstacle.'; ...
    'What is left is a network of roads, each one between two different obstacles.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({'Panel 6 (summary): along these roads, a vehicle is about equally far from the obstacles on either side.'; ...
    'Notice: where three roads meet, the vehicle is about equally far from three obstacles.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(4))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_voronoiBetweenObstacles', StartPanel=startPanel);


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
% Draws one stage (1 the obstacles, 2 the diagram of their corners, 3 the
% diagram of points along the edges, 4 the roads) into cleared axes.
stepLines = {};
mapBox = sceneData.MapBox;
lineOrange = [0.9 0.45 0];

fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.Obstacles, [0.2 0.4 0.8], 'Obstacles');
if stage >= 2
    allLines = {sceneData.CornersXY, sceneData.DenseXY, sceneData.PathXY};
    theseLines = allLines{stage-1};
    lineNames = {'Voronoi lines of the corners', 'Voronoi lines of points on the edges', 'Roads between obstacles'};
    % All the segments as one line (NaN between them)
    Nsegments = size(theseLines{1},2);
    lineX = reshape([theseLines{1}; NaN(1,Nsegments)],[],1);
    lineY = reshape([theseLines{2}; NaN(1,Nsegments)],[],1);
    plot(demoAxes, lineX, lineY, '-', 'Color', lineOrange, 'LineWidth', 1.5, 'DisplayName', lineNames{stage-1});
end
if 2 == stage
    corners = vertcat(sceneData.Obstacles.vertices);
    plot(demoAxes, corners(:,1), corners(:,2), 'k.', 'MarkerSize', 16, 'DisplayName', 'Corners');
end

axis(demoAxes,'equal');
xlim(demoAxes, mapBox([1 3]));
ylim(demoAxes, mapBox([2 4]));
xlabel(demoAxes,'x');
ylabel(demoAxes,'y');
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
