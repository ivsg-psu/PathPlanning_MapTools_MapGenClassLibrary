%% script_demo_MapGen_buildMap
% Demo: build an obstacle map in five steps: scatter seed points, find the
% Voronoi cell around each, crop the cells to a box, then shrink every cell
% to leave gaps a vehicle can drive through.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_buildMap
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_MapGen_buildMap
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
% - First write of the script. Takes over "Show a detailed step-by-step
%   % process behind construction of obstacle map" from script_demo_MapGen

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3;     % how long each still panel shows while playing
secondsPerShrink = 0.5; % how long each step of the shrinking shows
Nseeds = 40;            % how many seed points, so how many obstacles
mapBox = [0 0 1 1];     % the map's box: [xmin ymin xmax ymax]
finalGap = 0.04;        % the gap left between neighboring obstacles
NshrinkSteps = 8;       % the gap opens in this many steps

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_generatePolysFromVoronoiAABB','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: build an obstacle map from scattered points', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% Seed points from the Halton set: they look random but spread out evenly,
% and are the same every time
haltonPoints = scramble(haltonset(2),'RR2');
seedPoints = haltonPoints(1:Nseeds,:);

% The Voronoi cells: V holds the corners, C lists the corners of each cell.
% voronoi gives the same cells as line segments, for drawing
[V,C] = voronoin(seedPoints);
[edgesX, edgesY] = voronoi(seedPoints(:,1), seedPoints(:,2));

% The cells cropped to the map's box, as polytopes
stretch = [1 1]; % no stretching
tiledPolytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, V, C, mapBox, stretch, -1);

% The obstacles: every edge moves in by half the gap. One set per step
gapSizes = linspace(0, finalGap, NshrinkSteps+1);
gapSizes = gapSizes(2:end);
shrunkSets = cell(NshrinkSteps,1);
for ith_step = 1:NshrinkSteps
    shrunkSets{ith_step} = fcn_MapGen_polytopesShrinkEvenly(tiledPolytopes, gapSizes(ith_step)/2, -1);
end

% How much of the box the obstacles cover
boxArea = (mapBox(3)-mapBox(1))*(mapBox(4)-mapBox(2));
coveredPercent = 100*sum([shrunkSets{end}.area])/boxArea;

% What the drawing function needs, in one structure
sceneData.MapBox = mapBox;
sceneData.SeedPoints = seedPoints;
sceneData.EdgesX = edgesX;
sceneData.EdgesY = edgesY;
sceneData.TiledPolytopes = tiledPolytopes;
sceneData.ShrunkSets = shrunkSets;
sceneData.GapSizes = gapSizes;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): fill this box with obstacles, to test a path planner on'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): scatter %.0f seed points in the box. Each will become one obstacle.', Nseeds)}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 3: draw the Voronoi cells. Every place in a cell is closer to its own seed than to any other.'; ...
    'Cells at the edge of the map run on outside the box.'}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({'Panel 4: crop the cells to the box. They now fill it exactly, so nothing can drive through.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({'Panel 5: move every edge inward by the same amount. Gaps open between the obstacles.'}, ...
    NshrinkSteps, secondsPerShrink, drawStage(5)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): %.0f seed points became %.0f obstacles that cover %.0f%% of the box.', Nseeds, numel(shrunkSets{end}), coveredPercent); ...
    'Notice: the gaps between obstacles all have the same width, because every edge moved by the same amount.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_buildMap', StartPanel=startPanel);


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
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene up to a stage (1 the empty box, 2 the seed points, 3 the
% Voronoi cells, 4 the cropped cells, 5 the shrinking, 6 the finished map)
% into cleared axes. At stage 5, stepIndex is the step of the shrinking.
stepLines = {};
mapBox = sceneData.MapBox;
obstacleBlue = [0.2 0.4 0.8];

% The cells or obstacles, under everything else
if 4 == stage
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.TiledPolytopes, obstacleBlue, 'Cells, cropped to the box');
elseif 5 == stage
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.ShrunkSets{stepIndex}, obstacleBlue, 'Obstacles');
    stepLines = {sprintf('The gap is now %.3f wide.', sceneData.GapSizes(stepIndex))};
elseif 6 == stage
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.ShrunkSets{end}, obstacleBlue, 'Obstacles');
end

% The Voronoi edges, as one line (NaN between the pieces)
if 3 == stage
    Nedges = size(sceneData.EdgesX,2);
    lineX = reshape([sceneData.EdgesX; NaN(1,Nedges)],[],1);
    lineY = reshape([sceneData.EdgesY; NaN(1,Nedges)],[],1);
    plot(demoAxes, lineX, lineY, '-', 'Color', obstacleBlue, 'LineWidth', 1.5, 'DisplayName', 'Voronoi cells');
end

% The seed points, until the cells have become obstacles
if stage >= 2 && stage <= 4
    plot(demoAxes, sceneData.SeedPoints(:,1), sceneData.SeedPoints(:,2), '.', 'Color', [0.8 0.2 0.1], 'MarkerSize', 16, ...
        'DisplayName', 'Seed points');
end

% The box
plot(demoAxes, mapBox([1 3 3 1 1]), mapBox([2 2 4 4 2]), 'k-', 'LineWidth', 2, 'DisplayName', 'The map''s box');

axis(demoAxes,'equal');
xlim(demoAxes, mapBox([1 3]) + [-0.15 0.15]);
ylim(demoAxes, mapBox([2 4]) + [-0.15 0.15]);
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
