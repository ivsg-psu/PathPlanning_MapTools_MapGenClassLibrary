%% script_demo_MapGen_shrinkObstacles
% Demo: three ways to shrink the cells of a map into obstacles: to the same
% radius, to radii that vary, or by moving every edge by the same amount.
% Only the last one leaves the same gap everywhere.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_shrinkObstacles
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_MapGen_shrinkObstacles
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
%   % script_demo_fcn_MapGen_polytopesShrinkToGapSize, and the shrinking
%   % demos of script_demo_MapGen

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;      % how long each panel shows while playing
Nseeds = 40;             % how many seed points, so how many obstacles
targetRadius = 0.06;     % the radius to shrink to, for the first two ways
radiusSpread = 0.012;    % standard deviation of the radii, for the second way
gapSize = 0.05;          % the gap to leave, for the third way
mapBox = [0 0 1 1];      % the map's box: [xmin ymin xmax ymax]

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_polytopesShrinkToRadius','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: shrink cells into obstacles, in three ways', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% The cells to shrink: Voronoi cells of Halton points, cropped to the box
haltonPoints = scramble(haltonset(2),'RR2');
seedPoints = haltonPoints(1:Nseeds,:);
[V,C] = voronoin(seedPoints);
tiledPolytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, V, C, mapBox, [1 1], -1);

% Way 1: every obstacle gets the same radius (from its center to its
% farthest corner). Way 2: the radii vary around that value. The radii are
% picked with MATLAB's random numbers, so those are set to a known start
% here, and put back as they were afterward
smallestRadius = 0.001;
oldRandomState = rng;
rng(1);
sameRadius   = fcn_MapGen_polytopesShrinkToRadius(tiledPolytopes, targetRadius, 0, smallestRadius, -1);
variedRadius = fcn_MapGen_polytopesShrinkToRadius(tiledPolytopes, targetRadius, radiusSpread, smallestRadius, -1);
rng(oldRandomState);

% Way 3: every edge moves inward by half the gap
sameGap = fcn_MapGen_polytopesShrinkEvenly(tiledPolytopes, gapSize/2, -1);

% For each way: the distance from each obstacle to its nearest neighbor, and
% how much of the box the obstacles cover
wayLabels = {'1. Same radius', '2. Varied radius', '3. Same gap'};
obstacleSets = {sameRadius, variedRadius, sameGap};
Nways = numel(obstacleSets);
nearestGaps = cell(Nways,1);
coveredPercent = zeros(Nways,1);
for ith_way = 1:Nways
    nearestGaps{ith_way} = fcn_INTERNAL_findNearestGaps(obstacleSets{ith_way});
    coveredPercent(ith_way) = 100*sum([obstacleSets{ith_way}.area]);
end
narrowest = cellfun(@min, nearestGaps);
widest    = cellfun(@max, nearestGaps);

% What the drawing function needs, in one structure
sceneData.MapBox = mapBox;
sceneData.TiledPolytopes = tiledPolytopes;
sceneData.ObstacleSets = obstacleSets;
sceneData.WayLabels = wayLabels;
sceneData.NearestGaps = nearestGaps;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): make obstacles with room to drive between them'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): start from %.0f cells that fill the map. Next, they are shrunk in three ways.', Nseeds)}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 3: way 1, the same radius (%.2f) for all. The obstacles are alike in size;', targetRadius); ...
    sprintf('the gaps are not: the nearest neighbor is %.3f to %.3f away.', narrowest(1), widest(1))}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 4: way 2, radii that vary around %.2f, as real obstacles do.', targetRadius); ...
    sprintf('The nearest neighbor is %.3f to %.3f away.', narrowest(2), widest(2))}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 5: way 3, every edge moves inward by %.3f. Large cells stay large,', gapSize/2); ...
    sprintf('and no obstacle is farther than %.3f from its nearest neighbor.', widest(3))}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({'Panel 6: the distance from each obstacle to its nearest neighbor (one dot per obstacle), for each way'}, ...
    1, secondsPerStep, drawStage(5)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 7 (summary): the ways cover %.0f%%, %.0f%% and %.0f%% of the box; only way 3 keeps one gap.', coveredPercent); ...
    'Notice: use way 3 to test if a vehicle of a given width fits, and ways 1 and 2 to control obstacle size.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_shrinkObstacles', StartPanel=startPanel);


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

%% fcn_INTERNAL_findNearestGaps
function nearestGaps = fcn_INTERNAL_findNearestGaps(polytopes)
% The distance from each polytope to the nearest other one. For two convex
% shapes that do not overlap, the shortest distance always starts at a
% corner of one of them, so it is enough to measure from every corner to
% every edge of the other shape.
Npolys = numel(polytopes);
gapTable = inf(Npolys);
for ith_poly = 1:Npolys
    corners = polytopes(ith_poly).vertices(1:end-1,:);
    for jth_poly = 1:Npolys
        if ith_poly == jth_poly
            continue
        end
        edgeStarts = polytopes(jth_poly).vertices(1:end-1,:);
        edgeVectors = diff(polytopes(jth_poly).vertices);
        for ith_corner = 1:size(corners,1)
            toCorner = corners(ith_corner,:) - edgeStarts;
            % How far along each edge the nearest point is, from 0 to 1
            fraction = sum(toCorner.*edgeVectors,2)./sum(edgeVectors.^2,2);
            fraction = min(max(fraction,0),1);
            distances = sqrt(sum((toCorner - fraction.*edgeVectors).^2,2));
            gapTable(ith_poly,jth_poly) = min(gapTable(ith_poly,jth_poly), min(distances));
        end
    end
end
gapTable = min(gapTable, gapTable'); % from either shape's corners
nearestGaps = min(gapTable,[],2);
end % Ends fcn_INTERNAL_findNearestGaps

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, ~)
% Draws one stage (1 the cells, 2 to 4 the three ways, 5 the chart of the
% distances) into cleared axes.
stepLines = {};
mapBox = sceneData.MapBox;
wayColors = [0.2 0.4 0.8; 0.2 0.6 0.3; 0.9 0.45 0];

if 5 == stage
    Nways = numel(sceneData.NearestGaps);
    for ith_way = 1:Nways
        theseGaps = sort(sceneData.NearestGaps{ith_way});
        % The dots are spread sideways a little, so none hides another
        sideways = 0.3*(mod((1:numel(theseGaps))',7)/6 - 0.5);
        plot(demoAxes, ith_way + sideways, theseGaps, '.', 'Color', wayColors(ith_way,:), 'MarkerSize', 16);
    end
    set(demoAxes, 'XTick', 1:Nways, 'XTickLabel', sceneData.WayLabels);
    xlim(demoAxes, [0.5 Nways+0.5]);
    ylim(demoAxes, [0 1.1*max(vertcat(sceneData.NearestGaps{:}))]);
    ylabel(demoAxes, 'distance to the nearest obstacle');
    grid(demoAxes, 'on');
    return
end

if 1 == stage
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.TiledPolytopes, [0.6 0.6 0.6], 'The cells');
else
    thisWay = stage-1;
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.ObstacleSets{thisWay}, wayColors(thisWay,:), 'Obstacles');
end
plot(demoAxes, mapBox([1 3 3 1 1]), mapBox([2 2 4 4 2]), 'k-', 'LineWidth', 2, 'DisplayName', 'The map''s box');
axis(demoAxes,'equal');
xlim(demoAxes, mapBox([1 3]) + [-0.05 0.05]);
ylim(demoAxes, mapBox([2 4]) + [-0.05 0.05]);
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
