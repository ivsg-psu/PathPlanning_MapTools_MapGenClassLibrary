%% script_demo_MapGen_measureMap
% Demo: measure how crowded a map is, by counting how many obstacles a
% straight path across it would meet (the map's linear density), and how
% similar two paths side by side are.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_measureMap
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_MapGen_measureMap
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
% - First write of the script. Takes over the fcn_MapGen_statsPolytopes
%   % demos of script_demo_MapGen
% - The average is a solid line, not a dashed one (Sean, T002)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;   % how long each still panel shows while playing
secondsPerLine = 1.2; % how long each sample line shows
Nseeds = 18;          % how many seed points, so how many obstacles
obstacleRadius = 0.07; % the obstacles' radius
mapBox = [0 0 1 1];   % the map's box: [xmin ymin xmax ymax]

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_statsPolytopes','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: measure how crowded a map is', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% A sparse map: cells of Halton points, shrunk to small obstacles
haltonPoints = scramble(haltonset(2),'RR2');
seedPoints = haltonPoints(1:Nseeds,:);
[V,C] = voronoin(seedPoints);
tiledPolytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, V, C, mapBox, [1 1], -1);
obstacles = fcn_MapGen_polytopesShrinkToRadius(tiledPolytopes, obstacleRadius, 0, 0.001, -1);

% Measure it. The function picks some of its sample lines with MATLAB's
% random numbers, so those are set to a known start here, and put back as
% they were afterward
oldRandomState = rng;
rng(1);
mapStats = fcn_MapGen_statsPolytopes(obstacles, -1);
rng(oldRandomState);

% The evenly spaced lines the function counted along, and its counts
lineHeights = mapStats.experimental_linear_density_ySampling;
lineCounts  = mapStats.experimental_linear_density;
Nlines = numel(lineHeights);
Nmisses = sum(0 == lineCounts);

% Which obstacles each line meets, for drawing: those with a corner on or
% below the line and one on or above it
isMet = false(Nlines, numel(obstacles));
for ith_line = 1:Nlines
    for ith_poly = 1:numel(obstacles)
        isMet(ith_line,ith_poly) = min(obstacles(ith_poly).yv) <= lineHeights(ith_line) && max(obstacles(ith_poly).yv) >= lineHeights(ith_line);
    end
end

% What the drawing function needs, in one structure
sceneData.MapBox = mapBox;
sceneData.Obstacles = obstacles;
sceneData.LineHeights = lineHeights;
sceneData.LineCounts = lineCounts;
sceneData.IsMet = isMet;
sceneData.MapStats = mapStats;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): say how crowded this map is with one number, to compare it with other maps'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): drive straight across the map along %.0f lines, evenly spaced.', Nlines)}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 3: count the obstacles each line meets (orange).'}, ...
    Nlines, secondsPerLine, drawStage(3)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 4: the average count is %.1f obstacles per line. This is the map''s linear density.', mapStats.experimental_linear_density_mean); ...
    sprintf('%.0f of the %.0f lines met nothing, and counted as 0.', Nmisses, Nlines)}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({'Panel 5: move a path sideways. How many of the same obstacles does it still meet?'; ...
    sprintf('Beyond about %.2f to either side, none: the two paths then test different parts of the map.', mapStats.maxSimilarPathWidth/2)}, ...
    1, secondsPerStep, drawStage(5)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): a straight path across this map meets %.1f obstacles on average.', mapStats.experimental_linear_density_mean); ...
    'Notice: count the misses too. Without them, a sparse map looks more crowded than it is.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(2))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_measureMap', StartPanel=startPanel);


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
% Draws one stage (1 the map, 2 all the sample lines, 3 one line and the
% obstacles it meets, 4 the counts, 5 how similar neighboring paths are)
% into cleared axes. At stage 3, stepIndex is the line.
stepLines = {};
mapBox = sceneData.MapBox;
metOrange = [0.9 0.45 0];
obstacleBlue = [0.2 0.4 0.8];
mapStats = sceneData.MapStats;

if 4 == stage
    barh(demoAxes, sceneData.LineHeights, sceneData.LineCounts, 0.6, 'FaceColor', metOrange, 'DisplayName', 'Obstacles met');
    averageCount = mapStats.experimental_linear_density_mean;
    plot(demoAxes, averageCount*[1 1], mapBox([2 4]), 'k-', 'LineWidth', 2.5,'DisplayName', sprintf('Average, %.1f', averageCount));
    xlim(demoAxes, [0 max(sceneData.LineCounts)+1]);
    ylim(demoAxes, mapBox([2 4]));
    set(demoAxes, 'XTick', 0:max(sceneData.LineCounts)+1);
    xlabel(demoAxes, 'obstacles met');
    ylabel(demoAxes, 'y of the line');
    grid(demoAxes, 'on');
    legend(demoAxes);
    return
elseif 5 == stage
    plot(demoAxes, mapStats.ratio_overlaps_ySampling, 100*mapStats.ratio_overlaps, '.-', 'Color', obstacleBlue, 'LineWidth', 2, 'MarkerSize', 14);
    xlim(demoAxes, mapStats.ratio_overlaps_ySampling([1 end]));
    ylim(demoAxes, [0 105]);
    xlabel(demoAxes, 'how far the path is moved sideways');
    ylabel(demoAxes, 'same obstacles still met (%)');
    grid(demoAxes, 'on');
    return
end

if 3 == stage
    metNow = sceneData.IsMet(stepIndex,:);
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.Obstacles(~metNow), obstacleBlue, 'Obstacles');
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.Obstacles(metNow), metOrange, 'Met by this line');
    plot(demoAxes, mapBox([1 3]), sceneData.LineHeights(stepIndex)*[1 1], 'k-', 'LineWidth', 2.5, 'DisplayName', 'The path');
    if 0 == sceneData.LineCounts(stepIndex)
        stepLines = {sprintf('Line %.0f meets no obstacles: it counts as 0.', stepIndex)};
    else
        stepLines = {sprintf('Line %.0f meets %.0f.', stepIndex, sceneData.LineCounts(stepIndex))};
    end
else
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.Obstacles, obstacleBlue, 'Obstacles');
    if 2 == stage
        Nlines = numel(sceneData.LineHeights);
        lineX = repmat([mapBox([1 3]) NaN], 1, Nlines);
        lineY = reshape([sceneData.LineHeights'; sceneData.LineHeights'; NaN(1,Nlines)], 1, []);
        plot(demoAxes, lineX, lineY, 'k-', 'LineWidth', 1, 'DisplayName', 'Sample lines');
    end
end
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
