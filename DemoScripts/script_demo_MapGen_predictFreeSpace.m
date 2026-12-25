%% script_demo_MapGen_predictFreeSpace
% Demo: predict how much of a map is free to drive in from the gap between
% its obstacles, and compare the prediction with the measured free space.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_predictFreeSpace
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_MapGen_predictFreeSpace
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
%   % script_demo_fcn_MapGen_polytopesPredictUnoccupancyRatio
% - Both predictions are solid lines, not one dashed (Sean, T002)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;         % how long each still panel shows while playing
secondsPerGap = 1.2;        % how long each map shows as the gap grows
Nseeds = 18;                % how many seed points, so how many obstacles
gapSizes = [0.02 0.05 0.08 0.11 0.14]; % the gaps to try
mapBox = [0 0 1 1];         % the map's box: [xmin ymin xmax ymax]

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_polytopesPredictUnoccupancyRatio','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: predict how much of a map is free', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% Cells that fill the box, from Halton points
haltonPoints = scramble(haltonset(2),'RR2');
seedPoints = haltonPoints(1:Nseeds,:);
[V,C] = voronoin(seedPoints);
tiledPolytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, V, C, mapBox, [1 1], -1);

% For each gap: shrink the cells, then measure the free space, and predict
% it in two ways. The function uses MATLAB's random numbers for some of its
% other estimates, so those are set to a known start here, and put back as
% they were afterward
Ngaps = numel(gapSizes);
fprintf(1,'Computing the free space of %.0f maps (about 10 s)...\n', Ngaps);
obstacleSets = cell(Ngaps,1);
measuredFree  = zeros(Ngaps,1);
fromEdges     = zeros(Ngaps,1);
fromEdgesAndCorners = zeros(Ngaps,1);
oldRandomState = rng;
rng(1);
for ith_gap = 1:Ngaps
    obstacleSets{ith_gap} = fcn_MapGen_polytopesShrinkEvenly(tiledPolytopes, gapSizes(ith_gap)/2, -1);
    estimates = fcn_MapGen_polytopesPredictUnoccupancyRatio(tiledPolytopes, obstacleSets{ith_gap}, gapSizes(ith_gap), -1);
    measuredFree(ith_gap) = estimates.A_unocc_meas;
    fromEdges(ith_gap)    = estimates.A_unocc_est_perim;
    fromEdgesAndCorners(ith_gap) = estimates.A_unocc_est_parallelograms_and_kites;
end
rng(oldRandomState);

% How far off each prediction is at the narrowest and the widest gap, in
% percent of the whole box
firstEdges   = 100*abs(fromEdges(1)-measuredFree(1));
firstCorners = 100*abs(fromEdgesAndCorners(1)-measuredFree(1));
lastEdges    = 100*abs(fromEdges(end)-measuredFree(end));
lastCorners  = 100*abs(fromEdgesAndCorners(end)-measuredFree(end));

% What the drawing function needs, in one structure
sceneData.MapBox = mapBox;
sceneData.GapSizes = gapSizes;
sceneData.TiledPolytopes = tiledPolytopes;
sceneData.ObstacleSets = obstacleSets;
sceneData.MeasuredFree = measuredFree;
sceneData.FromEdges = fromEdges;
sceneData.FromEdgesAndCorners = fromEdgesAndCorners;
sceneData.StripGap = 3; % the gap shown close up

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): know how much of a map is free to drive in before making it'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({'Panel 2 (setup): the same obstacles, with a wider gap each time'}, ...
    Ngaps, secondsPerGap, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 3: around each obstacle, the free space is a strip half a gap wide (green). So the first prediction'; ...
    'is: half the gap, times the length of all the edges.'}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({'Panel 4: that leaves out a small piece at every corner (orange). The second prediction adds those.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({'Panel 5: the free space, measured and predicted, for each gap'}, ...
    1, secondsPerStep, drawStage(5)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): at the narrowest gap, the predictions are off by %.1f%% and %.1f%% of the box (without and with corners);', firstEdges, firstCorners); ...
    sprintf('at the widest, by %.0f%% and %.0f%%.', lastEdges, lastCorners); ...
    'Notice: trust them for narrow gaps only. As obstacles shrink, their short edges vanish, and the predictions come out too low.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_predictFreeSpace', StartPanel=startPanel);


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
% Draws one stage (1 one map, 2 the map with each gap, 3 the strips along
% the edges, 4 the same with the corner pieces, 5 the chart) into cleared
% axes. At stage 2, stepIndex is the gap.
stepLines = {};
mapBox = sceneData.MapBox;
obstacleBlue = [0.2 0.4 0.8];
edgeGreen = [0.2 0.6 0.3];
cornerOrange = [0.9 0.45 0];

if 5 == stage
    plot(demoAxes, sceneData.GapSizes, 100*sceneData.MeasuredFree, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 9, 'DisplayName', 'Measured');
    % A thin line over a wide one, so that both show where they overlap
    plot(demoAxes, sceneData.GapSizes, 100*sceneData.FromEdges, '-', 'Color', edgeGreen, 'LineWidth', 5, 'DisplayName', 'Predicted: edges');
    plot(demoAxes, sceneData.GapSizes, 100*sceneData.FromEdgesAndCorners, '-', 'Color', cornerOrange, 'LineWidth', 2,'DisplayName', 'Predicted: edges and corners');
    xlim(demoAxes, [0 1.05*max(sceneData.GapSizes)]);
    ylim(demoAxes, [0 100]);
    xlabel(demoAxes, 'gap between the obstacles');
    ylabel(demoAxes, 'free space (% of the box)');
    grid(demoAxes, 'on');
    legend(demoAxes);
    return
end

if 2 == stage
    thisGap = stepIndex;
    stepLines = {sprintf('Gap %.2f: %.0f%% of the box is free.', sceneData.GapSizes(thisGap), 100*sceneData.MeasuredFree(thisGap))};
else
    thisGap = sceneData.StripGap;
end
obstacles = sceneData.ObstacleSets{thisGap};

if 3 == stage || 4 == stage
    % The cells in orange, then a green strip on each obstacle's edges. What
    % stays orange is the corner pieces
    if 4 == stage
        cellPatch = fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.TiledPolytopes, cornerOrange, 'Pieces at the corners');
        set(cellPatch, 'FaceAlpha', 1, 'EdgeColor', [1 1 1]);
    end
    strips = fcn_INTERNAL_makeStrips(obstacles, sceneData.GapSizes(thisGap)/2);
    stripPatch = fcn_INTERNAL_drawPolytopes(demoAxes, strips, [0.6 0.85 0.65], 'Strips along the edges');
    set(stripPatch, 'FaceAlpha', 1, 'EdgeColor', edgeGreen, 'LineWidth', 0.5);
end
obstaclePatch = fcn_INTERNAL_drawPolytopes(demoAxes, obstacles, obstacleBlue, 'Obstacles');
if 3 == stage || 4 == stage
    set(obstaclePatch, 'FaceColor', [0.72 0.79 0.93], 'FaceAlpha', 1);
end
plot(demoAxes, mapBox([1 3 3 1 1]), mapBox([2 2 4 4 2]), 'k-', 'LineWidth', 2, 'DisplayName', 'The map''s box');

axis(demoAxes,'equal');
if 3 == stage || 4 == stage
    xlim(demoAxes, [0.25 0.85]); % close up, to see the strips
    ylim(demoAxes, [0.25 0.85]);
else
    xlim(demoAxes, mapBox([1 3]) + [-0.05 0.05]);
    ylim(demoAxes, mapBox([2 4]) + [-0.05 0.05]);
end
xlabel(demoAxes,'x');
ylabel(demoAxes,'y');
legend(demoAxes); % fcn_MapGen_demoPanels places it under the plot
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeStrips
function strips = fcn_INTERNAL_makeStrips(polytopes, stripWidth)
% One rectangle outside each edge of each polytope, stripWidth wide. The
% corners run counter-clockwise, so the outside is on the right
strips = struct('vertices', {});
for ith_poly = 1:numel(polytopes)
    corners = polytopes(ith_poly).vertices;
    for ith_edge = 1:size(corners,1)-1
        edgeVector = corners(ith_edge+1,:) - corners(ith_edge,:);
        edgeLength = norm(edgeVector);
        if ~(edgeLength > 0)
            continue
        end
        outward = stripWidth*[edgeVector(2) -edgeVector(1)]/edgeLength;
        strips(end+1).vertices = [corners(ith_edge,:); corners(ith_edge,:)+outward; ...
            corners(ith_edge+1,:)+outward; corners(ith_edge+1,:); corners(ith_edge,:)]; %#ok<AGROW>
    end
end
end % Ends fcn_INTERNAL_makeStrips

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
