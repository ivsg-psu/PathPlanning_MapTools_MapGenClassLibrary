%% script_demo_MapGen_tileMap
% Demo: make a map whose copies fit together like floor tiles, with no
% seams, so one small map can cover an area of any size.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_tileMap
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_MapGen_tileMap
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
% - First write of the script. Takes over "Generate a Voronoi tiling that
%   % is a true tile" from script_demo_MapGen

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3;  % how long each still panel shows while playing
secondsPerCopy = 0.7; % how long each step shows as the copies are placed
Nseeds = 30;         % how many seed points in the map
mapBox = [0 0 1 1];  % the map's box: [xmin ymin xmax ymax]

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_generatePolysFromVoronoiAABBWithTiling','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: make a map that repeats without seams', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% Seed points from the Halton set: spread out evenly, the same every time
haltonPoints = scramble(haltonset(2),'RR2');
seedPoints = haltonPoints(1:Nseeds,:);

% Where the nine copies go, in boxes from the middle one: the middle first
copyOffsets = [0 0; 1 0; 1 1; 0 1; -1 1; -1 0; -1 -1; 0 -1; 1 -1];
Ncopies = size(copyOffsets,1);
boxSize = [mapBox(3)-mapBox(1), mapBox(4)-mapBox(2)];

% The seed points copied into all nine boxes, and the Voronoi cells of all
% of them, as line segments for drawing
copiedSeeds = zeros(Ncopies*Nseeds,2);
for ith_copy = 1:Ncopies
    copiedSeeds((ith_copy-1)*Nseeds+(1:Nseeds),:) = seedPoints + copyOffsets(ith_copy,:).*boxSize;
end
[edgesX, edgesY] = voronoi(copiedSeeds(:,1), copiedSeeds(:,2));

% The tile: the function copies the seed points as above, and keeps only
% the cells of the middle box's own seeds
stretch = [1 1]; % no stretching
tilePolytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, mapBox, stretch, -1);

% For comparison: the same seed points, with the cells cut off at the box
[V,C] = voronoin(seedPoints);
croppedPolytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, V, C, mapBox, stretch, -1);

% A tile that repeats without gaps or overlaps is exactly as large as its box
tileArea = sum([tilePolytopes.area]);
boxArea = prod(boxSize);

% What the drawing function needs, in one structure
sceneData.MapBox = mapBox;
sceneData.BoxSize = boxSize;
sceneData.SeedPoints = seedPoints;
sceneData.CopiedSeeds = copiedSeeds;
sceneData.EdgesX = edgesX;
sceneData.EdgesY = edgesY;
sceneData.CopyOffsets = copyOffsets;
sceneData.TilePolytopes = tilePolytopes;
sceneData.CroppedPolytopes = croppedPolytopes;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): cover a large area by repeating one small map, with no seams between the copies'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): %.0f seed points in one box', Nseeds)}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 3: copy the seed points into the eight boxes around it, then find the Voronoi cells of them all.'}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({'Panel 4: keep only the cells of the middle box''s own seeds. This is the tile.'; ...
    'Some cells stick out of the box, and in other places the box is not filled.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({'Panel 5: place copies of the tile. What sticks out of one copy fills what is missing in the next.'}, ...
    Ncopies, secondsPerCopy, drawStage(5)); ...
    fcn_INTERNAL_makePanel({'Panel 6: compare with cells that are cut off at the box. Their copies meet in straight seams,'; ...
    'which become long straight roads once the cells are shrunk into obstacles.'}, ...
    1, secondsPerStep, drawStage(6)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 7 (summary): the tile''s area is %.4f, the box''s is %.4f, so the copies leave no gaps and no overlaps.', tileArea, boxArea); ...
    'Notice: try to find where one copy ends and the next begins without looking at the colors.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(7))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_tileMap', StartPanel=startPanel);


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
% Draws one stage (1 the empty box, 2 its seed points, 3 the copied seeds
% and their cells, 4 the tile, 5 the copies being placed, 6 copies of the
% cropped map, 7 all the copies) into cleared axes. At stage 5, stepIndex is
% how many copies are placed.
stepLines = {};
mapBox = sceneData.MapBox;
copyColors = [0.2 0.4 0.8; 0.9 0.45 0; 0.2 0.6 0.3; 0.9 0.45 0; 0.2 0.6 0.3; 0.9 0.45 0; 0.2 0.6 0.3; 0.9 0.45 0; 0.2 0.6 0.3];

if 3 == stage
    % The Voronoi edges, as one line (NaN between the pieces)
    Nedges = size(sceneData.EdgesX,2);
    lineX = reshape([sceneData.EdgesX; NaN(1,Nedges)],[],1);
    lineY = reshape([sceneData.EdgesY; NaN(1,Nedges)],[],1);
    plot(demoAxes, lineX, lineY, '-', 'Color', [0.2 0.4 0.8], 'DisplayName', 'Voronoi cells');
    plot(demoAxes, sceneData.CopiedSeeds(:,1), sceneData.CopiedSeeds(:,2), '.', 'Color', [0.6 0.6 0.6], 'MarkerSize', 10, ...
        'DisplayName', 'Copied seed points');
end
if 4 == stage
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.TilePolytopes, copyColors(1,:), 'The tile');
end
if stage >= 5
    if 5 == stage
        Nplaced = stepIndex;
        stepLines = {sprintf('%.0f of %.0f copies placed.', Nplaced, size(sceneData.CopyOffsets,1))};
    else
        Nplaced = size(sceneData.CopyOffsets,1);
    end
    if 6 == stage
        polytopes = sceneData.CroppedPolytopes;
    else
        polytopes = sceneData.TilePolytopes;
    end
    for ith_copy = 1:Nplaced
        movedPolytopes = polytopes;
        shift = sceneData.CopyOffsets(ith_copy,:).*sceneData.BoxSize;
        for ith_poly = 1:numel(movedPolytopes)
            movedPolytopes(ith_poly).vertices = polytopes(ith_poly).vertices + shift;
        end
        patchHandle = fcn_INTERNAL_drawPolytopes(demoAxes, movedPolytopes, copyColors(ith_copy,:), 'The map''s first copy');
        if ith_copy > 1
            set(patchHandle, 'HandleVisibility', 'off'); % one legend entry is enough
        end
    end
end
if 2 == stage || 3 == stage
    plot(demoAxes, sceneData.SeedPoints(:,1), sceneData.SeedPoints(:,2), '.', 'Color', [0.8 0.2 0.1], 'MarkerSize', 14, ...
        'DisplayName', 'The box''s own seed points');
end
if stage <= 4
    plot(demoAxes, mapBox([1 3 3 1 1]), mapBox([2 2 4 4 2]), 'k-', 'LineWidth', 2, 'DisplayName', 'The map''s box');
end

axis(demoAxes,'equal');
if stage <= 2 || 4 == stage
    margin = 0.25*sceneData.BoxSize; % close up, to see the one box
else
    margin = 1.2*sceneData.BoxSize;  % all nine boxes
end
xlim(demoAxes, mapBox([1 3]) + margin(1)*[-1 1]);
ylim(demoAxes, mapBox([2 4]) + margin(2)*[-1 1]);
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
