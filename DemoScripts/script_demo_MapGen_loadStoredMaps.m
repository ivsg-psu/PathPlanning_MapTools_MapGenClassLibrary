%% script_demo_MapGen_loadStoredMaps
% Demo: load the nine stored test maps, with one short call each, and put a
% boundary around those that have one.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_loadStoredMaps
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_MapGen_loadStoredMaps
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
% - First write of the script: the first demo of fcn_MapGen_loadTestMap

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3;  % how long each still panel shows while playing
secondsPerMap = 2.5; % how long each map shows

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_loadTestMap','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: load a stored test map', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% What each map is, from the header of fcn_MapGen_loadTestMap
mapLabels = { ...
    'a generic canyon', ...
    'a triangular flood plain', ...
    'a comb-shaped map ("the Mustafar mining rig")', ...
    'long river valleys', ...
    'a map with bridges', ...
    'a large map, nearly fully covered', ...
    'a generic obstacle map', ...
    'a map from 24 April 2024', ...
    'a map from a Halton set'};
Nmaps = numel(mapLabels);

% Load them all. Maps 7 and 9 set MATLAB's random numbers to a known start,
% so those are put back afterward as they were
oldRandomState = rng;
storedMaps = cell(Nmaps,1);
for mapIndex = 1:Nmaps
    storedMaps{mapIndex} = fcn_MapGen_loadTestMap(mapIndex);
end

% Maps 5 to 9 can also be loaded with a boundary around them. It comes as
% one more polytope, the first in the list
mapsWithBoundary = 5:9;
addBoundary = 1;
boundedMaps = cell(numel(mapsWithBoundary),1);
for ith_map = 1:numel(mapsWithBoundary)
    boundedMaps{ith_map} = fcn_MapGen_loadTestMap(mapsWithBoundary(ith_map), addBoundary);
end
rng(oldRandomState);

% What the drawing function needs, in one structure
sceneData.MapLabels = mapLabels;
sceneData.StoredMaps = storedMaps;
sceneData.MapsWithBoundary = mapsWithBoundary;
sceneData.BoundedMaps = boundedMaps;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): get a map to test on, without making one first'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({'Panel 2 (setup): one call loads a map by its number. This is map 1:'; ...
    'polytopes = fcn_MapGen_loadTestMap(1);'}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 3: the %.0f stored maps, in order', Nmaps)}, ...
    Nmaps, secondsPerMap, drawStage(3)); ...
    fcn_INTERNAL_makePanel({'Panel 4: a second input of 1 puts a boundary around maps 5 to 9 (black):'; ...
    'polytopes = fcn_MapGen_loadTestMap(5, 1);'}, ...
    numel(mapsWithBoundary), secondsPerMap, drawStage(4)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 5 (summary): %.0f maps are ready to load, from %.0f to %.0f obstacles each.', Nmaps, ...
    min(cellfun(@numel,storedMaps)), max(cellfun(@numel,storedMaps))); ...
    'Notice: the boundary is the first polytope, and it lies around all the others: do not treat it as an obstacle.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_loadStoredMaps', StartPanel=startPanel);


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
% Draws one stage (1 map 9, 2 map 1, 3 each stored map, 4 each map with a
% boundary, 5 the obstacle counts) into cleared axes. At stages 3 and 4,
% stepIndex says which map.
stepLines = {};
obstacleBlue = [0.2 0.4 0.8];

if 5 == stage
    counts = cellfun(@numel, sceneData.StoredMaps);
    bar(demoAxes, 1:numel(counts), counts, 0.6, 'FaceColor', obstacleBlue);
    for ith_map = 1:numel(counts)
        text(demoAxes, ith_map, counts(ith_map), sprintf('%.0f', counts(ith_map)), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
    end
    xlim(demoAxes, [0.4 numel(counts)+0.6]);
    ylim(demoAxes, [0 1.15*max(counts)]);
    set(demoAxes, 'XTick', 1:numel(counts));
    xlabel(demoAxes, 'map number');
    ylabel(demoAxes, 'obstacles');
    return
end

boundary = [];
switch stage
    case 1
        obstacles = sceneData.StoredMaps{9};
    case 2
        obstacles = sceneData.StoredMaps{1};
    case 3
        obstacles = sceneData.StoredMaps{stepIndex};
        stepLines = {sprintf('Map %.0f: %s, %.0f obstacles', stepIndex, sceneData.MapLabels{stepIndex}, numel(obstacles))};
    case 4
        thisMap = sceneData.BoundedMaps{stepIndex};
        boundary = thisMap(1);
        obstacles = thisMap(2:end);
        stepLines = {sprintf('Map %.0f, with its boundary', sceneData.MapsWithBoundary(stepIndex))};
end
fcn_INTERNAL_drawPolytopes(demoAxes, obstacles, obstacleBlue, 'Obstacles');
allCorners = vertcat(obstacles.vertices);
if ~isempty(boundary)
    plot(demoAxes, boundary.vertices(:,1), boundary.vertices(:,2), 'k-', 'LineWidth', 2.5, 'DisplayName', 'Boundary');
    allCorners = [allCorners; boundary.vertices];
end

axis(demoAxes,'equal');
lowest = min(allCorners);
highest = max(allCorners);
margin = 0.05*(highest-lowest);
xlim(demoAxes, [lowest(1)-margin(1), highest(1)+margin(1)]);
ylim(demoAxes, [lowest(2)-margin(2), highest(2)+margin(2)]);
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
