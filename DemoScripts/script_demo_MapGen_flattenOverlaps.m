%% script_demo_MapGen_flattenOverlaps
% Demo: obstacles that overlap, each with its own cost to drive through, are
% cut into pieces that do not overlap. Where obstacles overlap, their costs
% add up.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_flattenOverlaps
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_MapGen_flattenOverlaps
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
%   % script_demo_fcn_MapGen_polytopesFlattenMap

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;      % how long each panel shows while playing
costs = [0.2 0.3 0.4];   % the cost to drive through each of the three areas

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_polytopesFlattenMap','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: cut overlapping obstacles into separate pieces', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% Three areas that overlap: mud, tall grass, and a slope, for example. None
% blocks the way, but each costs something to drive through
clear areas
areas(1).vertices = [0 0; 5 0; 5 4; 0 4; 0 0];
areas(2).vertices = [3 1.5; 8 1.5; 8 5.5; 3 5.5; 3 1.5];
areas(3).vertices = [2 2.8; 6.6 3.4; 4 7; 2 2.8];
areas = fcn_MapGen_polytopesFillFieldsFromVertices(areas, 0, -1);
for ith_area = 1:numel(areas)
    areas(ith_area).cost = costs(ith_area);
end

% The same map, as pieces that do not overlap
pieces = fcn_MapGen_polytopesFlattenMap(areas, -1);

% A check: area times cost, added up, must be the same before and after
costBefore = sum([areas.area].*[areas.cost]);
costAfter  = sum([pieces.area].*[pieces.cost]);

% What the drawing function needs, in one structure
sceneData.Areas = areas;
sceneData.Pieces = pieces;
sceneData.PieceCosts = unique(round([pieces.cost],6));

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): let a planner look up what it costs to drive through any place on this map'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): three areas that overlap, with costs %.1f, %.1f and %.1f. Where they overlap,', costs); ...
    'a place belongs to two or three areas at once, so its cost is not clear.'}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 3: cut the areas where they overlap, and add up the costs there. Darker costs more.'}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 4: split every part into triangles, %.0f in all. Triangles have no inward corners,', numel(pieces)); ...
    'and many planners need that.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 5 (summary): %.0f overlapping areas became %.0f separate pieces.', numel(areas), numel(pieces)); ...
    sprintf('Notice: area times cost adds up to %.3f before and %.3f after, so nothing was lost or counted twice.', costBefore, costAfter); ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(4))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_flattenOverlaps', StartPanel=startPanel);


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
% Draws one stage (1 the areas, 2 the areas with their costs, 3 the parts
% shaded by cost, 4 the same parts as triangles) into cleared axes.
stepLines = {};
areaColors = [0.2 0.4 0.8; 0.2 0.6 0.3; 0.9 0.45 0];

if stage <= 2
    for ith_area = 1:numel(sceneData.Areas)
        thisArea = sceneData.Areas(ith_area);
        fcn_INTERNAL_drawPolytopes(demoAxes, thisArea, areaColors(ith_area,:), sprintf('Area %.0f, cost %.1f', ith_area, thisArea.cost));
    end
    if 2 == stage
        % Each cost, written where only that area is
        places = [1.2 1.2; 7.2 2.6; 3.9 6.1];
        for ith_area = 1:numel(sceneData.Areas)
            text(demoAxes, places(ith_area,1), places(ith_area,2), sprintf('%.1f', sceneData.Areas(ith_area).cost), ...
                'FontWeight', 'bold', 'FontSize', 14, 'HorizontalAlignment', 'center');
        end
    end
else
    highestCost = max(sceneData.PieceCosts);
    for thisCost = sceneData.PieceCosts
        isThisCost = abs([sceneData.Pieces.cost]-thisCost) < 1e-6;
        shade = 1 - 0.85*thisCost/highestCost; % darker costs more
        patchHandle = fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.Pieces(isThisCost), shade*[1 1 1], sprintf('cost %.1f', thisCost));
        if 3 == stage
            set(patchHandle, 'FaceAlpha', 1, 'EdgeColor', 'none');
        else
            set(patchHandle, 'FaceAlpha', 1, 'EdgeColor', [0.9 0.45 0], 'LineWidth', 1);
        end
    end
    for ith_area = 1:numel(sceneData.Areas)
        corners = sceneData.Areas(ith_area).vertices;
        plot(demoAxes, corners(:,1), corners(:,2), '-', 'Color', areaColors(ith_area,:), 'LineWidth', 2.5, 'HandleVisibility', 'off');
    end
end

axis(demoAxes,'equal');
xlim(demoAxes, [-0.5 8.5]);
ylim(demoAxes, [-0.5 7.5]);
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
