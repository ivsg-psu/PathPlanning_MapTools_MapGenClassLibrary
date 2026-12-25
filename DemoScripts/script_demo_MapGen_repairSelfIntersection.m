%% script_demo_MapGen_repairSelfIntersection
% Demo: repair an outline that crosses itself, as hand-drawn or surveyed
% obstacles sometimes do, in three steps: find the crossings, keep what can
% be seen from a point inside, and remove the points that are not corners.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_repairSelfIntersection
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_MapGen_repairSelfIntersection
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
%   % script_demo_removalOfSelfIntersection. Its last check expected a point
%   % that lies in the middle of a straight edge, so it always failed
% - The lines of sight are solid lines, not dotted ones (Sean, T002)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 4;  % how long each panel shows while playing
outline = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0]; % the outline to repair: its corners, in order, the first one repeated
insidePoint = [0.5 0.5]; % a point inside the part to keep

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_polytopeFindSelfIntersections','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: repair an outline that crosses itself', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% Step 1: add a point wherever the outline crosses itself
withCrossings = fcn_MapGen_polytopeFindSelfIntersections(outline, -1);
isNew = ~ismember(round(withCrossings,6), round(outline,6), 'rows');
crossingPoints = unique(withCrossings(isNew,:), 'rows');

% Step 2: look from the inside point toward every point, and keep the first
% place where the outline is met
wallStarts = withCrossings(1:end-1,:);
wallEnds   = withCrossings(2:end,:);
seenPoints = fcn_MapGen_polytopeProjectVerticesOntoWalls(insidePoint, withCrossings, wallStarts, wallEnds, -1);

% Step 3: remove repeated points, and points in the middle of an edge
repairedCorners = fcn_MapGen_polytopeRemoveColinearVertices(seenPoints, -1);

% The result as a polytope: its first corner is repeated at the end
if ~isequal(repairedCorners(1,:), repairedCorners(end,:))
    repairedCorners = [repairedCorners; repairedCorners(1,:)];
end
clear repaired
repaired.vertices = repairedCorners;
repaired = fcn_MapGen_polytopesFillFieldsFromVertices(repaired, 0, -1);

% What the drawing function needs, in one structure
sceneData.Outline = outline;
sceneData.InsidePoint = insidePoint;
sceneData.CrossingPoints = crossingPoints;
sceneData.WithCrossings = withCrossings;
sceneData.SeenPoints = seenPoints;
sceneData.Repaired = repaired;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): turn this outline into a proper obstacle. It crosses itself, so its inside is unclear.'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): the outline goes through its %.0f corners in order. The green dot is inside the part to keep.', size(outline,1)-1)}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 3: find where the outline crosses itself. Here, that is %.0f place.', size(crossingPoints,1))}, ...
    1, secondsPerStep, drawStage(3)); ...
    fcn_INTERNAL_makePanel({'Panel 4: look from the green dot toward every point. Keep the first place where each line of sight'; ...
    'meets the outline. What lies behind it is cut off.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 5: of the %.0f points kept, remove repeats and points in the middle of an edge. %.0f corners are left.', ...
    size(seenPoints,1), size(repaired.vertices,1)-1)}, ...
    1, secondsPerStep, drawStage(5)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): the repaired obstacle has %.0f corners and an area of %.3f.', size(repaired.vertices,1)-1, repaired.area); ...
    'Notice: the part above the crossing is gone. A green dot placed there would keep that part instead.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_repairSelfIntersection', StartPanel=startPanel);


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
% Draws one stage (1 the outline, 2 its numbered corners and the inside
% point, 3 the crossing, 4 the lines of sight, 5 the corners kept, 6 the
% repaired obstacle) into cleared axes.
stepLines = {};
outline = sceneData.Outline;
insidePoint = sceneData.InsidePoint;
outlineGray = [0.45 0.45 0.45];
keptBlue = [0.2 0.4 0.8];

if stage >= 5
    fcn_INTERNAL_drawPolytopes(demoAxes, sceneData.Repaired, keptBlue, 'The repaired obstacle');
end
plot(demoAxes, outline(:,1), outline(:,2), '-', 'Color', outlineGray, 'LineWidth', 2, 'DisplayName', 'The outline');

if 2 == stage
    plot(demoAxes, outline(1:end-1,1), outline(1:end-1,2), 'o', 'Color', outlineGray, 'MarkerFaceColor', outlineGray, 'DisplayName', 'Its corners, in order');
    center = mean(outline(1:end-1,:));
    for ith_corner = 1:size(outline,1)-1
        % Each number is a little outside its corner
        direction = outline(ith_corner,:) - center;
        place = outline(ith_corner,:) + 0.09*direction/norm(direction);
        text(demoAxes, place(1), place(2), sprintf('%.0f', ith_corner), 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    end
end
if 3 == stage || 4 == stage
    plot(demoAxes, sceneData.CrossingPoints(:,1), sceneData.CrossingPoints(:,2), 'o', 'Color', [0.8 0.1 0.1], 'MarkerSize', 12, 'LineWidth', 2.5, ...
        'DisplayName', 'It crosses itself here');
end
if 4 == stage
    % The lines of sight, as one line (NaN between them)
    targets = sceneData.WithCrossings;
    Ntargets = size(targets,1);
    sightX = reshape([insidePoint(1)*ones(1,Ntargets); targets(:,1)'; NaN(1,Ntargets)],[],1);
    sightY = reshape([insidePoint(2)*ones(1,Ntargets); targets(:,2)'; NaN(1,Ntargets)],[],1);
    plot(demoAxes, sightX, sightY, '-', 'Color', [0.55 0.8 0.6], 'LineWidth', 1.5, 'DisplayName', 'Lines of sight');
end
if 4 == stage || 5 == stage
    plot(demoAxes, sceneData.SeenPoints(:,1), sceneData.SeenPoints(:,2), 's', 'Color', keptBlue, 'MarkerFaceColor', keptBlue, 'MarkerSize', 8, ...
        'DisplayName', 'Points kept');
end
if 5 == stage
    corners = sceneData.Repaired.vertices(1:end-1,:);
    plot(demoAxes, corners(:,1), corners(:,2), 'ko', 'MarkerSize', 14, 'LineWidth', 2, 'DisplayName', 'Real corners');
end
if stage >= 2
    plot(demoAxes, insidePoint(1), insidePoint(2), '.', 'Color', [0.2 0.6 0.3], 'MarkerSize', 28, 'DisplayName', 'The inside point');
end

axis(demoAxes,'equal');
xlim(demoAxes, [min(outline(:,1)) max(outline(:,1))] + [-0.4 0.4]);
ylim(demoAxes, [min(outline(:,2)) max(outline(:,2))] + [-0.2 0.2]);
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
