%% script_demo_MapGen_movingMap
% Demo: a map that changes with time. The seed points drift, each at its own
% speed, and the obstacles around them change shape as they go. This is a
% way to test path planners on moving obstacles.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_movingMap
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 3; script_demo_MapGen_movingMap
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
% - First write of the script. Takes over "Show time-dependent generation of
%   % polytopes from a tiling" from script_demo_MapGen, where it was switched
%   % off for being very slow

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3;   % how long each still panel shows while playing
secondsPerFrame = 0.1; % how long each frame of the animation shows
Nseeds = 20;          % how many seed points, so how many obstacles
Nframes = 80;         % how many moments in time are worked out
totalTime = 8;        % how long the motion lasts, in seconds
typicalSpeed = 0.06;  % typical speed of a seed point, in boxes per second
gapSize = 0.05;       % the gap left between neighboring obstacles
followedSeed = 9;     % this seed point's obstacle is drawn in orange
mapBox = [0 0 1 1];   % the map's box: [xmin ymin xmax ymax]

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
goalText = sprintf('%s: let the obstacles of a map move', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% Where the seed points start: Halton points, the same every time
haltonPoints = scramble(haltonset(2),'RR2');
startSeeds = haltonPoints(1:Nseeds,:);

% Each seed point's velocity. A random stream of its own, so every run shows
% the same motion and the user's own random numbers are left alone
velocityStream = RandStream('mt19937ar','Seed',1);
velocities = typicalSpeed*randn(velocityStream, Nseeds, 2);

% The map at each moment. A seed point that leaves the box on one side comes
% back in on the other (mod). The map is made as a tile (see the demo
% tileMap), so its left edge fits its right edge, and nothing jumps when a
% seed point wraps around
fprintf(1,'Computing %.0f moments of a moving map (about 5 s)...\n', Nframes);
frameTimes = linspace(0, totalTime, Nframes);
frameSeeds = cell(Nframes,1);
frameObstacles = cell(Nframes,1);
for ith_frame = 1:Nframes
    frameSeeds{ith_frame} = mod(startSeeds + velocities*frameTimes(ith_frame), 1);
    tilePolytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(frameSeeds{ith_frame}, mapBox, [1 1], -1);
    frameObstacles{ith_frame} = fcn_MapGen_polytopesShrinkEvenly(tilePolytopes, gapSize/2, -1);
end

% How the followed obstacle's size changes
followedAreas = cellfun(@(obstacles) obstacles(followedSeed).area, frameObstacles);

% What the drawing function needs, in one structure
sceneData.MapBox = mapBox;
sceneData.StartSeeds = startSeeds;
sceneData.Velocities = velocities;
sceneData.FrameTimes = frameTimes;
sceneData.FrameSeeds = frameSeeds;
sceneData.FrameObstacles = frameObstacles;
sceneData.FollowedSeed = followedSeed;
sceneData.FollowedAreas = followedAreas;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): make a map whose obstacles move, to test a planner that must react'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): each of the %.0f seed points gets its own velocity (the arrows show 2 s of motion).', Nseeds); ...
    'A point that leaves the box on one side comes back in on the other.'}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 3: at each moment, a new map is made from where the seed points are. Watch the orange obstacle.'}, ...
    Nframes, secondsPerFrame, drawStage(3)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 4: the orange obstacle''s area over time. It ranges from %.3f to %.3f of the box.', min(followedAreas), max(followedAreas))}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({'Panel 5 (summary): moving the seed points moves the obstacles, with a gap between them at every moment.'; ...
    'Notice: the obstacles also change shape, because each one fills the space its neighbors leave.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_movingMap', StartPanel=startPanel);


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
% Draws one stage (1 the first map, 2 the seed points and their velocities,
% 3 the moving map, 4 the followed obstacle's area over time, 5 the last
% map) into cleared axes. At stage 3, stepIndex is the frame.
stepLines = {};
mapBox = sceneData.MapBox;
followedOrange = [0.9 0.45 0];
obstacleBlue = [0.2 0.4 0.8];

if 4 == stage
    plot(demoAxes, sceneData.FrameTimes, sceneData.FollowedAreas, '-', 'Color', followedOrange, 'LineWidth', 2.5);
    xlim(demoAxes, sceneData.FrameTimes([1 end]));
    ylim(demoAxes, [0 1.2*max(sceneData.FollowedAreas)]);
    xlabel(demoAxes, 'time (s)');
    ylabel(demoAxes, 'area of the orange obstacle (part of the box)');
    grid(demoAxes, 'on');
    return
end

if 2 == stage
    seeds = sceneData.StartSeeds;
    arrows = 2*sceneData.Velocities;
    plot(demoAxes, seeds(:,1), seeds(:,2), '.', 'Color', [0.8 0.2 0.1], 'MarkerSize', 16, 'DisplayName', 'Seed points');
    quiver(demoAxes, seeds(:,1), seeds(:,2), arrows(:,1), arrows(:,2), 'off', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.5, ...
        'DisplayName', 'Velocity');
else
    if 1 == stage
        thisFrame = 1;
    elseif 3 == stage
        thisFrame = stepIndex;
        stepLines = {sprintf('t = %.1f s', sceneData.FrameTimes(thisFrame))};
    else
        thisFrame = numel(sceneData.FrameTimes);
    end
    obstacles = sceneData.FrameObstacles{thisFrame};
    isFollowed = false(size(obstacles));
    isFollowed(sceneData.FollowedSeed) = true;
    fcn_INTERNAL_drawPolytopes(demoAxes, obstacles(~isFollowed), obstacleBlue, 'Obstacles');
    fcn_INTERNAL_drawPolytopes(demoAxes, obstacles(isFollowed), followedOrange, 'The one to watch');
end

plot(demoAxes, mapBox([1 3 3 1 1]), mapBox([2 2 4 4 2]), 'k-', 'LineWidth', 2, 'DisplayName', 'The map''s box');
axis(demoAxes,'equal');
xlim(demoAxes, mapBox([1 3]) + [-0.2 0.2]);
ylim(demoAxes, mapBox([2 4]) + [-0.2 0.2]);
xlabel(demoAxes,'x');
ylabel(demoAxes,'y');
if 3 ~= stage
    % No legend in the animation: building one takes longer than the rest
    % of the frame. Panel 1's legend names the colors
    legend(demoAxes); % fcn_MapGen_demoPanels places it under the plot
end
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
