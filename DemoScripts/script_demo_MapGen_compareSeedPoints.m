%% script_demo_MapGen_compareSeedPoints
% Demo: compare five ways of scattering seed points (Halton, Sobol, Latin
% hypercube, uniform random, normal random) by how evenly the resulting
% cells cover the map.
%
% How to run: first run script_demo_MapGen from the repo root (it puts this
% repo's folders on the path), then either choose this demo from its menu,
% or type:
%       script_demo_MapGen_compareSeedPoints
% To open it at a chosen panel (as an explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_MapGen_compareSeedPoints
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
%   % script_demo_compare_random_normal_to_halton, and "Generate a set of
%   % polytopes from various pseudo-random sources" of script_demo_MapGen

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3;  % how long each still panel shows while playing
secondsPerMap = 4;   % how long each of the five maps shows
Nseeds = 100;        % how many seed points in each map
randomSeed = 1;      % another whole number gives other random maps (a few stop with an error: MapGen's bug B012)
mapBox = [0 0 1 1];  % the map's box: [xmin ymin xmax ymax]

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_MapGen_generatePolysFromSeedGeneratorNames','file') || ~exist('fcn_MapGen_demoPanels','file')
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
goalText = sprintf('%s: compare five ways of scattering seed points', demoLabel);
if exist('demoStartPanel','var')
    startPanel = demoStartPanel;
    clear demoStartPanel
else
    startPanel = 1;
end

%% The work: every result the panels show, computed first
% The five ways, as fcn_MapGen_generatePolysFromSeedGeneratorNames names
% them, and in words
generatorNames  = {'haltonset', 'sobolset', 'latin', 'rand', 'randn'};
generatorLabels = {'Halton set', 'Sobol set', 'Latin hypercube', 'Uniform random', 'Normal random'};
Ngenerators = numel(generatorNames);

% One map for each. Most of them use MATLAB's random numbers, so those are
% set to a known start here, and put back as they were afterward
oldRandomState = rng;
rng(randomSeed);
cellSets = cell(Ngenerators,1);
areaSpread = zeros(Ngenerators,1);
for ith_generator = 1:Ngenerators
    cellSets{ith_generator} = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
        generatorNames{ith_generator}, [1 Nseeds], mapBox, [1 1], -1);

    % How uneven: the standard deviation of the cell areas, in percent of
    % the average area. 0 would mean that all the cells are equally large
    cellAreas = [cellSets{ith_generator}.area];
    areaSpread(ith_generator) = 100*std(cellAreas)/mean(cellAreas);
end
rng(oldRandomState);

[~, mostEven]  = min(areaSpread);
[~, leastEven] = max(areaSpread);

% What the drawing function needs, in one structure
sceneData.MapBox = mapBox;
sceneData.Nseeds = Nseeds;
sceneData.Labels = generatorLabels;
sceneData.CellSets = cellSets;
sceneData.AreaSpread = areaSpread;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
    fcn_INTERNAL_makePanel({'Panel 1 (goal): find which way of scattering seed points covers a map most evenly'}, ...
    1, secondsPerStep, drawStage(1)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): each map gets %.0f seed points in the same box. If all its cells were equal,', Nseeds); ...
    'each would be as large as the square shown here.'}, ...
    1, secondsPerStep, drawStage(2)); ...
    fcn_INTERNAL_makePanel({'Panel 3: the five maps. Orange cells are less than half the average size, blue ones more than twice.'}, ...
    Ngenerators, secondsPerMap, drawStage(3)); ...
    fcn_INTERNAL_makePanel({'Panel 4: how much the cell areas vary, for each way. Shorter bars mean more even maps.'}, ...
    1, secondsPerStep, drawStage(4)); ...
    fcn_INTERNAL_makePanel({sprintf('Panel 5 (summary): in these maps, %s is the most even (%.0f%%) and %s the least (%.0f%%).', ...
    generatorLabels{mostEven}, areaSpread(mostEven), generatorLabels{leastEven}, areaSpread(leastEven)); ...
    'Notice: random points clump and leave holes; Halton and Sobol points are chosen to avoid both.'; ...
    ['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, ...
    1, secondsPerStep, drawStage(4))];

%% Play the panels
fcn_MapGen_demoPanels(panels, Goal=goalText, FigureTag='script_demo_MapGen_compareSeedPoints', StartPanel=startPanel);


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
% Draws one stage (1 the empty box, 2 a cell of average size, 3 one of the
% five maps, 4 the bar chart) into cleared axes. At stage 3, stepIndex says
% which map.
stepLines = {};
mapBox = sceneData.MapBox;
averageArea = (mapBox(3)-mapBox(1))*(mapBox(4)-mapBox(2))/sceneData.Nseeds;

if 4 == stage
    Nbars = numel(sceneData.AreaSpread);
    barh(demoAxes, 1:Nbars, sceneData.AreaSpread, 0.6, 'FaceColor', [0.2 0.4 0.8]);
    for ith_bar = 1:Nbars
        text(demoAxes, sceneData.AreaSpread(ith_bar), ith_bar, sprintf('  %.0f%%', sceneData.AreaSpread(ith_bar)), 'FontWeight', 'bold');
    end
    set(demoAxes, 'YDir', 'reverse', 'YTick', 1:Nbars, 'YTickLabel', sceneData.Labels);
    ylim(demoAxes, [0.4 Nbars+0.6]);
    xlim(demoAxes, [0 1.15*max(sceneData.AreaSpread)]);
    xlabel(demoAxes, 'spread of the cell areas (% of the average area)');
    grid(demoAxes, 'on');
    return
end

if 2 == stage
    halfSide = sqrt(averageArea)/2;
    center = [mapBox(1)+mapBox(3), mapBox(2)+mapBox(4)]/2;
    patch(demoAxes, center(1)+halfSide*[-1 1 1 -1], center(2)+halfSide*[-1 -1 1 1], [0.7 0.7 0.7], ...
        'EdgeColor', [0.4 0.4 0.4], 'LineWidth', 1.5, 'DisplayName', 'A cell of average size');
elseif 3 == stage
    cells = sceneData.CellSets{stepIndex};
    relativeArea = [cells.area]/averageArea;
    isSmall = relativeArea < 0.5;
    isLarge = relativeArea > 2;
    fcn_INTERNAL_drawPolytopes(demoAxes, cells(~isSmall & ~isLarge), [0.6 0.6 0.6], 'In between');
    fcn_INTERNAL_drawPolytopes(demoAxes, cells(isSmall), [0.9 0.45 0], 'Less than half the average');
    fcn_INTERNAL_drawPolytopes(demoAxes, cells(isLarge), [0.1 0.3 0.9], 'More than twice the average');
    stepLines = {sprintf('%s: %.0f cells are small, %.0f are large; the areas vary by %.0f%% of the average.', ...
        sceneData.Labels{stepIndex}, sum(isSmall), sum(isLarge), sceneData.AreaSpread(stepIndex))};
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
