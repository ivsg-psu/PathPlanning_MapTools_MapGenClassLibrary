% script_test_fcn_MapGen_loadTestMap
% tests fcn_MapGen_loadTestMap
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% As: fcn_BoundedAStar_loadTestMap
% 
% 2025_08_14 - K. Hayes, kxh1031@psu.edu
% - initial write of script
% 
% 2025_08_22 - K. Hayes
% - added test cases to check all maps
%
% As: fcn_MapGen_loadTestMap
% 
% 2025_10_31 by Sean Brennan, sbrennan@psu.edu
% - moved code into MapGen library and renamed it accordingly
% - cleaned up header docstrings to clearly name cases
% - changed map_idx to mapIndex
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Each plotting case keeps its figure in figHandle and checks that
%   % figure for axes, instead of checking gcf (template test script
%   % v1.2). In hidden runs gcf jumps to an older figure at random, which
%   % made cases 4-9 fail although the plot was right (B003)
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20010 (maps with a boundary, B011) and 20011 (maps
%   % loaded from another folder, B009)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20012 and 20013: the starts and finishes are in the
%   % map's own coordinates (B014)
% - Added TEST case 20014: the centers and radii agree with the corners
%   % (B018)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demos show the new form of the call, with FigNum=
% - Added TEST cases: the older form, both forms at once, and inputs that
%   % are not allowed
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST case 20018: the stored costs come with the maps (B040)

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.



%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: load a pre-generated polytope map (mapIndex = 9, Halton set)
figNum = 10001;
titleString = sprintf('DEMO case: load a pre-generated polytope map (mapIndex = 9, Halton set)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 9;
addBoundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, AddBoundary=addBoundary, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 51;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: Load mapIndex = 1, generic canyon map
figNum = 20001;
titleString = sprintf('TEST case:  Load mapIndex = 1, generic canyon map');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 1;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));


sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 43;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Load mapIndex = 2, the lower triangular flood plain
figNum = 20002;
titleString = sprintf('TEST case:  Load mapIndex = 2, the lower triangular flood plain');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 2;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 3;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Load mapIndex = 3, the mustafar mining rig map (the comb)
figNum = 20003;
titleString = sprintf('TEST case:  Load mapIndex = 3, the mustafar mining rig map (the comb)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 3;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));


sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 8;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Load mapIndex = 4, long river valleys
figNum = 20004;
titleString = sprintf('TEST case:  Load mapIndex = 4, long river valleys');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 4;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));


sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 4;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Load mapIndex = 5, bridge map, good for random edge deletion case
figNum = 20005;
titleString = sprintf('TEST case:  Load mapIndex = 5, bridge map, good for random edge deletion case');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 5;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));


sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 13;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Load mapIndex = 6, large map, good for dilation case, nearly fully tiled
figNum = 20006;
titleString = sprintf('TEST case:  Load mapIndex = 6, large map, good for dilation case, nearly fully tiled');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 6;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));


sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 30;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Load mapIndex = 7, generic polytope map
figNum = 20007;
titleString = sprintf('TEST case:  Load mapIndex = 7, generic polytope map');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 7;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));


sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 51;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Load mapIndex = 8, Josh's polytope map from 24 April 2024
figNum = 20008;
titleString = sprintf('TEST case:  Load mapIndex = 8, Josh''s polytope map from 24 April 2024');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 8;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));


sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 25;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: Load mapIndex = 9, Halton set
figNum = 20009;
titleString = sprintf('TEST case:  Load mapIndex = 9, Halton set');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

mapIndex = 9;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 51;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: maps 5 to 9 with a boundary (B011)
figNum = 20010;
titleString = sprintf('TEST case: maps 5 to 9 with a boundary');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for mapIndex = 5:9
    polytopesNoBoundary = fcn_MapGen_loadTestMap(mapIndex, (0), (-1));
    polytopes           = fcn_MapGen_loadTestMap(mapIndex, (1), (-1));

    % The boundary is one more polytope, put first
    assert(isequal(length(polytopesNoBoundary)+1,length(polytopes)));

    % The boundary goes around all the other polytopes
    boundaryVertices = polytopes(1).vertices;
    otherVertices    = vertcat(polytopes(2:end).vertices);
    assert(all(min(boundaryVertices)<=min(otherVertices)));
    assert(all(max(boundaryVertices)>=max(otherVertices)));
end

%% TEST case: stored maps load from another folder (B009)
figNum = 20011;
titleString = sprintf('TEST case: stored maps load from another folder');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

startFolder = cd(tempdir); % for automatic testing only: go to another folder
restoreFolder = onCleanup(@() cd(startFolder)); % and go back, even after an error
expectedNpolys = [43 3 8 4 13 30 51 25 51];
for mapIndex = 1:9
    polytopes = fcn_MapGen_loadTestMap(mapIndex, (0), (-1));
    assert(isequal(expectedNpolys(mapIndex),length(polytopes)));
end
clear restoreFolder


%% TEST case: starts and finishes are on or beside their map (B014)
figNum = 20012;
titleString = sprintf('TEST case: starts and finishes are on or beside their map');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for mapIndex = 1:9
    [polytopes, starts, finishes] = fcn_MapGen_loadTestMap(mapIndex, (0), (-1));
    allVertices = vertcat(polytopes.vertices);
    lowest  = min(allVertices,[],1);
    highest = max(allVertices,[],1);
    margin = 0.35*(highest-lowest); % some start or finish beside the obstacles (the farthest, in map 5, by 0.29)
    points = [starts; finishes];
    assert(isequal(size(starts),size(finishes)));
    assert(all(points>=lowest-margin & points<=highest+margin,'all'));

    % None is inside an obstacle
    for ith_poly = 1:length(polytopes)
        vertices = polytopes(ith_poly).vertices;
        assert(~any(inpolygon(points(:,1),points(:,2),vertices(:,1),vertices(:,2))));
    end
end

%% TEST case: the converted starts and finishes are the right places (B014)
figNum = 20013;
titleString = sprintf('TEST case: the converted starts and finishes are the right places');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Each is worked out here in another way, from longitude and latitude, with
% the earth taken as a ball near the map: good to about 0.1 km
mapOrigin = [-77.87615 40.765144]; % longitude and latitude of (0,0) in map 5
kmPerDegree = [cosd(40.85)*111.41 111.05]; % at this latitude
[~, starts, finishes] = fcn_MapGen_loadTestMap(5, (0), (-1));
assert(max(abs(starts(1,:)  -([-77.68 40.9]-mapOrigin).*kmPerDegree))<0.1);
assert(max(abs(finishes(1,:)-([-77.5 40.8]-mapOrigin).*kmPerDegree))<0.1);

% The second pair of map 5 was given in other coordinates, [1037 -4712] and
% [1037 -4725] km from the center of the earth. Going from map coordinates
% back to those must give the same numbers
for backAgain = [starts(2,:)' finishes(2,:)'; 1037 1037; -4712 -4725]
    longitudeLatitude = mapOrigin + backAgain(1:2)'./[cosd(40.765144)*111.41 111.05];
    earthRadius = 6378.137/sqrt(1-0.00669438*sind(longitudeLatitude(2))^2) + 0.3517;
    distanceFromAxis = earthRadius*cosd(longitudeLatitude(2));
    assert(max(abs(distanceFromAxis*[cosd(longitudeLatitude(1)) sind(longitudeLatitude(1))]-backAgain(3:4)'))<0.2);
end

%% TEST case: every center and largest radius agrees with the corners (B018)
figNum = 20014;
titleString = sprintf('TEST case: every center and largest radius agrees with the corners');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for mapIndex = 1:9
    polytopes = fcn_MapGen_loadTestMap(mapIndex, (0), (-1));
    for ith_poly = 1:length(polytopes)
        corners = polytopes(ith_poly).vertices(1:end-1,:);
        size1 = max(max(corners,[],1)-min(corners,[],1));

        % The center, by the areas of the triangles that each side makes with
        % the first corner
        toStart = corners - corners(1,:);
        toEnd = toStart([2:end 1],:);
        triangleAreas = (toStart(:,1).*toEnd(:,2)-toEnd(:,1).*toStart(:,2))/2;
        expectedCenter = corners(1,:) + sum(triangleAreas.*(toStart+toEnd)/3,1)/sum(triangleAreas);
        assert(max(abs(polytopes(ith_poly).mean-expectedCenter))<1e-4*size1);

        expectedRadius = max(sqrt(sum((corners-expectedCenter).^2,2)));
        assert(abs(polytopes(ith_poly).max_radius-expectedRadius)<1e-4*size1);
    end
end


%% TEST case: the older form, with the options by position, gives the same
figNum = 20015;
titleString = sprintf('TEST case: the older form, with the options by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear byName byNameFast byPosition byPositionFast
rng(1); % the same random numbers for each call
[byName{1:6}] = fcn_MapGen_loadTestMap(5, AddBoundary=1, FigNum=figNum);
assert(isgraphics(figHandle));
rng(1);
[byPosition{1:6}] = fcn_MapGen_loadTestMap(5, 1, figNum);
rng(1);
[byNameFast{1:6}] = fcn_MapGen_loadTestMap(5, AddBoundary=1, FigNum=-1);
rng(1);
[byPositionFast{1:6}] = fcn_MapGen_loadTestMap(5, 1, -1);
assert(isequaln(byPosition,byName));
assert(isequaln(byNameFast,byName));
assert(isequaln(byPositionFast,byName));

%% TEST case: the figure number given both ways is an error
figNum = 20016;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

bothWays = {figNum figNum; figNum -1; -1 figNum; -1 -1}; % by position, by name
for ith_case = 1:size(bothWays,1)
    errorID = '';
    try
        fcn_MapGen_loadTestMap(5, 1, bothWays{ith_case,1}, FigNum=bothWays{ith_case,2});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:loadTestMap:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% The same for the boundary
errorID = '';
try
    fcn_MapGen_loadTestMap(5, 1, AddBoundary=1);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:loadTestMap:bothForms'));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% TEST case: inputs that are not allowed are errors
figNum = 20017;
titleString = sprintf('TEST case: inputs that are not allowed are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for badIndex = {'5', "5", {5}, true}
    errorID = '';
    try
        fcn_MapGen_loadTestMap(badIndex{1});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:loadTestMap:badMapIndex'), 'error ID "%s"', errorID);
end


%% TEST case: maps 1 to 6 and 8 come with their stored costs (B040)
figNum = 20018;
titleString = sprintf('TEST case: maps 1 to 6 and 8 come with their stored costs (B040)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

dataFolder = fullfile(fileparts(fileparts(which('fcn_MapGen_loadTestMap'))),'Data');
storedMaps = {2 'flood_plain_1'; 3 'flood_plain_2'; 4 'flood_plain_3'; 5 'flood_plain_4'; 6 'flood_plain_5'; 8 'april_24_example_josh'};
for ith_map = 1:size(storedMaps,1)
    stored = load(fullfile(dataFolder,['DATA_fcn_MapGen_loadTestMap_' storedMaps{ith_map,2} '.mat']));
    if isfield(stored,storedMaps{ith_map,2})
        stored = stored.(storedMaps{ith_map,2});
    else
        stored = stored.polytopes;
    end
    polytopes = fcn_MapGen_loadTestMap(storedMaps{ith_map,1});
    assert(isequal([polytopes.cost],[stored.cost]));
    if isfield(stored,'parent_poly_id')
        assert(isequal([polytopes.parent_poly_id],[stored.parent_poly_id]));
    end
end

% Map 1 is put together from three files
polytopes = fcn_MapGen_loadTestMap(1);
again = fcn_MapGen_loadTestMap(1);
assert(isequal([polytopes.cost],[again.cost]));

% A boundary comes first, with one cost of its own; the others keep theirs
for mapIndex = 5:6
    withBoundary = fcn_MapGen_loadTestMap(mapIndex, AddBoundary=1);
    without = fcn_MapGen_loadTestMap(mapIndex);
    assert(isscalar(withBoundary(1).cost));
    assert(isequal([withBoundary(2:end).cost],[without.cost]));
end

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

mapIndex = 9;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = ...
    fcn_MapGen_loadTestMap(mapIndex, (add_boundary), ([]));

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 51;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

mapIndex = 9;
add_boundary = 0;

[polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = ...
    fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (-1));

% Check variable types
assert(isnumeric(starts));
assert(isstruct(polytopes));
assert(isnumeric(finishes));
assert(isnumeric(resolution_scale));
assert(isnumeric(length_cost_weights));
assert(isnumeric(navigated_portions));

% Check variable sizes
Npoly = 51;
assert(isequal(Npoly,length(polytopes))); 

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

mapIndex = 9;
add_boundary = 0;

Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = ...
        fcn_MapGen_loadTestMap(mapIndex, (add_boundary), ([]));

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [polytopes, starts, finishes, resolution_scale, length_cost_weights, navigated_portions] = ...
        fcn_MapGen_loadTestMap(mapIndex, (add_boundary), (-1));

end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG 

%% Fail conditions
if 1==0
    %
        %% Fails because start_definition is not correct type
        
end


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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§