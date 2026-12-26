% script_test_fcn_MapGen_polytopeShrinkEvenly
% Tests: fcn_MapGen_polytopeShrinkEvenly
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2025_07_29 by Sean Brennan, sbrennan@psu.edu
% - first write of script 
%    % * using fcn_MapGen_polytopeGenerateOneRandomPoly as starter
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The cases show the new form of the call, with FigNum=
% - Added DEMO case 10004: a polytope that splits, SkeletonMethod='nonconvex'
% - Added TEST cases 20006 to 20015: the older form, both forms at once, both
%   % skeleton methods and their skeletons, and refused inputs
% - Checks each case's own figure, not the current one
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20016 to 20023: extra, repeated and clockwise corners
%   % (B038), shapes that shrink to a line (B042), right angles in turned
%   % shapes, small, large and far shapes, almost regular shapes, and the
%   % cost (B040)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST case 20024: almost symmetric shapes with inward corners (B055)
% - In DEMO case 10003, cut deep enough for every polytope it can pick. It
%   % failed for 7 of the 100, the ones that are almost round (B057)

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

%% DEMO case: basic demo of fcn_MapGen_polytopeShrinkEvenly
figNum = 10001;
titleString = sprintf('DEMO case: basic demo of fcn_MapGen_polytopeShrinkEvenly');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 0.02;

% Call the function
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(shrunkPolytope.area<unshrunkPolytope.area); 
assert(all(shrunkPolytope.max_radius<unshrunkPolytope.max_radius)); 
assert(all(shrunkPolytope.mean_radius<unshrunkPolytope.mean_radius)); 

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% DEMO case: repeated cutting
figNum = 10002;
titleString = sprintf('DEMO case: repeated cutting');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [0 0; 0.4 0.1; 1 1; 0 1; 0 0]*5;
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

step =  0.1;
for edgeCut = step:step:1

    % Call the function
    [shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
        fcn_MapGen_polytopeShrinkEvenly(...
        unshrunkPolytope,...
        edgeCut,...
        FigNum=figNum);
    legend('off');
end

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(shrunkPolytope.area<unshrunkPolytope.area); 
assert(all(shrunkPolytope.max_radius<unshrunkPolytope.max_radius)); 
assert(all(shrunkPolytope.mean_radius<unshrunkPolytope.mean_radius)); 

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% DEMO case: repeated cutting of random poly
figNum = 10003;
titleString = sprintf('DEMO case: repeated cutting of random poly');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set up polytopes
seedGeneratorNames = 'haltonset';
seedGeneratorRanges = [1 100];
AABBs = [0 0 1 1];
mapStretchs = [1 1];
[polytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
    seedGeneratorNames,...  % string or cellArrayOf_strings with the name of the seed generator to use
    seedGeneratorRanges,... % vector or cellArrayOf_vectors with the range of points from generator to use
    (AABBs),...             % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
    (mapStretchs),...       % vector or cellArrayOf_vectors to specify how to stretch X and Y axis for each set
    (-1));


bounding_box = [0,0, 1,1];
trim_polytopes = fcn_MapGen_polytopesDeleteByAABB(polytopes,bounding_box);

% Pick a random polytope
Npolys = length(trim_polytopes);
rand_poly = 1+floor(rand*Npolys);
unshrunkPolytope = trim_polytopes(rand_poly);

% Cut until nothing is left, which is so for every polytope once the cut is as
% large as its max_radius
edge_cut_step = 0.002;
for edgeCut = edge_cut_step:edge_cut_step:(unshrunkPolytope.max_radius+edge_cut_step)

    % Call the function
    [shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
        fcn_MapGen_polytopeShrinkEvenly(...
        unshrunkPolytope,...
        edgeCut,...
        FigNum=figNum);
    legend('off')

end

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(all(isnan(shrunkPolytope.vertices),'all')); 

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% DEMO case: a polytope that splits in two
figNum = 10004;
titleString = sprintf('DEMO case: a polytope that splits in two');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two blocks, 2 by 2, joined by a bar that is 0.4 wide. The 1 says that
% inward corners are allowed
unshrunkPolytope = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytope.vertices = [0 0; 2 0; 2 0.8; 3 0.8; 3 0; 5 0; 5 2; 3 2; 3 1.2; 2 1.2; 2 2; 0 2; 0 0];
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytope, 1, -1);

% How far to pull each edge in: more than half the width of the bar
edgeCut = 0.3;

% The call, exactly as you would type it:
%   unshrunkPolytope - the polytope to shrink, made above
%   edgeCut          - the distance to cut in from every edge
%   SkeletonMethod   - 'nonconvex' allows inward corners; the result can
%                      be several polytopes, or none
%   FigNum           - the figure to plot into (omit it for no plot)
pieces = fcn_MapGen_polytopeShrinkEvenly(unshrunkPolytope, edgeCut, SkeletonMethod='nonconvex', FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results. Each block is left as a
% square of 2 - 2*0.3 = 1.4 on a side, with its center where it was
assert(isequal(size(pieces),[1 2]));
assert(all(abs([pieces.area]-1.4^2)<1e-9));
centers = sortrows(vertcat(pieces.mean));
assert(max(abs(centers-[1 1; 4 1]),[],'all')<1e-9);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','line')));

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

%% TEST case: vertical wall polytope
figNum = 20001;
titleString = sprintf('TEST case: vertical wall polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [
    0 0; 2 0; 1 2; 0 1; 0 0]*5;
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 0.1;

% Call the function
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(shrunkPolytope.area<unshrunkPolytope.area); 
assert(all(shrunkPolytope.max_radius<unshrunkPolytope.max_radius)); 
assert(all(shrunkPolytope.mean_radius<unshrunkPolytope.mean_radius)); 
% extract new vertices
new_vertices = shrunkPolytope.vertices;
% assert that new vertices are within 5% error of having the same x
% position
error_tolerance = 1E-6;
vertical_error = abs(new_vertices(1,1)-new_vertices(4,1))/new_vertices(4,1);
% note this error is currently about 33% as of the commit this line was
% added
assert(vertical_error <= error_tolerance,['Wall should be vertical but x positions of start and end point',...
    ' were %d and %d yielding a vertical error of %d. Error tolerance was %d.\n'],...
    new_vertices(1,1),new_vertices(4,1),vertical_error,error_tolerance);

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% TEST case: make sure not to create concave polytope
figNum = 20002;
titleString = sprintf('TEST case: make sure not to create concave polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 3.6;

% Call the function
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(shrunkPolytope.area<unshrunkPolytope.area); 
assert(all(shrunkPolytope.max_radius<unshrunkPolytope.max_radius)); 
assert(all(shrunkPolytope.mean_radius<unshrunkPolytope.mean_radius)); 

% assert that the polytope is convex to start
[angles, ~, ~] = fcn_MapGen_polytopeFindVertexAngles(unshrunkPolytope.vertices);
interior_angles = 180-angles*180/pi;
assert(~any(interior_angles>180));

% assert that the polytope is convex after shrinking
new_vertices = shrunkPolytope.vertices;
[new_angles, ~, ~] = fcn_MapGen_polytopeFindVertexAngles(new_vertices);
new_interior_angles = 180-new_angles*180/pi;
assert(~any(new_interior_angles>180),['All interior angles must be < 180 ',...
    'polytope to be convex']);

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% TEST case: NaN produced if overcut
figNum = 20003;
titleString = sprintf('TEST case: NaN produced if overcut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 4;

% Call the function
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(all(isnan(shrunkPolytope.vertices),'all')); 

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% TEST case: a square
figNum = 20004;
titleString = sprintf('TEST case: a square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;

unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 1;

% Call the function
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(shrunkPolytope.area<unshrunkPolytope.area); 
assert(all(shrunkPolytope.max_radius<unshrunkPolytope.max_radius)); 
assert(all(shrunkPolytope.mean_radius<unshrunkPolytope.mean_radius)); 

% assert that the polytope is convex to start
[angles, ~, ~] = fcn_MapGen_polytopeFindVertexAngles(unshrunkPolytope.vertices);
interior_angles = 180-angles*180/pi;
assert(~any(interior_angles>180));

% assert that the polytope is convex after shrinking
new_vertices = shrunkPolytope.vertices;
[new_angles, ~, ~] = fcn_MapGen_polytopeFindVertexAngles(new_vertices);
new_interior_angles = 180-new_angles*180/pi;
assert(~any(new_interior_angles>180),['All interior angles must be < 180 ',...
    'polytope to be convex']);

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% TEST case: a triangle
figNum = 20005;
titleString = sprintf('TEST case: a triangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [0 0; 1 1; 0 1; 0 0]*5;

unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 1;

% Call the function
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(shrunkPolytope.area<unshrunkPolytope.area); 
assert(all(shrunkPolytope.max_radius<unshrunkPolytope.max_radius)); 
assert(all(shrunkPolytope.mean_radius<unshrunkPolytope.mean_radius)); 

% assert that the polytope is convex to start
[angles, ~, ~] = fcn_MapGen_polytopeFindVertexAngles(unshrunkPolytope.vertices);
interior_angles = 180-angles*180/pi;
assert(~any(interior_angles>180));

% assert that the polytope is convex after shrinking
new_vertices = shrunkPolytope.vertices;
[new_angles, ~, ~] = fcn_MapGen_polytopeFindVertexAngles(new_vertices);
new_interior_angles = 180-new_angles*180/pi;
assert(~any(new_interior_angles>180),['All interior angles must be < 180 ',...
    'polytope to be convex']);

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','line')));

%% TEST case: the older forms, with the options by position, give the same
figNum = 20006;
titleString = sprintf('TEST case: the older forms, with the options by position, give the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytope = fcn_INTERNAL_makePolytope([0 0; 2 0; 1 2; 0 1; 0 0]*5);
edgeCut = 2;
[expected, v, d, c] = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut);
expected = rmfield(expected,'cost'); % a new random number at each call

byPosition = {
    {[]}; {-1}; {figNum};              % figure number 3rd
    {v, d, c};                         % skeleton, no figure number
    {v, d, c, []}; {v, d, c, -1}; {v, d, c, figNum}; % figure number 6th
    {[], [], [], -1}};                 % no skeleton, figure number 6th
for ith_case = 1:numel(byPosition)
    clf(figHandle);
    [result, v2, d2, c2] = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, byPosition{ith_case}{:});
    assert(isequal(rmfield(result,'cost'),expected), 'case %.0f', ith_case);
    assert(isequal({v2,d2,c2},{v,d,c}), 'case %.0f', ith_case);
    flagShouldPlot = isequal(byPosition{ith_case}{end},figNum);
    assert(flagShouldPlot==~isempty(findobj(figHandle,'Type','line')), 'case %.0f', ith_case);
end

% The skeleton by name
result = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, PrecalcVertices=v, PrecalcProjectionVectors=d, PrecalcCutDistance=c, FigNum=-1);
assert(isequal(rmfield(result,'cost'),expected));

%% TEST case: an option given both ways is an error
figNum = 20007;
titleString = sprintf('TEST case: an option given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytope = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
[~, v, d, c] = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1);
bothWays = {
    {-1, 'FigNum', -1};
    {v, d, c, -1, 'FigNum', -1};
    {v, d, c, 'PrecalcVertices', v};
    {v, d, c, 'PrecalcProjectionVectors', d};
    {v, d, c, 'PrecalcCutDistance', c}};
for ith_case = 1:numel(bothWays)
    errorID = fcn_INTERNAL_errorOf(polytope, 0.1, bothWays{ith_case}{:});
    assert(strcmp(errorID,'MapGen:polytopeShrinkEvenly:bothForms'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% An empty one counts as not given
fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, [], FigNum=-1);

%% TEST case: both methods give the same shape for a convex polytope
figNum = 20008;
titleString = sprintf('TEST case: both methods give the same shape for a convex polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytope = fcn_INTERNAL_makePolytope([0 0; 2 0; 3 1; 2.5 2; 1 2.2; -0.5 1; 0 0]);
for edgeCut = [0 0.1 0.5 0.9]
    convexResult    = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, SkeletonMethod='convex', FigNum=-1);
    nonconvexResult = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, SkeletonMethod='nonconvex', FigNum=-1);
    assert(isscalar(nonconvexResult));
    assert(isequal(sort(fieldnames(convexResult)),sort(fieldnames(nonconvexResult))));
    assert(abs(convexResult.area-nonconvexResult.area)<1e-9);
    assert(max(abs(convexResult.mean-nonconvexResult.mean))<1e-9);

    % MATLAB's own function agrees, within its rounding: about 1e-6 of the
    % original area
    expectedArea = area(polybuffer(polyshape(polytope.vertices(1:end-1,:)),-edgeCut,'JointType','miter'));
    assert(abs(nonconvexResult.area-expectedArea)<2e-6*polytope.area);
end

%% TEST case: an inward corner, a repeated and an extra corner, with nonconvex
figNum = 20009;
titleString = sprintf('TEST case: an inward corner, a repeated and an extra corner, with nonconvex');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% An L of three unit squares, and a cut of 0.1. Both arms are 1 wide. By
% hand: a 1.8 by 1.8 square, less a 1 by 1 square
template = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
corners = {
    [0 0; 2 0; 2 1; 1 1; 1 2; 0 2; 0 0], 1.8^2-1;  % an inward corner
    [0 0; 1 0; 1 0; 1 1; 0 1; 0 0],      0.8^2;    % a repeated corner
    [0 0; 0.5 0; 1 0; 1 1; 0 1; 0 0],    0.8^2};   % an extra corner on a side
for ith_case = 1:size(corners,1)
    polytope = template;
    polytope.vertices = corners{ith_case,1};
    result = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, SkeletonMethod='nonconvex', FigNum=-1);
    assert(isscalar(result), 'case %.0f', ith_case);
    assert(abs(result.area-corners{ith_case,2})<1e-9, 'case %.0f: area %.6f', ith_case, result.area);
end

%% TEST case: a polytope that vanishes
figNum = 20010;
titleString = sprintf('TEST case: a polytope that vanishes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The nonconvex method gives an empty result, with the usual fields, and can
% plot it. The convex method gives one polytope of NaN corners
unitSquare = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
result = fcn_MapGen_polytopeShrinkEvenly(unitSquare, 0.6, SkeletonMethod='nonconvex', FigNum=figNum);
assert(isempty(result) && isstruct(result));
assert(isequal(size(result),[1 0]));
assert(isequal(sort(fieldnames(result)),sort(fieldnames(unitSquare))));

result = fcn_MapGen_polytopeShrinkEvenly(unitSquare, 0.6, FigNum=-1);
assert(isscalar(result));
assert(all(isnan(result.vertices),'all'));

%% TEST case: a cut that ends just as corners meet gives real corners
figNum = 20011;
titleString = sprintf('TEST case: a cut that ends just as corners meet gives real corners');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% At each depth of the skeleton, corners meet. Repeated corners in the
% result would make all its corners NaN
polytope = fcn_INTERNAL_makePolytope([0 0; 2 0; 3 1; 2.5 2; 1 2.2; -0.5 1; 0 0]);
[~, ~, ~, depths] = fcn_MapGen_polytopeShrinkEvenly(polytope, 0, SkeletonMethod='nonconvex', FigNum=-1);
shape = polyshape(polytope.vertices(1:end-1,:));
for edgeCut = [depths(2:end-1)' depths(2:end-1)'-1e-12 depths(2:end-1)'+1e-12]
    result = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, SkeletonMethod='nonconvex', FigNum=-1);
    assert(isscalar(result));
    assert(all(isfinite(result.vertices),'all'));
    assert(all(result.distances>1e-9));
    % polybuffer rounds, by about 1e-6 of the original area
    assert(abs(result.area-area(polybuffer(shape,-edgeCut,'JointType','miter')))<2e-6*polytope.area);
end

%% TEST case: the skeleton of each method can be given back in
figNum = 20012;
titleString = sprintf('TEST case: the skeleton of each method can be given back in');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytope = fcn_INTERNAL_makePolytope([0 0; 2 0; 1 2; 0 1; 0 0]*5);
for thisMethod = {'convex','nonconvex'}
    [~, v, d, c] = fcn_MapGen_polytopeShrinkEvenly(polytope, 0, SkeletonMethod=thisMethod{1}, FigNum=-1);
    if strcmp(thisMethod{1},'convex')
        assert(iscell(v) && iscell(d) && isnumeric(c));
    else
        assert(isstruct(v) && isempty(d) && isnumeric(c));
    end
    for edgeCut = [0.1 2 3.5]
        expected = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, SkeletonMethod=thisMethod{1}, FigNum=-1);
        byName = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, SkeletonMethod=thisMethod{1}, ...
            PrecalcVertices=v, PrecalcProjectionVectors=d, PrecalcCutDistance=c, FigNum=-1);
        [byPosition, v2, d2, c2] = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, v, d, c, -1, SkeletonMethod=thisMethod{1});
        assert(isequaln(rmfield(byName,'cost'),rmfield(expected,'cost')));
        assert(isequaln(rmfield(byPosition,'cost'),rmfield(expected,'cost')));
        assert(isequaln({v2,d2,c2},{v,d,c}));
    end
end

%% TEST case: a skeleton of the other method, or a part of one, is an error
figNum = 20013;
titleString = sprintf('TEST case: a skeleton of the other method, or a part of one, is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytope = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
[~, v, d, c]    = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, FigNum=-1);
[~, vn, dn, cn] = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, SkeletonMethod='nonconvex', FigNum=-1);
badSkeletons = {
    {vn, dn, cn, -1},                                 'wrongSkeleton';
    {v, d, c, -1, 'SkeletonMethod','nonconvex'},      'wrongSkeleton';
    {5, d, c, -1},                                    'badSkeleton';  % not a skeleton
    {'PrecalcVertices',v},                            'badSkeleton';  % the rest is missing
    {'PrecalcVertices',vn,'SkeletonMethod','nonconvex'}, 'badSkeleton';
    {'PrecalcCutDistance',c},                         'badSkeleton';  % the vertices are missing
    {v, d},                                           'badNumberOfInputs'};
for ith_case = 1:size(badSkeletons,1)
    errorID = fcn_INTERNAL_errorOf(polytope, 0.1, badSkeletons{ith_case,1}{:});
    assert(strcmp(errorID,['MapGen:polytopeShrinkEvenly:' badSkeletons{ith_case,2}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end

%% TEST case: a hole is never lost silently
figNum = 20014;
titleString = sprintf('TEST case: a hole is never lost silently');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A 10 by 5 rectangle with a hole from 4 to 6 in x and 1 to 4 in y. The hole
% runs clockwise
polytope = fcn_INTERNAL_makePolytope([0 0; 10 0; 10 5; 0 5; 0 0]);
polytope.holes = {[4 1; 4 4; 6 4; 6 1; 4 1]};

% After a small cut the hole is still there: an error
errorID = fcn_INTERNAL_errorOf(polytope, 0.2, 'SkeletonMethod','nonconvex');
assert(strcmp(errorID,'MapGen:polytopeShrinkEvenly:pieceHasHoles'), 'error ID "%s"', errorID);

% After 0.5 it has reached both long sides. By hand, at 0.6 two rectangles
% are left, from 0.6 to 3.4 and from 6.6 to 9.4 in x, and 0.6 to 4.4 in y
result = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.6, SkeletonMethod='nonconvex', FigNum=-1);
assert(numel(result)==2);
assert(all(abs([result.area]-2.8*3.8)<1e-9));
assert(isempty(result(1).holes) && isempty(result(2).holes));

%% TEST case: inputs that are not allowed, and fields that are kept
figNum = 20015;
titleString = sprintf('TEST case: inputs that are not allowed, and fields that are kept');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytope = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
badInputs = {
    5,                        0.1,       {}, 'badPolytopes';
    rmfield(polytope,'area'), 0.1,       {}, 'badPolytopes';
    [polytope polytope],      0.1,       {}, 'badUnshrunkPolytope';
    polytope([]),             0.1,       {}, 'badUnshrunkPolytope';
    [polytope polytope],      0.1,       {-1}, 'badUnshrunkPolytope'; % also in fast mode
    polytope,                 -0.1,      {}, 'badEdgeCut';
    polytope,                 NaN,       {}, 'badEdgeCut';
    polytope,                 [0.1 0.2], {}, 'badEdgeCut';
    polytope,                 [],        {}, 'badEdgeCut';
    polytope,                 'a',       {}, 'badEdgeCut';
    polytope,                 true,      {}, 'badEdgeCut';
    polytope,                 0.1,       {'SkeletonMethod','other'}, 'badSkeletonMethod';
    polytope,                 0.1,       {'SkeletonMethod',2}, 'badSkeletonMethod'};
for ith_case = 1:size(badInputs,1)
    errorID = fcn_INTERNAL_errorOf(badInputs{ith_case,1}, badInputs{ith_case,2}, badInputs{ith_case,3}{:});
    assert(strcmp(errorID,['MapGen:polytopeShrinkEvenly:' badInputs{ith_case,4}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end

% A field that MapGen does not know is kept, by both methods
polytope.myOwnField = 'kept';
for thisMethod = {'convex','nonconvex'}
    result = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, SkeletonMethod=thisMethod{1}, FigNum=-1);
    assert(strcmp(result.myOwnField,'kept'));
end

%% TEST case: extra, repeated and clockwise corners give the same as without
figNum = 20016;
titleString = sprintf('TEST case: extra, repeated and clockwise corners give the same as without');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% All of these are the unit square. A cut of 0.1 leaves a square of 0.8 by
% 0.8, with 4 corners (B038)
template = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
outlines = {
    [0 0; 0.5 0; 1 0; 1 1; 0 1; 0 0];              % an extra corner on a side
    [0.5 0; 1 0; 1 1; 0 1; 0 0; 0.5 0];            % the first corner is extra
    [0 0; 0.3 0; 0.6 0; 1 0; 1 1; 0 1; 0 0];       % two on one side
    [0 0; 1 0; 1 0; 1 1; 0 1; 0 0];                % a repeated corner
    [0 0; 0 0; 1 0; 1 1; 0 1; 0 0];                % the first is repeated
    [0 0; 0 1; 1 1; 1 0; 0 0];                     % clockwise
    [0 0; 0 1; 1 1; 1 0; 1 0; 0.5 0; 0 0];         % all of these
    [0 0; 1 0; 1 1; 0 1]};                         % not closed
for thisMethod = {'convex','nonconvex'}
    for ith_case = 1:numel(outlines)
        polytope = template;
        polytope.vertices = outlines{ith_case};
        result = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, SkeletonMethod=thisMethod{1}, FigNum=-1);
        assert(isscalar(result), '%s, case %.0f', thisMethod{1}, ith_case);
        assert(numel(result.xv)==4, '%s, case %.0f: %.0f corners', thisMethod{1}, ith_case, numel(result.xv));
        assert(abs(result.area-0.64)<1e-12, '%s, case %.0f: area %.6f', thisMethod{1}, ith_case, result.area);
        assert(max(abs(sortrows(round([result.xv' result.yv'],9))-[0.1 0.1; 0.1 0.9; 0.9 0.1; 0.9 0.9]),[],'all')<1e-12);
    end
end

%% TEST case: a shape that is not convex gives an error that says what to do
figNum = 20017;
titleString = sprintf('TEST case: a shape that is not convex gives an error that says what to do');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

template = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
starAngles = (90 + (0:5)'*144)*pi/180; % a five-pointed star, drawn in one line
notConvex = {
    [0 0; 2 0; 2 1; 1 1; 1 2; 0 2; 0 0];   % an inward corner
    [cos(starAngles) sin(starAngles)];     % turns left at every corner, but crosses itself
    [0 0; 1 1; 1 0; 0 1; 0 0]};            % a bow tie
for ith_case = 1:numel(notConvex)
    polytope = template;
    polytope.vertices = notConvex{ith_case};
    for thisFigNum = {[], -1}
        errorID = ''; errorMessage = '';
        try
            fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, thisFigNum{1});
        catch ME
            errorID = ME.identifier; errorMessage = ME.message;
        end
        assert(strcmp(errorID,'MapGen:polytopeShrinkEvenly:notConvex'), 'case %.0f: error ID "%s"', ith_case, errorID);
        assert(contains(errorMessage,'SkeletonMethod=''nonconvex'''));
    end
end

%% TEST case: a shape that shrinks to a line is gone at that depth
figNum = 20018;
titleString = sprintf('TEST case: a shape that shrinks to a line is gone at that depth');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A 2 by 1 rectangle, and one with a pointed end: both are flat at 0.5 (B042)
rectangle = fcn_INTERNAL_makePolytope([0 0; 2 0; 2 1; 0 1; 0 0]);
pointed   = fcn_INTERNAL_makePolytope([0 0; 4 0; 4.5 0.5; 4 1; 0 1; 0 0]);
for thisMethod = {'convex','nonconvex'}
    for polytope = [rectangle pointed]
        [~, ~, ~, depths] = fcn_MapGen_polytopeShrinkEvenly(polytope, 0, SkeletonMethod=thisMethod{1}, FigNum=-1);
        assert(abs(depths(end)-0.5)<1e-12, '%s: last depth %.6f', thisMethod{1}, depths(end));
        for edgeCut = [0.5 0.6 0.9 3]
            result = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, SkeletonMethod=thisMethod{1}, FigNum=-1);
            if strcmp(thisMethod{1},'convex')
                assert(isscalar(result) && all(isnan(result.vertices),'all') && result.area==0, 'cut %.2f', edgeCut);
            else
                assert(isempty(result), 'cut %.2f', edgeCut);
            end
        end
    end
    % Just before: by hand, 2-0.98 by 1-0.98
    result = fcn_MapGen_polytopeShrinkEvenly(rectangle, 0.49, SkeletonMethod=thisMethod{1}, FigNum=-1);
    assert(abs(result.area-1.02*0.02)<1e-12);
end

%% TEST case: right angles in turned shapes
figNum = 20019;
titleString = sprintf('TEST case: right angles in turned shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The sine of a right angle can be rounded to a little more than 1. That
% stopped the function for about 1 in 10 of these. By hand, a cut of 0.2
% leaves 1.6 by 0.6 of a 2 by 1 rectangle, and 0.6^2 of a square
for theta = linspace(0,2*pi,101)
    rotation = [cos(theta) sin(theta); -sin(theta) cos(theta)];
    rectangle = fcn_INTERNAL_makePolytope([0 0; 2 0; 2 1; 0 1; 0 0]*rotation);
    square    = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]*rotation);
    for thisMethod = {'convex','nonconvex'}
        result = fcn_MapGen_polytopeShrinkEvenly(rectangle, 0.2, SkeletonMethod=thisMethod{1}, FigNum=-1);
        assert(isreal(result.vertices) && abs(result.area-0.96)<1e-12, 'angle %.4f: area %.6f', theta, result.area);
        result = fcn_MapGen_polytopeShrinkEvenly(square, 0.2, SkeletonMethod=thisMethod{1}, FigNum=-1);
        assert(isreal(result.vertices) && abs(result.area-0.36)<1e-12, 'angle %.4f: area %.6f', theta, result.area);
    end
end

%% TEST case: very small, very large and far away shapes
figNum = 20020;
titleString = sprintf('TEST case: very small, very large and far away shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same shapes at every size and place: the part of the area that is left
% must be the same, to what the rounding of the coordinates allows. The
% reference is at size 1, checked with polybuffer
template = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
hexagonAngles = (0:6)'*pi/3;
hexagon = [cos(hexagonAngles) sin(hexagonAngles)]; hexagon(end,:) = hexagon(1,:);
shapes = {
    [0 0; 3 0; 4 2; 2 3; 0 2.5; 0 0]/4,         {'convex','nonconvex'};
    hexagon,                                    {'convex','nonconvex'};
    [0 0; 2 0; 2 1; 1 1; 1 2; 0 2; 0 0]/2,      {'nonconvex'}};
sizeAndPlace = [1e-9 0; 1e-6 0; 1e-4 0; 1e3 0; 1e6 0; 1e7 0; 1 1e3; 1 5e6; 100 5e6]; % size, distance from the origin
for ith_shape = 1:size(shapes,1)
    for thisMethod = shapes{ith_shape,2}
        polytope = template; polytope.vertices = shapes{ith_shape,1};
        atSizeOne = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, SkeletonMethod=thisMethod{1}, FigNum=-1);
        expectedArea = area(polybuffer(polyshape(polytope.vertices(1:end-1,:)),-0.1,'JointType','miter'));
        assert(abs(atSizeOne.area-expectedArea)<1e-6);
        for ith_case = 1:size(sizeAndPlace,1)
            thisSize = sizeAndPlace(ith_case,1); place = sizeAndPlace(ith_case,2)*[1 0.8];
            polytope.vertices = shapes{ith_shape,1}*thisSize + place;
            result = fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1*thisSize, SkeletonMethod=thisMethod{1}, FigNum=-1);
            roundoff = 1e-9 + 100*eps(max(abs(polytope.vertices),[],'all'))/thisSize;
            assert(isscalar(result) && abs(result.area/thisSize^2-atSizeOne.area)<roundoff, ...
                'shape %.0f, %s, case %.0f: area %g, expected %g', ith_shape, thisMethod{1}, ith_case, result.area/thisSize^2, atSizeOne.area);
        end
    end
end

%% TEST case: almost regular shapes
figNum = 20021;
titleString = sprintf('TEST case: almost regular shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The sides of a regular polygon all vanish at one depth; here, at almost the
% same one. The nonconvex method ran forever for these. The cut is half of
% the depth at which nothing is left, so a quarter of the area is left
template = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
for Ncorners = [5 6 12]
    theta = (0:Ncorners-1)'*2*pi/Ncorners + 0.3;
    for Ndigits = [4 5 7 9]
        corners = round([cos(theta) sin(theta)],Ndigits);
        polytope = template; polytope.vertices = [corners; corners(1,:)];
        fullArea = polyarea(corners(:,1),corners(:,2));
        for thisMethod = {'convex','nonconvex'}
            result = fcn_MapGen_polytopeShrinkEvenly(polytope, cos(pi/Ncorners)/2, SkeletonMethod=thisMethod{1}, FigNum=-1);
            assert(isscalar(result) && abs(result.area-fullArea/4)<10*10^-Ndigits, ...
                '%.0f corners, %.0f digits, %s: area %g', Ncorners, Ndigits, thisMethod{1}, result.area);
        end
    end
end

%% TEST case: the cost and the parent are kept, and no random numbers are used
figNum = 20022;
titleString = sprintf('TEST case: the cost and the parent are kept, and no random numbers are used');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A square, and a bar that splits in two at a cut of 0.3 (B040)
polytope = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
polytope.cost = 0.123;
polytope.parent_poly_id = 7;
bar = polytope;
bar.vertices = [0 0; 2 0; 2 0.8; 3 0.8; 3 0; 5 0; 5 2; 3 2; 3 1.2; 2 1.2; 2 2; 0 2; 0 0];

rng(1); expectedNext = rand;
rng(1);
results = [fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1) ...
    fcn_MapGen_polytopeShrinkEvenly(polytope, 0.6) ... % nothing is left
    fcn_MapGen_polytopeShrinkEvenly(polytope, 0.1, SkeletonMethod='nonconvex') ...
    fcn_MapGen_polytopeShrinkEvenly(bar, 0.3, SkeletonMethod='nonconvex') ...
    fcn_MapGen_polytopeShrinkEvenly(polytope, 0.6, SkeletonMethod='nonconvex')]; % none
assert(rand==expectedNext); % the random numbers go on where they were
assert(numel(results)==5);
assert(isequal([results.cost],0.123*ones(1,5)));
assert(isequal([results.parent_poly_id],7*ones(1,5)));

% A polytope without a cost gets a random one, from 0 to 1
result = fcn_MapGen_polytopeShrinkEvenly(rmfield(polytope,'cost'), 0.1);
assert(isscalar(result.cost) && result.cost>=0 && result.cost<=1);

%% TEST case: the class of the cut does not change the result
figNum = 20023;
titleString = sprintf('TEST case: the class of the cut does not change the result');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

polytope = fcn_INTERNAL_makePolytope([0 0; 5 0; 5 5.5; 0 5.5; 0 0]);
expected = fcn_MapGen_polytopeShrinkEvenly(polytope, 1, FigNum=-1);
for thisClass = {'int8','uint16','single'}
    result = fcn_MapGen_polytopeShrinkEvenly(polytope, cast(1,thisClass{1}), FigNum=-1);
    assert(isa(result.vertices,'double') && isequal(result.vertices,expected.vertices), 'class %s', thisClass{1});
end
errorID = fcn_INTERNAL_errorOf(polytope, 0.1+1i);
assert(strcmp(errorID,'MapGen:polytopeShrinkEvenly:badEdgeCut'));

%% TEST case: almost symmetric shapes with inward corners
figNum = 20024;
titleString = sprintf('TEST case: almost symmetric shapes with inward corners');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The nonconvex method ran forever for some of these (B055). If this case does
% not end, VertexSkeleton is older than release VSkel_2026_12_26. The first
% shape is a turned L; the others are stars whose corners are off by about
% 1e-11, for some of which the library needs the second try
polytope = fcn_INTERNAL_makePolytope([0 0; 1 0; 1 1; 0 1; 0 0]);
shapes = {[0 0; 1.960133 0.397339; 1.761464 1.377405; 0.781397 1.178736; 0.582728 2.158802; -0.397339 1.960133]};
theta = (0:9)'*pi/5;
star = [cos(theta) sin(theta)].*(1+mod((0:9)',2))/4;
for ith_star = 1:40
    offsets = 1e-11*[sin(ith_star*(1:10)') cos(ith_star*(1:10)'.^2)];
    turn = [cos(ith_star) sin(ith_star); -sin(ith_star) cos(ith_star)];
    shapes{end+1} = star*turn + offsets; %#ok<SAGROW>
end
Nstopped = 0; % how often the library itself stops
for ith_shape = 1:numel(shapes)
    corners = shapes{ith_shape};
    polytope.vertices = corners([1:end 1],:);
    [~, ~, ~, depths] = fcn_MapGen_polytopeShrinkEvenly(polytope, 0, SkeletonMethod='nonconvex', FigNum=-1);
    assert(all(isfinite(depths)));
    edgeCut = 0.3*depths(end);
    result = fcn_MapGen_polytopeShrinkEvenly(polytope, edgeCut, SkeletonMethod='nonconvex', FigNum=-1);
    expectedArea = area(polybuffer(polyshape(corners),-edgeCut,'JointType','miter','MiterLimit',1000));
    assert(abs(sum([result.area])-expectedArea)<1e-6, 'shape %.0f: area %g, expected %g', ith_shape, sum([result.area]), expectedArea);
    allCorners = vertcat(result.vertices);
    assert(all(inpolygon(allCorners(:,1),allCorners(:,2),corners(:,1),corners(:,2))));
    try
        scaledCorners = (corners-corners(1,:))*1000/max(max(corners,[],1)-min(corners,[],1));
        fcn_VSkel_polytopeFindVertexSkeleton(scaledCorners([1:end 1],:), -1);
    catch
        Nstopped = Nstopped+1;
    end
end
fprintf(1,'   The library alone stops for %.0f of these %.0f shapes.\n', Nstopped, numel(shapes));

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

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 0.02;

% Call the function
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    ([]));

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(shrunkPolytope.area<unshrunkPolytope.area); 
assert(all(shrunkPolytope.max_radius<unshrunkPolytope.max_radius)); 
assert(all(shrunkPolytope.mean_radius<unshrunkPolytope.mean_radius)); 

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 0.02;

% Call the function
[shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
    fcn_MapGen_polytopeShrinkEvenly(...
    unshrunkPolytope,...
    edgeCut,...
    (-1));

% Check variable types
assert(isstruct(shrunkPolytope));
assert(isfield(shrunkPolytope,'vertices'));
assert(isfield(shrunkPolytope,'xv'));
assert(isfield(shrunkPolytope,'yv'));
assert(isfield(shrunkPolytope,'distances'));
assert(isfield(shrunkPolytope,'mean'));
assert(isfield(shrunkPolytope,'area'));
assert(isfield(shrunkPolytope,'max_radius'));
assert(isfield(shrunkPolytope,'min_radius'));
assert(isfield(shrunkPolytope,'mean_radius'));
assert(isfield(shrunkPolytope,'radii'));
assert(isfield(shrunkPolytope,'cost'));
assert(isfield(shrunkPolytope,'parent_poly_id'));
assert(iscell(newVertices));
assert(iscell(newProjectionVectors));
assert(isnumeric(cutDistance));

% Check variable sizes
assert(isequal(length(unshrunkPolytope),length(shrunkPolytope))); 
Ncuts = length(cutDistance(:,1));
assert(Ncuts==length(newVertices));
assert(Ncuts==length(newProjectionVectors));

% Check variable values
assert(shrunkPolytope.area<unshrunkPolytope.area); 
assert(all(shrunkPolytope.max_radius<unshrunkPolytope.max_radius)); 
assert(all(shrunkPolytope.mean_radius<unshrunkPolytope.mean_radius)); 

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set parameters
unshrunkPolytopeVerticesOnly = fcn_MapGen_polytopeFillEmptyPoly(-1);
unshrunkPolytopeVerticesOnly.vertices = [
    1.0000    0.5217
    1.0000    0.5242
    0.9300    0.6329
    0.8472    0.6479
    0.8921    0.5627
    1.0000    0.5217
];
unshrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(unshrunkPolytopeVerticesOnly,([]),(-1));

edgeCut = 0.02;

Niterations = 20;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
        fcn_MapGen_polytopeShrinkEvenly(...
        unshrunkPolytope,...
        edgeCut,...
        ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
        fcn_MapGen_polytopeShrinkEvenly(...
        unshrunkPolytope,...
        edgeCut,...
        (-1));
end
fast_method = toc;

% Do calculation with pre-calculation, FAST_MODE on, with precalculation
precalcVertices = newVertices;
precalcProjectionVectors = newProjectionVectors;
precalcCutDistance = cutDistance;
tic;
for ith_test = 1:Niterations
    % Call the function
    [shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
        fcn_MapGen_polytopeShrinkEvenly(...
        unshrunkPolytope,...
        edgeCut,...
        precalcVertices, precalcProjectionVectors, precalcCutDistance,...
        (-1));
end
fast_fast_method = toc;

% Do calculation with pre-calculation, FAST_MODE on, with precalculation,
% fast function
precalcVertices = newVertices;
precalcProjectionVectors = newProjectionVectors;
precalcCutDistance = cutDistance;
warning('off','MapGen:polytopeShrinkEvenly_FAST:useVertexSkeleton'); % kept only for existing code
tic;
for ith_test = 1:Niterations
    % Call the function
    [shrunkPolytope, newVertices, newProjectionVectors, cutDistance]= ...
        fcn_MapGen_polytopeShrinkEvenly_FAST(...
        unshrunkPolytope,...
        edgeCut,...
        precalcVertices, precalcProjectionVectors, precalcCutDistance,...
        (-1));
end
fast_fast_fast_method = toc;
warning('on','MapGen:polytopeShrinkEvenly_FAST:useVertexSkeleton');

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

categoryStrings = {'Normal mode','Fast mode','Fast mode with precalculation','Fast mode, precalculated, fast fcn version'};
X = categorical(categoryStrings);
X = reordercats(X,categoryStrings); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method fast_fast_method fast_fast_fast_method]*1000/Niterations;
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


% fcn_INTERNAL_makePolytope
function polytope = fcn_INTERNAL_makePolytope(vertices)
% Makes one convex polytope from its corners (the first one repeated at the
% end), with all fields filled in
polytope = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytope.vertices = vertices;
polytope = fcn_MapGen_polytopesFillFieldsFromVertices(polytope, [], -1);
end % Ends fcn_INTERNAL_makePolytope

% fcn_INTERNAL_errorOf
function errorID = fcn_INTERNAL_errorOf(varargin)
% Calls the function, and gives back the identifier of its error, or '' if
% there was none
errorID = '';
try
    fcn_MapGen_polytopeShrinkEvenly(varargin{:});
catch ME
    errorID = ME.identifier;
end
end % Ends fcn_INTERNAL_errorOf

% %% fcn_INTERNAL_loadExampleData
% function [seed_points, V, C] = fcn_INTERNAL_loadExampleData
%
%
% % pull halton set
% halton_points = haltonset(2);
% points_scrambled = scramble(halton_points,'RR2'); % scramble values
%
% % pick values from halton set
% Halton_range = [1801 1901];
% low_pt = Halton_range(1,1);
% high_pt = Halton_range(1,2);
% seed_points = points_scrambled(low_pt:high_pt,:);
% [V,C] = voronoin(seed_points);
% % V = V.*stretch;
% end % Ends fcn_INTERNAL_loadExampleData