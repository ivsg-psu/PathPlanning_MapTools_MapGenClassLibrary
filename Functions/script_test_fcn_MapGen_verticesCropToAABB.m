% script_test_fcn_MapGen_verticesCropToAABB
% Tests function: fcn_MapGen_verticesCropToAABB
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
% 
% 2021_08_03 by Sean Brennan, sbrennan@psu.edu
% - first written by S. Brennan
% 
% 2025_07_11 by Sean Brennan, sbrennan@psu.edu
% - updated script testing to standard form
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The demo shows the new form of the call, with FigNum=
% - Added TEST cases 20101 to 20103: the older form, both forms at once,
%   % and inputs that are not allowed
% - Checks each case's own figure, not the current one
% - Added TEST case 20104: interior points on or outside boxes of several
%   % sizes and places (B026)
% - Added TEST cases 20105 and 20106: boxes from 1e-6 to 1e6 wide, anywhere
%   % (B031); no overlap; interior points outside the polytope
% - TEST cases 20005 and 20007 expect an error for a corner at infinity;
%   % they expected guessed corners (B045)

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

%% TEST case: simple square
figNum = 10001;
titleString = sprintf('DEMO case: simple square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

verticies = [1 1; 1 -1; -1 -1; -1 1; 1 1]*0.5;
interiorPoint = [0.25 0.25];
AABB = [0 0 1 1];

% Call the function
[croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));

% Check variable sizes
Nvertices = length(verticies(:,1));
assert(size(croppedVertices,1)<=Nvertices);
assert(size(croppedVertices,2)==2);

% Check variable values
assert(isequal(round(croppedVertices,4),[0,0;0.5000,0;0.5000,0.5000;0,0.5000;0,0]));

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

%% TEST case: simple square, interiorPoint on top of AABB
figNum = 20001;
titleString = sprintf('TEST case: simple square, query point on top of AABB');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

verticies = [1 1; 1 -1; -1 -1; -1 1; 1 1]*0.5;
interiorPoint = [0 0];
AABB = [0 0 1 1];

% Call the function
[croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));

% Check variable sizes
Nvertices = length(verticies(:,1));
assert(size(croppedVertices,1)<=Nvertices);
assert(size(croppedVertices,2)==2);

% Check variable values
assert(isequal(round(croppedVertices,4),[0,0;0.5000,0;0.5000,0.5000;0,0.5000;0,0]));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: simple triangle, interiorPoint on AABB
figNum = 20002;
titleString = sprintf('TEST case: simple triangle, interiorPoint on AABB');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

verticies = [1 -0.5; -1 -1; -0.5 1; 1 -0.5];
interiorPoint = [0 0];
AABB = [0 0 1 1];


% Call the function
[croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));

% Check variable sizes
Nvertices = length(verticies(:,1));
assert(size(croppedVertices,1)<=Nvertices);
assert(size(croppedVertices,2)==2);

% Check variable values
assert(isequal(round(croppedVertices,4),[         0         0;     0.5000         0;          0    0.5000;          0         0]));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: vertices enclosing region
figNum = 20003;
titleString = sprintf('TEST case: vertices enclosing region');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

verticies = [1 1; 1 -1; -1 -1; -1 1; 1 1]*2;
interiorPoint = [0 0];
AABB = [0 0 1 1];

% Call the function
[croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));

% Check variable sizes
Nvertices = length(verticies(:,1));
assert(size(croppedVertices,1)<=Nvertices);
assert(size(croppedVertices,2)==2);

% Check variable values
assert(isequal(round(croppedVertices,4),[     0     0;      1     0;      1     1;      0     1;      0     0]));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: vertices all within region
figNum = 20004;
titleString = sprintf('TEST case: vertices all within region');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

verticies = [ 0.25 0.25; 0.25 0.75; 0.75 0.75; 0.75 0.25; 0.25 0.25;];
interiorPoint = [0.5 0.5];
AABB = [0 0 1 1];

% Call the function
[croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));

% Check variable sizes
Nvertices = length(verticies(:,1));
assert(size(croppedVertices,1)<=Nvertices);
assert(size(croppedVertices,2)==2);

% Check variable values
assert(isequal(round(croppedVertices,4),[    0.2500    0.2500;     0.7500    0.2500;     0.7500    0.7500;     0.2500    0.7500;    0.2500    0.2500]));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: a corner at infinity is an error (B045)
figNum = 20005;
titleString = sprintf('TEST case: a corner at infinity is an error (B045)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

verticies = [...
   -0.0457    0.0471
   -0.4075    0.0851
   -2.7148    0.1857
  -11.3670    0.2644
       Inf       Inf
    0.3841  -53.6209
    0.2255   -6.8725
    0.1203   -1.0609
    0.0352   -0.0163
   -0.0081    0.0368
   -0.0457    0.0471];

interiorPoint = [0 0];
AABB = [0 0 1 1];

% With a figure number, without one, and in fast mode. The error names the
% function to use instead
for thisFigNum = {figNum, [], -1}
    errorID = ''; errorMessage = '';
    try
        fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, FigNum=thisFigNum{1});
    catch ME
        errorID = ME.identifier; errorMessage = ME.message;
    end
    assert(strcmp(errorID,'MapGen:verticesCropToAABB:infiniteCorner'), 'error ID "%s"', errorID);
    assert(contains(errorMessage,'fcn_MapGen_verticesCropCellToAABB(seedPoints, seedIndex, AABB)'));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));



%% TEST case: Points on edges
figNum = 20006;
titleString = sprintf('TEST case: Points on edges');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

verticies = [
   0.951225451552411   0.038481963258910
   0.951225451552411                   0
   1.000000000000000   0.055571820180916
   0.972711461970130   0.055571820180916
   0.967138332311524   0.053930059059772
   0.951225451552411   0.038481963258910];
interiorPoint = [0.978515625000000   0.035665294924554];
AABB = [0 0 1 1];

% Call the function
[croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(croppedVertices));

% Check variable sizes
Nvertices = length(verticies(:,1));
assert(size(croppedVertices,1)<=Nvertices);
assert(size(croppedVertices,2)==2);

% Check variable values
assert(isequal(round(croppedVertices,4),[     0.9512         0;    1.0000    0.0556;    0.9727    0.0556;    0.9671    0.0539;    0.9512    0.0385;    0.9512         0]));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: Points valid except infinity, in x, in y, or in both, is an error
figNum = 20007;
titleString = sprintf('TEST case: Points valid except infinity, in x, in y, or in both, is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

interiorPoint = [0.9404    0.0133];

verticies = [
    0.9512    0.0385
       Inf       Inf
    0.9275    0.0315
    0.9318    0.0417
    0.9512    0.0385];

AABB = [0 0 1 1];

for infiniteCorner = {[Inf Inf],[Inf 0.03],[0.94 -Inf]}
    verticies(2,:) = infiniteCorner{1};
    errorID = '';
    try
        fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB);
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:verticesCropToAABB:infiniteCorner'), 'error ID "%s"', errorID);
end

% The function that the error names has no trouble with cells that go to
% infinity. Two seed points share the box: the first one's cell is the left
% half of it
cellVertices = fcn_MapGen_verticesCropCellToAABB([0.25 0.5; 0.75 0.5], 1, AABB);
assert(isequal(unique(round(cellVertices,6),'rows'),[0 0; 0 1; 0.5 0; 0.5 1]));

%% TEST case: the older form, with the figure number by position, gives the same
figNum = 20101;
titleString = sprintf('TEST case: the older form, with the figure number by position, gives the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A square whose upper right quarter is cut off by the box
vertices = [0.5 0.5; 1.5 0.5; 1.5 1.5; 0.5 1.5; 0.5 0.5];
interiorPoint = [0.75 0.75];
AABB = [0 0 1 1];
expectedCorners = [0.5 0.5; 0.5 1; 1 0.5; 1 1];

croppedByName = fcn_MapGen_verticesCropToAABB(vertices, interiorPoint, AABB, FigNum=figNum);
Nlines = numel(findobj(figHandle,'Type','line'));
clf(figHandle);
croppedByPosition = fcn_MapGen_verticesCropToAABB(vertices, interiorPoint, AABB, figNum);

assert(isequal(unique(round(croppedByName,6),'rows'),expectedCorners));
assert(isequal(croppedByPosition,croppedByName));
assert(Nlines==4);
assert(isequal(numel(findobj(figHandle,'Type','line')),Nlines));

% The plot is added to what is in the figure already
fcn_MapGen_verticesCropToAABB(vertices, interiorPoint, AABB, FigNum=figNum);
assert(isequal(numel(findobj(figHandle,'Type','line')),2*Nlines));

assert(isequal(fcn_MapGen_verticesCropToAABB(vertices, interiorPoint, AABB),croppedByName));
assert(isequal(fcn_MapGen_verticesCropToAABB(vertices, interiorPoint, AABB, []),croppedByName));
assert(isequal(fcn_MapGen_verticesCropToAABB(vertices, interiorPoint, AABB, -1),croppedByName));
assert(isequal(fcn_MapGen_verticesCropToAABB(vertices, interiorPoint, AABB, FigNum=-1),croppedByName));

%% TEST case: the figure number given both ways is an error
figNum = 20102;
titleString = sprintf('TEST case: the figure number given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0.5 0.5; 1.5 0.5; 1.5 1.5; 0.5 1.5; 0.5 0.5];
errorID = '';
try
    fcn_MapGen_verticesCropToAABB(vertices, [0.75 0.75], [0 0 1 1], -1, FigNum=figNum);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:verticesCropToAABB:bothForms'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: inputs that are not allowed
figNum = 20103;
titleString = sprintf('TEST case: inputs that are not allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodVertices = [0.5 0.5; 1.5 0.5; 1.5 1.5; 0.5 1.5; 0.5 0.5];
goodPoint = [0.75 0.75];
goodBox = [0 0 1 1];
badInputs = {
    [1 2 3],       goodPoint,     goodBox,     'badVertices';      % three columns
    [0 0; NaN 1],  goodPoint,     goodBox,     'badVertices';      % a NaN
    [],            goodPoint,     goodBox,     'badVertices';      % nothing
    goodVertices,  [0 0; 1 1],    goodBox,     'badInteriorPoint'; % two points
    goodVertices,  [NaN 0],       goodBox,     'badInteriorPoint'; % a NaN
    goodVertices,  goodPoint,     [0 0 1],     'badAABB';          % three numbers
    goodVertices,  goodPoint,     [0 0 NaN 1], 'badAABB'};         % a NaN
for ith_case = 1:size(badInputs,1)
    errorID = '';
    try
        fcn_MapGen_verticesCropToAABB(badInputs{ith_case,1:3});
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,['MapGen:verticesCropToAABB:' badInputs{ith_case,4}]), 'case %.0f: error ID "%s"', ith_case, errorID);
end


%% TEST case: interiorPoint on or outside a wall, for boxes of any size and place (B026)
figNum = 20104;
titleString = sprintf('TEST case: interiorPoint on or outside a wall, for boxes of any size and place (B026)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A rectangle lies half over one wall of the box. All numbers are fractions
% of the box: 0 is the left or bottom wall, 1 the right or top wall. The part
% that is left is known by hand. Rectangles are [xmin ymin xmax ymax].
%   rectangle          interiorPoint on the wall, and outside    what is left
cases = {
    [-0.5 0.2 0.5 0.7], [0 0.4],                [-0.2 0.4],     [0 0.2 0.5 0.7];   % left wall
    [0.5 0.2 1.5 0.7],  [1 0.4],                [1.2 0.4],      [0.5 0.2 1 0.7];   % right wall
    [0.2 -0.5 0.7 0.5], [0.4 0],                [0.4 -0.2],     [0.2 0 0.7 0.5];   % bottom wall
    [0.2 0.5 0.7 1.5],  [0.4 1],                [0.4 1.2],      [0.2 0.5 0.7 1]};  % top wall
boxes = [
    0 0 1 1;                          % the unit square
    0 0 10 10;                        % larger
    10 -5 14 -3;                      % not square, not at the origin
    -3 -3 -1 -1;                      % negative numbers only
    500000 4500000 500100 4500100];   % UTM meters
for ith_box = 1:size(boxes,1)
    AABB = boxes(ith_box,:);
    corner  = AABB(1:2);
    boxSize = AABB(3:4) - AABB(1:2);
    for ith_case = 1:size(cases,1)
        r = cases{ith_case,1};
        rectangle = [r(1) r(2); r(3) r(2); r(3) r(4); r(1) r(4); r(1) r(2)];
        for ith_point = 2:3
            croppedVertices = fcn_MapGen_verticesCropToAABB(rectangle.*boxSize+corner, ...
                cases{ith_case,ith_point}.*boxSize+corner, AABB);

            % Back to fractions of the box: 4 corners, the right limits, and
            % the right area (which together make it the right rectangle)
            result = (croppedVertices-corner)./boxSize;
            limits = [min(result) max(result)];
            left = cases{ith_case,4};
            message = sprintf('box %.0f, case %.0f, point %.0f', ith_box, ith_case, ith_point);
            assert(isequal(size(result),[5 2]), message);
            assert(max(abs(limits-left))<1E-5, message);
            assert(abs(polyarea(result(:,1),result(:,2)) - (left(3)-left(1))*(left(4)-left(2)))<1E-5, message);
        end
    end
end

%% TEST case: the same shape in boxes of any size and place gives the same crop (B031)
figNum = 20105;
titleString = sprintf('TEST case: the same shape in boxes of any size and place gives the same crop (B031)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% In fractions of the box. The upper right corner of the hexagon is outside,
% so the box cuts it at x=1 and at y=1. Its lower right corner is small: small
% boxes lost such corners
shape = [0.1 0.1; 0.89 0.1; 0.9 0.11; 0.9 0.6; 1.2 1.2; 0.1 0.9];
% Edge [0.9 0.6] to [1.2 1.2] has slope 2: it is at x=1 for y=0.8. Edge
% [1.2 1.2] to [0.1 0.9] has slope 3/11: at y=1 for x=1.2-0.2*11/3
expected = [0.1 0.1; 0.89 0.1; 0.9 0.11; 0.9 0.6; 1 0.8; 1 1; 1.2-0.2*11/3 1; 0.1 0.9];
for boxWidth = 10.^(-6:2:6)
    for aspect = [1 0.01 100] % the height, divided by the width
        for place = {[0 0],[500000 4500000],[-37 12]} % the second is UTM meters
            corner = place{1};
            AABB = [corner corner+boxWidth*[1 aspect]];
            boxSize = AABB(3:4)-AABB(1:2);
            % Far away, a small box is only a few of the smallest steps wide
            allowedError = 1E-9 + 10*max(eps(max(abs(AABB)))./boxSize);
            if allowedError>1E-3
                continue
            end
            croppedVertices = fcn_MapGen_verticesCropToAABB(shape.*boxSize+corner, [0.5 0.5].*boxSize+corner, AABB);
            result = (croppedVertices(1:end-1,:)-corner)./boxSize;
            message = sprintf('box %s', mat2str(AABB,10));
            assert(isequal(size(result),size(expected)), message);
            distances = hypot(result(:,1)-expected(:,1)', result(:,2)-expected(:,2)');
            assert(all(min(distances,[],1)<allowedError), message);
        end
    end
end

%% TEST case: no overlap is an error; an interior point outside the polytope is replaced
figNum = 20106;
titleString = sprintf('TEST case: no overlap is an error; an interior point outside the polytope is replaced');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Beside the box, diagonally off it (that gave the whole box), and touching
square = [0 0; 1 0; 1 1; 0 1];
for offset = {[2 0.2],[2 2],[1 0]}
    errorID = '';
    try
        fcn_MapGen_verticesCropToAABB(square+offset{1}, [0.5 0.5]+offset{1}, [0 0 1 1]);
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:verticesCropToAABB:noOverlap'), 'error ID "%s"', errorID);
end

% The right half of the square is outside the box; so is the point's place
% in the square, and pulled into the box it is outside the square
vertices = [0.5 0.5; 1.5 0.5; 1.5 1.5; 0.5 1.5];
for interiorPoint = {[0.1 0.1],[1.4 0.6]}
    croppedVertices = fcn_MapGen_verticesCropToAABB(vertices, interiorPoint{1}, [0 0 1 1]);
    assert(isequal(sortrows(round(croppedVertices(1:end-1,:),6)),[0.5 0.5; 0.5 1; 1 0.5; 1 1]));
end

% A box without limits changes nothing
croppedVertices = fcn_MapGen_verticesCropToAABB(vertices, [1 1], [-Inf -Inf Inf Inf]);
assert(max(abs(sortrows(croppedVertices(1:end-1,:))-sortrows(vertices)),[],'all')<1E-9);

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

verticies = [1 1; 1 -1; -1 -1; -1 1; 1 1]*0.5;
interiorPoint = [0.25 0.25];
AABB = [0 0 1 1];

% Call the function
[croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, ([]));

% Check variable types
assert(isnumeric(croppedVertices));

% Check variable sizes
Nvertices = length(verticies(:,1));
assert(size(croppedVertices,1)<=Nvertices);
assert(size(croppedVertices,2)==2);

% Check variable values
assert(isequal(round(croppedVertices,4),[0,0;0.5000,0;0.5000,0.5000;0,0.5000;0,0]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

verticies = [1 1; 1 -1; -1 -1; -1 1; 1 1]*0.5;
interiorPoint = [0.25 0.25];
AABB = [0 0 1 1];

% Call the function
[croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, (-1));

% Check variable types
assert(isnumeric(croppedVertices));

% Check variable sizes
Nvertices = length(verticies(:,1));
assert(size(croppedVertices,1)<=Nvertices);
assert(size(croppedVertices,2)==2);

% Check variable values
assert(isequal(round(croppedVertices,4),[0,0;0.5000,0;0.5000,0.5000;0,0.5000;0,0]));



% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

verticies = [1 1; 1 -1; -1 -1; -1 1; 1 1]*0.5;
interiorPoint = [0.25 0.25];
AABB = [0 0 1 1];

Niterations = 100;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, ([]));

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [croppedVertices] = fcn_MapGen_verticesCropToAABB(verticies, interiorPoint, AABB, (-1));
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