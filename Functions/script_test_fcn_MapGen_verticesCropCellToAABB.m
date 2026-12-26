% script_test_fcn_MapGen_verticesCropCellToAABB
% Tests: fcn_MapGen_verticesCropCellToAABB

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (B012)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20005 20006 20007


% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

%% DEMO case: one cell of five, cropped to the box
figNum = 10001;
titleString = sprintf('DEMO case: one cell of five, cropped to the box');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Five seed points: one in each corner of the box, and one in the middle
seedPoints = [0.1 0.1; 0.9 0.1; 0.9 0.9; 0.1 0.9; 0.5 0.5];
seedIndex = 1;        % which seed point's cell to find
AABB = [0 0 1 1];     % the box, as [xmin ymin xmax ymax]

% The call, exactly as you would type it (FigNum is the figure to draw in)
cellVertices = fcn_MapGen_verticesCropCellToAABB(seedPoints, seedIndex, AABB, FigNum=figNum);

% For automatic testing only: check the results
% The halfway line to the middle point is x + y = 0.6: a triangle is left,
% but the lines halfway to the neighbors, x = 0.5 and y = 0.5, cut its tips
expectedVertices = [0 0; 0.5 0; 0.5 0.1; 0.1 0.5; 0 0.5; 0 0];
assert(isequal(size(cellVertices),size(expectedVertices)));
assert(max(abs(sortrows(cellVertices)-sortrows(expectedVertices)),[],'all')<1e-12);

% Make sure plot opened up
assert(~isempty(findobj(findall(groot,'Type','figure','Number',figNum),'Type','axes')));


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

%% TEST case: two seed points share the box in halves
figNum = 20001;
titleString = sprintf('TEST case: two seed points share the box in halves');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

leftHalf  = fcn_MapGen_verticesCropCellToAABB([0.25 0.5; 0.75 0.5], 1, [0 0 1 1]);
rightHalf = fcn_MapGen_verticesCropCellToAABB([0.25 0.5; 0.75 0.5], 2, [0 0 1 1]);
assert(max(abs(sortrows(leftHalf(1:4,:)) -[0 0; 0 1; 0.5 0; 0.5 1]),[],'all')<1e-12);
assert(max(abs(sortrows(rightHalf(1:4,:))-[0.5 0; 0.5 1; 1 0; 1 1]),[],'all')<1e-12);

% The first corner is repeated at the end, and the corners are listed
% counter-clockwise (the signed area is positive)
assert(isequal(leftHalf(1,:),leftHalf(end,:)));
signedArea = sum(leftHalf(1:end-1,1).*leftHalf(2:end,2) - leftHalf(2:end,1).*leftHalf(1:end-1,2))/2;
assert(abs(signedArea-0.5)<1e-12);

%% TEST case: one seed point alone gets the whole box
figNum = 20002;
titleString = sprintf('TEST case: one seed point alone gets the whole box');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

cellVertices = fcn_MapGen_verticesCropCellToAABB([3 4], 1, [2 1 5 7]);
assert(isequal(sortrows(cellVertices(1:4,:)),[2 1; 2 7; 5 1; 5 7]));

%% TEST case: a cell with no part inside the box is empty
figNum = 20003;
titleString = sprintf('TEST case: a cell with no part inside the box is empty');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The halfway line between these is x = 1.45, outside the box
cellVertices = fcn_MapGen_verticesCropCellToAABB([0.9 0.5; 2 0.5], 2, [0 0 1 1]);
assert(isequal(size(cellVertices),[0 2]));

% A seed point outside the box whose cell does reach into it
cellVertices = fcn_MapGen_verticesCropCellToAABB([0.5 0.5; 1.1 0.5], 2, [0 0 1 1]);
assert(max(abs(sortrows(cellVertices(1:4,:))-[0.8 0; 0.8 1; 1 0; 1 1]),[],'all')<1e-12);

%% TEST case: every place is in the cell of its nearest seed point
figNum = 20004;
titleString = sprintf('TEST case: every place is in the cell of its nearest seed point');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% This is what a Voronoi cell is, so it checks the cells without using
% another way to compute them. Some seed points are outside the box.
randomStream = RandStream('mt19937ar','Seed',3);
AABB = [-2 10 3 12];
for ith_set = 1:10
    seedPoints = [-2.5 9.8] + rand(randomStream,30,2).*[6 2.4];
    testPoints = AABB(1:2) + rand(randomStream,2000,2).*(AABB(3:4)-AABB(1:2));
    squaredDistances = (testPoints(:,1)-seedPoints(:,1)').^2 + (testPoints(:,2)-seedPoints(:,2)').^2;
    [~, nearestSeed] = min(squaredDistances,[],2);
    totalArea = 0;
    for ith_seed = 1:size(seedPoints,1)
        cellVertices = fcn_MapGen_verticesCropCellToAABB(seedPoints, ith_seed, AABB);
        if isempty(cellVertices)
            assert(~any(nearestSeed==ith_seed));
        else
            assert(isequal(inpolygon(testPoints(:,1),testPoints(:,2),cellVertices(:,1),cellVertices(:,2)), nearestSeed==ith_seed));
            totalArea = totalArea + polyarea(cellVertices(:,1),cellVertices(:,2));
        end
    end
    assert(abs(totalArea-10)<1e-9); % the box is 5 by 2
end


%% TEST case: a cell in an extremely long box keeps its corners (B053)
figNum = 20005;
titleString = sprintf('TEST case: a cell in an extremely long box keeps its corners (B053)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Three seed points in a row, at the left end of the box: the middle one's
% cell runs from x = 1 to 2.25, however long the box is
for thisLength = 10.^[3 8 9 10 12]
    cellVertices = fcn_MapGen_verticesCropCellToAABB([0.5 0.5; 1.5 0.5; 3 0.5], 2, [0 0 thisLength 1]);
    assert(isequal(size(cellVertices),[5 2]), 'length %g', thisLength);
    assert(max(abs(sortrows(cellVertices(1:4,:))-[1 0; 1 1; 2.25 0; 2.25 1]),[],'all')<1e-9);
    cellVertices = fcn_MapGen_verticesCropCellToAABB([0.5 0.5; 0.5 1.5; 0.5 3], 2, [0 0 1 thisLength]);
    assert(max(abs(sortrows(cellVertices(1:4,:))-[0 1; 0 2.25; 1 1; 1 2.25]),[],'all')<1e-9);
end

%% TEST case: the size and place of the box do not matter
figNum = 20006;
titleString = sprintf('TEST case: the size and place of the box do not matter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

randomStream = RandStream('mt19937ar','Seed',4);
unitSeeds = rand(randomStream,30,2);
sizesAndPlaces = {1e-6 [0 0]; 1e6 [0 0]; 100 [5e5 4.1e6]; 0.01 [5e5 4.1e6]}; % the last two: UTM meters
for ith_case = 1:size(sizesAndPlaces,1)
    boxSize = sizesAndPlaces{ith_case,1};
    corner = sizesAndPlaces{ith_case,2};
    AABB = [corner corner+boxSize];
    % The coordinates are rounded this much, in fractions of the box
    rounding = 1e-12 + 100*eps(max(AABB))/boxSize;
    totalArea = 0;
    for ith_seed = 1:30
        cellVertices = fcn_MapGen_verticesCropCellToAABB(corner+boxSize*unitSeeds, ith_seed, AABB);
        unitCell = fcn_MapGen_verticesCropCellToAABB(unitSeeds, ith_seed, [0 0 1 1]);
        assert(isequal(size(cellVertices),size(unitCell)));
        fractions = (cellVertices-corner)/boxSize;
        distances = hypot(fractions(:,1)-unitCell(:,1)', fractions(:,2)-unitCell(:,2)');
        assert(max(min(distances,[],2))<rounding, 'case %.0f, seed %.0f', ith_case, ith_seed);
        % Corners at a wall are exactly on it
        nearWall = abs(cellVertices-AABB(3:4))<rounding*boxSize;
        walls = repmat(AABB(3:4),size(cellVertices,1),1);
        assert(isequal(cellVertices(nearWall),walls(nearWall)));
        totalArea = totalArea + polyarea(fractions(:,1),fractions(:,2));
    end
    assert(abs(totalArea-1)<rounding);
end

%% TEST case: whole-number classes give the same cell
figNum = 20007;
titleString = sprintf('TEST case: whole-number classes give the same cell');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

expectedVertices = fcn_MapGen_verticesCropCellToAABB([1 1; 3 1], 2, [0 0 4 4]);
assert(isequal(sortrows(expectedVertices(1:4,:)),[2 0; 2 4; 4 0; 4 4]));
assert(isequal(fcn_MapGen_verticesCropCellToAABB(uint8([1 1; 3 1]), 2, uint8([0 0 4 4])), expectedVertices));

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
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);

cellVertices = fcn_MapGen_verticesCropCellToAABB([0.25 0.5; 0.75 0.5], 1, [0 0 1 1], FigNum=[]);
assert(isequal(size(cellVertices),[5 2]));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);

cellVertices = fcn_MapGen_verticesCropCellToAABB([0.25 0.5; 0.75 0.5], 1, [0 0 1 1], FigNum=-1);
assert(isequal(size(cellVertices),[5 2]));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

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

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because there is no seed point 3
    fcn_MapGen_verticesCropCellToAABB([0.25 0.5; 0.75 0.5], 3, [0 0 1 1]);

    %% Fails because the box has no width
    fcn_MapGen_verticesCropCellToAABB([0.25 0.5; 0.75 0.5], 1, [0 0 0 1]);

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
