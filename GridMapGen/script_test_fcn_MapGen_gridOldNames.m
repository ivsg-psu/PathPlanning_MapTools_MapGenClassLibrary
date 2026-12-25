% script_test_fcn_MapGen_gridOldNames
% Tests the five old names of the grid map functions, fcn_GridMapGen_...,
% kept in GridMapGen/DEPRECATED: each must warn about the rename, then give
% exactly what the function with the new name gives.
%
% One script tests all five, because each is only a warning and a call.

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the test script (W009)

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - remove this file together with the old names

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

%% DEMO case: an old name still works, with a warning
figNum = 10001;
titleString = sprintf('DEMO case: an old name still works, with a warning');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

occupancyMatrix = [zeros(10,5) ones(10,5)]; % half of the 10 x 10 cells are occupied

% The old name. It prints a warning that gives the new name
percentOccupied = fcn_GridMapGen_dilateOccupancyStats(occupancyMatrix, figNum);

% The new name, to use from now on
percentOccupiedNew = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable values
assert(isequal(percentOccupied,0.5));
assert(isequal(percentOccupiedNew,0.5));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','image')));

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

%% TEST case: every old name warns, and gives all the outputs of the new one
figNum = 20001;
titleString = sprintf('TEST case: every old name warns, and gives all the outputs of the new one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

rng(1);
randomMatrix = rand(20,30);
occupancyMatrix = double(randomMatrix>0.8);

% Each row: the part of the name after the old prefix, the new name, the
% number of outputs, and the inputs
testCases = {
    'dilateByN',                  'fcn_MapGen_gridDilateByN',                  3, {occupancyMatrix, 2, [], [], -1};
    'dilateDerivativeByN',        'fcn_MapGen_gridDilateDerivativeByN',        4, {randomMatrix, 1, [], [], -1};
    'dilateOccupancyByN',         'fcn_MapGen_gridDilateOccupancyByN',         2, {occupancyMatrix, 2, [], -1};
    'dilateOccupancyStats',       'fcn_MapGen_gridDilateOccupancyStats',       1, {occupancyMatrix, -1};
    'generateRandomOccupancyMap', 'fcn_MapGen_gridGenerateRandomOccupancyMap', 5, {'mapSize', [20 30], 'seedMap', 7, 'figNum', -1};
    };
warningState = warning('on','MapGen:renamedFunction');
for ith_case = 1:size(testCases,1)
    oldName = ['fcn_GridMapGen_' testCases{ith_case,1}];
    [~, newName, Noutputs, inputs] = testCases{ith_case,:};
    assert(isequal(nargout(newName),Noutputs));

    newOutputs = cell(1,Noutputs);
    lastwarn('','');
    [newOutputs{:}] = feval(newName, inputs{:});
    [~, warningID] = lastwarn;
    assert(~strcmp(warningID,'MapGen:renamedFunction')); % the new functions use no old name

    oldOutputs = cell(1,Noutputs);
    lastwarn('','');
    [oldOutputs{:}] = feval(oldName, inputs{:});
    [warningText, warningID] = lastwarn;
    assert(strcmp(warningID,'MapGen:renamedFunction'));
    assert(contains(warningText,oldName));
    assert(contains(warningText,newName));
    assert(isequal(oldOutputs,newOutputs));

    % With only the first output asked for
    assert(isequal(feval(oldName, inputs{:}),newOutputs{1}));
end
warning(warningState);

%% TEST case: a call without outputs, and without inputs
figNum = 20002;
titleString = sprintf('TEST case: a call without outputs, and without inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

fcn_GridMapGen_dilateOccupancyStats([0 1; 0 1], -1);
assert(isequal(ans,0.5)); %#ok<NOANS>

occupancyMatrix = fcn_GridMapGen_generateRandomOccupancyMap;
assert(isequal(size(occupancyMatrix),[100 100]));

%% TEST case: the warning can be turned off
figNum = 20003;
titleString = sprintf('TEST case: the warning can be turned off');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

warningState = warning('off','MapGen:renamedFunction');
printedText = evalc('fcn_GridMapGen_dilateOccupancyStats([0 1; 0 1], -1);');
warning(warningState);
assert(~contains(printedText,'renamed'));

%% TEST case: errors of the new function come through
figNum = 20004;
titleString = sprintf('TEST case: errors of the new function come through');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

errorMessage = '';
try
    fcn_GridMapGen_generateRandomOccupancyMap('mapSize');
catch ME
    errorMessage = ME.message;
end
assert(contains(errorMessage,'Unmatched input argument'));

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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
close all;

percentOccupied = fcn_GridMapGen_dilateOccupancyStats([0 1; 0 1], -1);
assert(isequal(percentOccupied,0.5));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure')));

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
% (none open)

%% Fail conditions
if 1==0
    %
    % (none)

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
