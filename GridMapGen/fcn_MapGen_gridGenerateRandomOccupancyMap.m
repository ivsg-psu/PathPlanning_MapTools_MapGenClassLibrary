function [occupancyMatrix, randomMatrixDilated, optimizedThreshold, leftDilationMultiplier, rightDilationMultiplier]  = ...
    fcn_MapGen_gridGenerateRandomOccupancyMap(options)
% fcn_MapGen_gridGenerateRandomOccupancyMap  generates a random occupancy map
% 
% an occupancy map is generated that consists of 0's where there is open
% space, 1 otherwise. The method to generate the random map is to dilate a
% random matrix, then iterate through different threshold ranges until one
% is found that is close to the desired occupancyRatio. The threshold is
% chosen such that the occupancyMatrix is set to 1 for values of the
% randomMatrixDilated larger than the threshold.
%
% FORMAT:
%
%     [occupancyMatrix, randomMatrixDilated, optimizedThreshold, leftDilationMultiplier, rightDilationMultiplier]  = ...
%       fcn_MapGen_gridGenerateRandomOccupancyMap(...
%       (MapSize=mapSize),... % [nRows mCols]
%       (OccupancyRatio=occupancyRatio),... % [1x1] value between 0 and 1
%       (DilationLevel=dilationLevel),... % [1x1] strictly positive int
%       (SeedMap=seedMap),... % [1x1] integer to be a random seed or NxM matrix of random numbers
%       (LeftDilationMultiplier=leftDilationMultiplier),... %  [nRows nRows]
%       (RightDilationMultiplier=rightDilationMultiplier),... % [mCols mCols]
%       (ThresholdForced=thresholdForced),... % [1x1] scalar
%       (FlagSkipThresholdOptimization=flagSkipThresholdOptimization),...% [1x1] scalar
%       (FigNum=figNum));
%
%     The older way of writing the options, such as 'mapSize',[50 50], still
%     works: capital and small letters in the names do not matter.
%
% INPUTS (all optional, given as Name=Value pairs; [] gives the default):
%
%     MapSize, [nRows mCols]: lets user specify the number of rows and
%     columns in the output matrix. Defaults to 100x100 if no input given.
%
%     OccupancyRatio, (1x1 value larger than 0, at most 1): allows the user to specify the
%     ratio of occupied elements to total elements. For example, if R =
%     0.5, then 50% of the elements will be occupied. The default value is
%     0.2, which is approximately 20% occupied.
%
%     DilationLevel, (1x1 integer, 1 or larger): allows the user to specify
%     the dilation level (integer), which in turn affects the smoothness.
%     Larger numbers cause more smoothness. A value of 1, 2, or 3 usually
%     gives good maps, though larger values can be used. The default is 2.
%
%     SeedMap, (1x1 random seed or NxM matrix): allows the user to
%     specify a seed map as an N-by-M matrix, or the user can enter an
%     integer which is then used as a seed value for the random number
%     generator (it then sets MATLAB's own random numbers, see "help rng").
%     This is especially useful to compare the same map data at different
%     resolutions or levels of smoothing. Note: if a SeedMap is given as a
%     matrix, the map has the size of that matrix, and MapSize is not used.
%
%     LeftDilationMultiplier,  [nRows nRows]; See fcn_MapGen_gridDilateByN
%     RightDilationMultiplier, [mCols mCols]; See fcn_MapGen_gridDilateByN
%     Give both multipliers, or none.
%
%     ThresholdForced, (1x1 scalar): allows user to give a user-defined
%     threshold for occupancy calculation, instead of using the optimized
%     value. This is rarely used, but useful for animations of occupancy
%     where smoothness is desired between maps that are similar but not
%     exactly identical. Default is empty, to use the optimized value.
%
%     FlagSkipThresholdOptimization, (1x1 scalar) where, if set to 1, skips
%     the optimization step and uses only the ThresholdForced. Note:
%     ThresholdForced MUST be non-empty for this flag to work. Default is to
%     set to 0, to cause an optimization of the threshold. This flag is
%     rarely used, but can significantly speed up calculations of animations
%     when the random maps are very similar to each other.
%
%     FigNum, (1x1 integer): allows user to specify a figure number to plot
%     results. Default is [] (no figure). If set to -1, skips any input
%     checking or debugging, no figures will be generated, and sets up code
%     to maximize speed.
% 
% OUTPUTS:
% 
%     occupancyMatrix: an NxM matrix filled with random occupancy as
%     logical values, or if user gives numeric seed, numeric values of 0 or
%     1.
%
%     randomMatrixDilated: the NxM matrix of scalar values that were
%     thresholded to generate the occupancy matrix
%
%     optimizedThreshold: the 1x1 threshold that, when applied to the
%     randomMatrixDialated, produces occupancyRatio percentage of values
%     greater than the threshold
% 
%     leftDilationMultiplier, the outputs from the
%     dilation function (see fcn_MapGen_gridDilateByN)
% 
%     rightDilationMultiplier: the outputs from the
%     dilation function (see fcn_MapGen_gridDilateByN)
% 
% DEPENDENCIES:
% 
%     fcn_MapGen_gridDilateOccupancyStats
%     fcn_MapGen_gridDilateByN
%
% EXAMPLES:
%
%     % A 50 x 80 map with 30% occupied, the same one every time
%     occupancyMatrix = fcn_MapGen_gridGenerateRandomOccupancyMap(MapSize=[50 80], OccupancyRatio=0.3, SeedMap=1, FigNum=1);
%
% See the script: script_test_fcn_MapGen_gridGenerateRandomOccupancyMap
% for a full test suite.
%
% This function was written on 2008_10_18 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% 
% REVISION HISTORY:
% 
% 2008_10_18 by Sean Brennan
% -- first write of function
% 2025_07_17 by Sean Brennan
% -- imported into MapGen library with updates to formatting
% 2025_07_20 by Sean Brennan
% -- improved input handling and input options. Switched inputs to matched
%    % pair format as the input list was getting way too long.
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- fixed the matrix seedMap input check: its type text now reads
%    % 'positive_2orMorecolumn_of_numbers' (capital M), so DebugTools
%    % checks the column count (2 or more) and refuses NaN. Before, the
%    % lower-case m matched no column pattern. A one-column seedMap is now
%    % refused (MapGen D003, from DebugTools' request W046)
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- renamed from fcn_GridMapGen_generateRandomOccupancyMap (W009)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be written as MapSize=[50 50]; 'mapSize',[50 50] still works
% - Checks its inputs with MATLAB's own functions, not with DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - A SeedMap matrix with the same number everywhere gives an empty map; it
%   % stopped with an error. One of whole-number type, such as uint8, works
% - Checks the two multipliers: both or none, and their sizes (B036). One
%   % alone was ignored without a word
% - An OccupancyRatio above 1 is refused, as the header says
% - The text in the plot is inside the axes for small maps too

% TO DO
% -- none

% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    options.MapSize = []                        % [nRows mCols]; [] for [100 100]
    options.OccupancyRatio = []                 % From 0 to 1; [] for 0.2
    options.DilationLevel = []                  % Whole number; [] for 2, which gives fairly smooth results
    options.SeedMap = []                        % Random seed, or a matrix of random numbers; [] for a new map each time
    options.LeftDilationMultiplier = []         % From an earlier call, for speed; [] to calculate it
    options.RightDilationMultiplier = []        % From an earlier call, for speed; [] to calculate it
    options.ThresholdForced = []                % Threshold to use; [] for the optimized one
    options.FlagSkipThresholdOptimization = []  % 1 to skip the optimization; [] for 0
    options.FigNum = []                         % Figure to plot in; [] for none, -1 for fast mode
end
mapSize                       = options.MapSize;
occupancyRatio                = options.OccupancyRatio;
dilationLevel                 = options.DilationLevel;
seedMap                       = options.SeedMap;
leftDilationMultiplierInput   = options.LeftDilationMultiplier;
rightDilationMultiplierInput  = options.RightDilationMultiplier;
thresholdForced               = options.ThresholdForced;
flagSkipThresholdOptimization = options.FlagSkipThresholdOptimization;
figNum                        = options.FigNum;

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(figNum,-1)
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS");
    MATLABFLAG_MAPGEN_FLAG_DO_DEBUG = getenv("MATLABFLAG_MAPGEN_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_MAPGEN_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_MAPGEN_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978;
end


%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if (0==flag_max_speed)
    if 1 == flag_check_inputs

        % The option names are checked by the arguments block above. An
        % option that is empty gets its default below

        % Check the MapSize input: 2 whole numbers, larger than 0
        if ~isempty(mapSize)
            if ~isnumeric(mapSize) || ~isequal(size(mapSize),[1 2]) || ~all(mapSize>0) || any(round(mapSize)~=mapSize)
                error('MapGen:gridGenerateRandomOccupancyMap:badMapSize', ...
                    'MapSize must be 2 whole numbers larger than 0, [nRows mCols].');
            end
        end

        % Check the OccupancyRatio input: 1 number, larger than 0, at most 1
        if ~isempty(occupancyRatio)
            if ~isnumeric(occupancyRatio) || ~isscalar(occupancyRatio) || ~(occupancyRatio>0) || occupancyRatio>1
                error('MapGen:gridGenerateRandomOccupancyMap:badOccupancyRatio', ...
                    'OccupancyRatio must be one number larger than 0, and at most 1.');
            end
        end

        % Check the DilationLevel input: 1 whole number, larger than 0
        if ~isempty(dilationLevel)
            if ~isnumeric(dilationLevel) || ~isscalar(dilationLevel) || ~(dilationLevel>0) || round(dilationLevel)~=dilationLevel
                error('MapGen:gridGenerateRandomOccupancyMap:badDilationLevel', ...
                    'DilationLevel must be one whole number larger than 0.');
            end
        end

        % Check the SeedMap input: 1 number, or a matrix with 2 or more
        % rows and columns, all 0 or larger
        if ~isempty(seedMap)
            if ~isnumeric(seedMap) || ~ismatrix(seedMap) || (~isscalar(seedMap) && any(size(seedMap)<2)) || ~all(seedMap>=0,'all')
                error('MapGen:gridGenerateRandomOccupancyMap:badSeedMap', ...
                    'SeedMap must be one number, or a matrix with 2 or more rows and 2 or more columns, all 0 or larger, with no NaN.');
            end
        end

    end
end

% Fill in the defaults
if isempty(mapSize)
    mapSize = [100 100];
end
if isempty(occupancyRatio)
    occupancyRatio = 0.2; % approximately 20%
end
if isempty(dilationLevel)
    dilationLevel = 2; % gives fairly smooth results
end
if isempty(flagSkipThresholdOptimization)
    flagSkipThresholdOptimization = 0;
end

% Is the seed map a random seed, a matrix, or not given?
flag_GenerateNewSeedMap = 1;
if isscalar(seedMap)
    rng(seedMap);
elseif ~isempty(seedMap)
    flag_GenerateNewSeedMap = 0;
    mapSize = size(seedMap); % The matrix gives the size, also if there is a MapSize
end

% Check the multipliers: both or none, and square, with as many rows and
% columns as the map. (Only here is the size of the map known)
if (0==flag_max_speed) && (1==flag_check_inputs) && ~(isempty(leftDilationMultiplierInput) && isempty(rightDilationMultiplierInput))
    if ~isequal(size(leftDilationMultiplierInput),mapSize([1 1]))
        error('MapGen:gridGenerateRandomOccupancyMap:badLeftDilationMultiplier', ...
            'LeftDilationMultiplier must be a square matrix with as many rows as the map. Give both multipliers, or none.');
    end
    if ~isequal(size(rightDilationMultiplierInput),mapSize([2 2]))
        error('MapGen:gridGenerateRandomOccupancyMap:badRightDilationMultiplier', ...
            'RightDilationMultiplier must be a square matrix with as many columns as the map. Give both multipliers, or none.');
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum)
    flag_do_plots = 1;
end


%% Start of main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
nRows = mapSize(1,1); 
mCols = mapSize(1,2); 

if 1==flag_GenerateNewSeedMap
    seedMap = rand(nRows,mCols);
end

% Convert random values or seed input map into occupancyMap, which has only
% 1's or 0's.
initialOccupancyMap = seedMap> (1-occupancyRatio);

% Display occupancyMap (for debugging)?
if flag_do_debug
    debugFigure = figure(debug_figNum);
    clf(debugFigure);
    set(debugFigure,'Name','Original Random','NumberTitle','off', 'Position',[88 326 592 317])
    debugAxes = axes('Parent',debugFigure);
    image(debugAxes,initialOccupancyMap+1);
    colormap(debugAxes,[1 1 1;0 0 0])
    percentOccupied = fcn_MapGen_gridDilateOccupancyStats(initialOccupancyMap, -1);
    title(debugAxes,sprintf('Percent occupied at dialation %d, r of %.2f: %.4f\n',dilationLevel, occupancyRatio,percentOccupied));
end

% Dilate on original random image with dialation function
% randomMatrixDilated = fcn_MapGen_gridDilateByN(seedMap, dilationLevel, [], [], -1);
[randomMatrixDilated, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateByN(seedMap, dilationLevel, ...
    (leftDilationMultiplierInput), (rightDilationMultiplierInput), (-1));

% Display randomMatrixDilated (for debugging)?
if flag_do_debug
    debugFigure = figure(debug_figNum+1);
    clf(debugFigure);

    set(debugFigure,'Name','randomMatrixDilated','NumberTitle','off', 'Position',[684 326 592 317]);

    numColors = 256;
    cmap = turbo(numColors);
    colorizedImage = floor(rescale(randomMatrixDilated,1,numColors));
    debugAxes = axes('Parent',debugFigure);
    image(debugAxes,colorizedImage);
    colormap(debugAxes,cmap);

    percentOccupied = fcn_MapGen_gridDilateOccupancyStats(randomMatrixDilated, -1);
    title(debugAxes,sprintf('Percent occupied at dialation %d, r of %.2f: %.4f\n',dilationLevel, occupancyRatio,percentOccupied));
end

% Did the user shut off the threshold optimization?
if 1==flagSkipThresholdOptimization  && ~isempty(thresholdForced)
    optimizedThreshold = nan;
else
    % Iterate to find the right value of r that preserves ratio
    low = min(min(randomMatrixDilated));
    high = max(max(randomMatrixDilated));

    % Find 100 levels between high and low value
    if high>low
        levels = low:(high-low)/100:high;
    else
        levels = high; % The same number everywhere: nothing is above it
    end

    % Loop through levels, saving results into percentages array
    percentages = zeros(length(levels),1);
    for i=1:length(levels)
        temp_occupancy = randomMatrixDilated>levels(i);
        percentages(i) = fcn_MapGen_gridDilateOccupancyStats(temp_occupancy,-1);
    end

    % Find the index that matches the desired occupancy ratio
    indexMatchingDesiredRatio = find(percentages<=occupancyRatio,1);
    optimizedThreshold = levels(indexMatchingDesiredRatio);
end

if flag_do_debug
    fprintf(1,'Current threshold: %.2f\n', optimizedThreshold);
end

% Did user force the threshold?
if isempty(thresholdForced)
    threshold = optimizedThreshold;
else
    threshold = thresholdForced;
end
    
%% Save final result
occupancyMatrix = randomMatrixDilated>threshold;

% Display occupancyMatrix (for debugging)?
if flag_do_debug
    debugFigure = figure(debug_figNum+2);
    clf(debugFigure);
    set(debugFigure,'Name','OccupancyMatrixWithSeeds','NumberTitle','off', 'Position',[88 85 592 317]);

    colorValues = 1 + 2*(initialOccupancyMap>0) + (occupancyMatrix>0);
    debugAxes = axes('Parent',debugFigure);
    image(debugAxes,colorValues); % Will call color map's 1st row, 2nd row, and 3rd row respectively
    colormap(debugAxes,[1 1 1;0 0 0; 1 0 0])

    percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, -1);
    title(debugAxes,sprintf('Percent occupied at dialation %d, r of %.2f: %.4f\n',dilationLevel, occupancyRatio,percentOccupied));
end

%§
%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plots
    figHandle = figure(figNum);
    set(figHandle,'Name','generateRandomOccupancyMap','NumberTitle','off'); %, 'Position',[684 85 592 317]);

    axesHandle = subplot(1,2,1,'Parent',figHandle);
    numColors = 256;
    cmap = turbo(numColors);
    colorizedImage = floor(rescale(randomMatrixDilated,1,numColors));
    image(axesHandle,colorizedImage);
    colormap(axesHandle, cmap);
    title(axesHandle,'randomMatrixDilated','FontSize',10);

    axesHandle = subplot(1,2,2,'Parent',figHandle);
    image(axesHandle,occupancyMatrix+1);
    colormap(axesHandle, [1 1 1;0 0 0])

    percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, -1);
    text(axesHandle,0.2,0.2,sprintf([...
        'Percent occupied: %.1f %%\n' ...
        '\t dialation: %.0d,\n' ...
        '\t target occupancyRatio: of %.0f%%'],percentOccupied*100, dilationLevel, occupancyRatio*100),...
        'Units','normalized','BackgroundColor',[1 1 1],'FontSize',10);
    title(axesHandle,'occupancyMatrix','FontSize',10);

end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends the function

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

