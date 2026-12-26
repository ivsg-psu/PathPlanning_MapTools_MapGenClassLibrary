function [polytopes, eachGeneratorPolytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(seedGeneratorNames, seedGeneratorRanges, AABBs, mapStretch, figNum, options)
% fcn_MapGen_generatePolysFromSeedGeneratorNames generates a map fully covered by polytope
% obstacles that are tiled via Voronoi tilings. The tilings are specified
% by one or more sets of seed points. Each seed point set can be specified
% independently in type, settings, and AABB range for each set. A mapStretch
% can be added to the final map.
%
%     FORMAT:
%
%     [polytopes, eachGeneratorPolytopes] = fcn_MapGen_generatePolysFromSeedGeneratorNames(...
%       seedGeneratorNames,...     % string or cellArrayOf_strings with the name of the seed generator to use
%       seedGeneratorRanges,...    % vector or cellArrayOf_vectors with the range of points from generator to use
%       (AABBs=AABBs),...          % vector or cellArrayOf_vectors with the axis-aligned bounding box for each generator to use
%       (MapStretch=mapStretch),...% vector or cellArrayOf_vectors to specify how to stretch X and Y axis
%       (FigNum=figNum));
%
%     The older form, with the optional inputs by position (AABBs,
%     mapStretch, figNum), still works. It is kept for existing code, and
%     will be removed some day.
%
%     INPUTS:
%
%     seedGeneratorNames: a single string or cell array of strings
%     specifying the names of the seed generator type. Allowable names
%     include:
%       'haltonset'    - generates points using sampling from MATLAB's
%                        built-in haltonset
%       'sobolset'     - generates points using sampling from MATLAB's
%                        built-in sobelset
%       'lhsdesign'    - generates points using call to lhsdesign, latin
%                        hyper square sampling
%       'rand'         - generates points using call to rand
%       'randn'        - generates points using call to randn (NOTE:
%                        resamples points that are outside user-given AABB
%                        to force all points to be within AABB, so points
%                        are technically not normal)
%       'latin'        - same as lhsdesign
%      See more about each at:
%      https://www.mathworks.com/help/stats/generating-quasi-random-numbers.html
%
%     seedGeneratorRanges: a vector or cell array of vectors
%     specifying the point ranges or settings for the seed generator type.
%     Usually, the settings are the [low high] values for each of the
%     methods above. The number of points is high-low+1, so that [5 5]
%     gives one point. See the examples.
%     Defaults are listed above.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     AABBs: a vector or cell array of vectors specifying the axis-aligned
%     bounding box, defining the low and high range each seed pointr
%     generation. Each AABB is defined as: [xlow ylow xhigh yhigh].
%     Defaults are [0 0 1 1]
%
%     MapStretch: a vector or cell array of vectors specifying the [x,y]
%     scaling factor to allow the values from the combined set to be scaled
%     to fit maps shapes other than square. Default is a unit mapStretch:
%     [1 1]
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
%     OUTPUTS:
%
%     polytopes: a polytope structure. See fcn_MapGen_polytopeFillEmptyPoly
%
%     eachGeneratorPolytopes: a cell array of polytopes for each generator
%
%     DEPENDENCIES:
%
%     fcn_MapGen_generatePolysFromTiling
%     fcn_MapGen_plotPolytopes
%     MATLAB's Statistics and Machine Learning Toolbox, for 'haltonset',
%     'sobolset', 'lhsdesign' and 'latin'
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_generatePolysFromSeedGeneratorNames
% for a full test suite.
%
% This function was written on 2021_07_08 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_07_08 by Sean Brennan, sbrennan@psu.edu
% - Created by S. Brennan
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_12 by Sean Brennan, sbrennan@psu.edu
% - renamed function from fcn_MapGen_mixedSetVoronoiTiling
% - changed to cell array input types, rather than structures (easier to
%    % use)
% 
% 2025_07_17 by Sean Brennan, sbrennan@psu.edu
% - standardized Debugging and Input checks area, Inputs area
% - made codes use MAX_NARGIN definition at top of code, narginchk
% - made plotting flag_do_plots and code consistent across all functions
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - Checks its inputs with MATLAB's own functions, not with DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The boxes and the stretches can be left out for a cell array of names
%   % too, as the header says (B023)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Works for 1 or 2 seed points, and for seed points in one line (B032)
% - Works if the generators give the same point more than once: it counts once
% - Works for boxes that are far from the origin for their size (B049)
% - Several names can also be given as a string array
% - Corrected the number of points in the header

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below. The
% names of the generators are a required input, so they are always read by
% position, never as the name of an option.
arguments
    seedGeneratorNames
    seedGeneratorRanges
    AABBs = []                % OLD positional 3rd input, kept for existing callers
    mapStretch = []           % OLD positional 4th input
    figNum = []               % OLD positional 5th input
    options.AABBs = []        % Box for each generator; [] for [0 0 1 1]
    options.MapStretch = []   % Stretch in x and y for each generator; [] for [1 1]
    options.FigNum = []       % Figure to plot in; [] for none, -1 for fast mode
end

% Several names in a string array are the same as a cell array of names
if isstring(seedGeneratorNames) && ~isscalar(seedGeneratorNames)
    seedGeneratorNames = cellstr(seedGeneratorNames);
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.
if isempty(AABBs)
    AABBs = options.AABBs;
elseif ~isempty(options.AABBs)
    error('MapGen:generatePolysFromSeedGeneratorNames:bothForms', ...
        'The boxes were given twice, by position and as AABBs=... Give them once, as AABBs=...');
end
if isempty(mapStretch)
    mapStretch = options.MapStretch;
elseif ~isempty(options.MapStretch)
    error('MapGen:generatePolysFromSeedGeneratorNames:bothForms', ...
        'The stretch was given twice, by position and as MapStretch=... Give it once, as MapStretch=...');
end
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:generatePolysFromSeedGeneratorNames:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(figNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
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
    debug_figNum = 999978; %#ok<NASGU>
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

        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the seedGeneratorNames input
        if ~iscell(seedGeneratorNames) && ~isstring(seedGeneratorNames) && ~ischar(seedGeneratorNames)
            error('MapGen:generatePolysFromSeedGeneratorNames:badSeedGeneratorNames', ...
                'seedGeneratorNames must be text, such as ''haltonset'', or a cell array of texts.');
        end

        % The other inputs must fit the names: numbers for one name given
        % as text, or a cell array with one entry for each name
        if ~fcn_INTERNAL_fitsNames(seedGeneratorNames, seedGeneratorRanges)
            error('MapGen:generatePolysFromSeedGeneratorNames:badSeedGeneratorRanges', ...
                'seedGeneratorRanges must be numbers, [low high], if seedGeneratorNames is text, or a cell array with one entry for each name.');
        end
        if ~isempty(AABBs) && ~fcn_INTERNAL_fitsNames(seedGeneratorNames, AABBs)
            error('MapGen:generatePolysFromSeedGeneratorNames:badAABBs', ...
                'AABBs must be numbers, [xmin ymin xmax ymax], if seedGeneratorNames is text, or a cell array with one entry for each name.');
        end
        if ~isempty(mapStretch) && ~fcn_INTERNAL_fitsNames(seedGeneratorNames, mapStretch)
            error('MapGen:generatePolysFromSeedGeneratorNames:badMapStretch', ...
                'MapStretch must be numbers, [x y], if seedGeneratorNames is text, or a cell array with one entry for each name.');
        end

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

totalMapStretch = [1 1];

% Convert everything to cell arrays
if ~iscell(seedGeneratorNames)
    seedGeneratorNames = {seedGeneratorNames};
    seedGeneratorRanges = {seedGeneratorRanges};
    AABBs = {AABBs};
    mapStretch = {mapStretch};
end

Ngenerators = length(seedGeneratorNames);

% If the boxes or the stretches were not given, every generator gets an
% empty one, which is filled with its default in the loop below
if isempty(AABBs)
    AABBs = cell(1,Ngenerators);
end
if isempty(mapStretch)
    mapStretch = cell(1,Ngenerators);
end

% Fill in starting values
eachGeneratorSeedPoints = cell(Ngenerators,1);
eachGeneratorPolytopes = cell(Ngenerators,1);
all_points = [];
min_xy_offset = [ inf  inf];
max_xy_offset = [-inf -inf];

% Fill in set points
for ith_generator = 1:Ngenerators
    thisAABB = AABBs{ith_generator};
    if isempty(thisAABB)
        thisAABB = [0 0 1 1];    
    end

    thisMapStretch = mapStretch{ith_generator};
    if isempty(thisMapStretch)
        thisMapStretch = [1 1];
    end

    ith_seedPointsRaw = fcn_INTERNAL_generateSetPoints(seedGeneratorNames{ith_generator}, seedGeneratorRanges{ith_generator}, thisAABB);
    eachGeneratorSeedPoints{ith_generator} = ith_seedPointsRaw.*thisMapStretch;
    all_points = [all_points; eachGeneratorSeedPoints{ith_generator}];  %#ok<AGROW>
    min_xy_offset = min(min_xy_offset,thisAABB(1:2).*[thisMapStretch(1) thisMapStretch(2)]);
    max_xy_offset = max(max_xy_offset,thisAABB(3:4).*[thisMapStretch(1) thisMapStretch(2)]);
end

% Calculate the axis-aligned bounding box for the sets
AABB_final = [min_xy_offset max_xy_offset];

% Calculate the Voronoi polytopes, % fill polytopes from tiling
[V,C] = fcn_INTERNAL_findCells(all_points, AABB_final);
polytopes = fcn_MapGen_generatePolysFromTiling(all_points,V,C, AABB_final, totalMapStretch,[], -1);

% Repeat for each generator set
if Ngenerators>1
    for ith_generator = 1:Ngenerators
        [V,C] = fcn_INTERNAL_findCells(eachGeneratorSeedPoints{ith_generator}, AABB_final);
        eachGeneratorPolytopes{ith_generator,1} = fcn_MapGen_generatePolysFromTiling(...
            eachGeneratorSeedPoints{ith_generator},V,C, AABB_final, totalMapStretch, [], -1);
    end
else
    % the result will be the same
    eachGeneratorPolytopes{1,1} = polytopes;
end
%% Plot results?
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
    axesHandle = figHandle.CurrentAxes;
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    hold(axesHandle,'on');

    % plot the polytopes
    % fcn_MapGen_OLD_plotPolytopes(polytopes,figNum,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>


    % plot the seed points for each Generator
    colorEachGenerator = zeros(Ngenerators,3);
    for ith_generator = 1:Ngenerators
        % Plot the seed points
        moved_seed_points = eachGeneratorSeedPoints{ith_generator}.*totalMapStretch;
        h_plot = plot(axesHandle,moved_seed_points(:,1),moved_seed_points(:,2),'.','Markersize',10,'DisplayName',sprintf('Seed points %.0f',ith_generator));
        colorEachGenerator(ith_generator,:) = get(h_plot,'Color');

        % Plot the polys for each generator?
        % (COMMENTED OUT BECAUSE IT LOOKS MESSY)
        if 1==0
            % fcn_MapGen_plotPolytopes(eachGeneratorPolytopes{ith_generator,1},figNum,'b',1,colorEachGenerator(ith_generator,:));
            plotFormat.LineWidth = 1;
            plotFormat.MarkerSize = 10;
            plotFormat.LineStyle = '-';
            plotFormat.Color = colorEachGenerator(ith_generator,:);
            fillFormat = [];
            h_plot = fcn_MapGen_plotPolytopes(eachGeneratorPolytopes{ith_generator,1}, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>

            % plot the means
            % (COMMENTED OUT BECAUSE THE MEANS INCLUDE MESSY POLYTOPES THAT ARE
            % NOT INSIDE CORRECT AREAS)
            NpolysThisGenerator = length(eachGeneratorPolytopes{ith_generator,1});
            temp = zeros(NpolysThisGenerator,2);
            for ith_poly = 1:NpolysThisGenerator
                temp(ith_poly,:) = eachGeneratorPolytopes{ith_generator,1}(ith_poly).mean;
            end
            plot(axesHandle,temp(:,1),temp(:,2),'o','Markersize',3,'Color',colorEachGenerator(ith_generator,:),'DisplayName',sprintf('Means %.0f',ith_generator))
        end

    end

    legend(axesHandle,'Interpreter','none');

end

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

%% fcn_INTERNAL_fitsNames
function flagFits = fcn_INTERNAL_fitsNames(seedGeneratorNames, inputValue)
% Is this input of the kind that the names ask for? For one name, given as
% text: numbers. For a cell array of names: a cell array just as long.
if iscell(seedGeneratorNames)
    flagFits = iscell(inputValue) && length(inputValue)==length(seedGeneratorNames);
else
    flagFits = isnumeric(inputValue);
end
end % Ends fcn_INTERNAL_fitsNames

%% fcn_INTERNAL_findCells
function [V, C] = fcn_INTERNAL_findCells(seedPoints, AABB)
% The Voronoi cells of the seed points. voronoin stops with an error for
% fewer than 3 different points and for points in one line, and its cells do
% not fit the points if some are repeated. It also stops, or gives wrong corners,
% for coordinates that are large for the size of the box. Then V and C are left
% empty, and fcn_MapGen_generatePolysFromTiling finds the cells itself
uniquePoints = unique(seedPoints,'rows','stable');
flagRepeated = size(uniquePoints,1)<size(seedPoints,1);
flagInOneLine = size(uniquePoints,1)<3 || rank(uniquePoints-uniquePoints(1,:))<2;
flagIsFarAway = max(abs([seedPoints(:); AABB(:)]))>1E3*min(AABB(3)-AABB(1), AABB(4)-AABB(2));
if flagRepeated || flagInOneLine || flagIsFarAway
    V = [];
    C = {};
else
    [V,C] = voronoin(seedPoints);
end
end % Ends fcn_INTERNAL_findCells

%% fcn_INTERNAL_generateSetPoints
function seedPoints = fcn_INTERNAL_generateSetPoints(name, set_range, AABB)

lower_value = AABB(1:2);
scale =  AABB(3:4) -  AABB(1:2);

switch lower(name)
    case{'haltonset'}  % pull halton set
        halton_points = haltonset(2);
        points_scrambled = scramble(halton_points,'RR2'); % scramble values

        % pick values from halton set
        low_pt = set_range(1,1);
        high_pt = set_range(1,2);

        % Produce seed points
        seedPoints = points_scrambled(low_pt:high_pt,:).*scale + lower_value;

    case{'sobolset'} % pull Sobel set
        Sobol_points = sobolset(2);
        points_scrambled = scramble(Sobol_points,'MatousekAffineOwen'); % scramble values

        % pick values from Sobol set
        low_pt = set_range(1,1);
        high_pt = set_range(1,2);

        % Produce seed points
        seedPoints = points_scrambled(low_pt:high_pt,:).*scale + lower_value;

    case{'lhsdesign', 'latin'}
        % pull latin set
        Npoints = max(set_range) - min(set_range) + 1;
        latin_points = lhsdesign(Npoints,2);

        % pick values from latin set
        seedPoints = latin_points.*scale + lower_value;

    case{'rand'}
        % pull rand set
        Npoints = max(set_range) - min(set_range) + 1;
        rand_points = rand(Npoints,2);

        % pick values from rand set
        seedPoints = rand_points.*scale + lower_value;

    case{'randn'}  % pull rand set
        Npoints = max(set_range) - min(set_range) + 1;
        rand_points = 0.15*randn(Npoints*2,1)+0.5;

        % Prevent random normal points from being outside the range. If they are, we
        % resample just those points
        flag_points_are_good = 0;
        while flag_points_are_good==0
            bad_point_indices = find(rand_points>1 | rand_points<0);
            if ~isempty(bad_point_indices)
                rand_points(bad_point_indices) = 0.15*randn(length(bad_point_indices),1)+0.5;
            else
                flag_points_are_good = 1;
            end
        end
        rand_points = [rand_points(1:Npoints,1),rand_points(Npoints+1:end,1)];
        seedPoints = rand_points.*scale + lower_value;

    otherwise
        warning('on','backtrace');
        warning('fcn_MapGen_generatePolysFromSeedGeneratorNames was given an unrecognized geenrator type: %s. An error will be thrown.', lower(name));
        error('Unknown method given');
end

end % Ends fcn_INTERNAL_generateSetPoints
