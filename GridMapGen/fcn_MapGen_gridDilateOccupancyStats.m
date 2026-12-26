function percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, figNum, options)
% fcn_MapGen_gridDilateOccupancyStats  calculates percentage occupancy,
% namely the percentage of pixels greater than or equal to 1 (occupied). 
% 
% FORMAT:
%
%     percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, (FigNum=figNum))
%
%     The older form, with the figure number by position, still works. It is
%     kept for existing code, and will be removed some day.
%
% INPUTS:
% 
%     occupancyMatrix: N-by-M matrix
% 
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
% 
%     percentOccupied: a 1x1 scalar between 0 and 1 representing percentage
%     of elements in the occupancyMatrix that are greater than or equal to
%     1
% 
% DEPENDENCIES:
% 
%     (none outside base MATLAB)
% 
% EXAMPLES:
%
%      % Example: Generates about 50% occupied
%      occupancyMatrix = rand(100,100);
%      percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix)
%
% See the script: script_test_fcn_MapGen_gridDilateOccupancyStats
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
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- renamed from fcn_GridMapGen_dilateOccupancyStats (W009)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - Checks its inputs with MATLAB's own functions, not with DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The plot shows the pixels that are counted, those of 1 or larger. It
%   % showed every pixel larger than 0 as occupied

% TO DO
% -- none


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    occupancyMatrix
    figNum = []            % OLD positional 2nd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:gridDilateOccupancyStats:bothForms', ...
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

        % Check the occupancyMatrix input: 2 or more rows and columns of
        % numbers (or true and false), 0 or larger
        if ~(isnumeric(occupancyMatrix) || islogical(occupancyMatrix)) || ~ismatrix(occupancyMatrix) || any(size(occupancyMatrix)<2) ...
                || any(isnan(occupancyMatrix),'all') || any(occupancyMatrix<0,'all')
            error('MapGen:gridDilateOccupancyStats:badOccupancyMatrix', ...
                'occupancyMatrix must have 2 or more rows and 2 or more columns of numbers, 0 or larger, with no NaN.');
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
%See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

% Both methods are about the same, in timing. See notes below
if 1==0
    % Takes 0.056462 milliseconds per run, on average of 100 repeats
    totalElements = numel(occupancyMatrix);
    occupiedElements = sum(occupancyMatrix>=1,'all');
    percentOccupied = occupiedElements/totalElements;
else
    % Takes 0.056518 milliseconds per run, on average of 100 repeats
    [n,m] = size(occupancyMatrix);
    percentOccupied = sum(sum(occupancyMatrix>=1))/(n*m);
end


% If all are 1's and 0's, can use this instead (faster)
% percentOccupied = sum(sum(matrix))/(n*m);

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
    fprintf(1,'Percent occupancy: %.2f %%\n',percentOccupied*100);

    figHandle = figure(figNum);
    axesHandle = figHandle.CurrentAxes;
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end

    % Display the occupied pixels, those that are counted above, with a
    % value of 2, and the others with 1. The colormap turns 2 into black, and
    % 1 into white
    image(axesHandle,(occupancyMatrix>=1) + 1);
    colormap(figHandle,[1 1 1; 0 0 0])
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




