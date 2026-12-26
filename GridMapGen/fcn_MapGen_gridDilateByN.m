function [dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, leftDilationMultiplier, rightDilationMultiplier, figNum, options)
% fcn_MapGen_gridDilateByN  dilates a matrix by N cells
% 
% given an N-by-M occupancyMatrix, returns an N-by-M dilatedMatrix which is
% occupancyMatrix dialated by n pixels. 
%
% Method: performs diagonal plus off-diagonal left- and right- matrix
% multiplication of the occupancyMatrix to powers of the dilationLevel,
% thereby causing the non-zero entries to "spread". Works as well for
% non-binary images. However, the method is not conditioned to produce
% smoothing and thus the output values grow in magnitude with dilation. The
% user, if desiring a binary output, can use the dilatedMatrix as: 
%   binaryOutput = dilatedMatrix>0;
% 
% NOTE: this is NOT true dilation. For true dilation, see the image
% processing toolbox.
% 
% FORMAT:
%
%     [dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = ...
%        fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, ...
%        (LeftDilationMultiplier=leftDilationMultiplier), ...
%        (RightDilationMultiplier=rightDilationMultiplier), ...
%        (FigNum=figNum));
%
%     The older form, with the optional inputs by position
%     (leftDilationMultiplier, rightDilationMultiplier, figNum), still
%     works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
% 
%     occupancyMatrix: N-by-M matrix
%   
%     dilationLevel: number of cells (or pixels) to dilate by
% 
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     LeftDilationMultiplier: an N-by-N matrix that is precalculated from
%     prior calls to the function, passed in to speed up the code. This
%     input supercedes any dilation level values. See outputs listed below.
%
%     RightDilationMultiplier: an M-by-M matrix that is precalculated from
%     prior calls to the function, passed in to speed up the code. This
%     input supercedes any dilation level values. See outputs listed below.
%     NOTE: both left and right multipliers must be entered, or none. One
%     alone is an error, whichever way it is given.
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
% 
%     dilatedMatrix: a matrix where all elements of occupancyMatrix>=1 have
%     been dilated outward by n pixels
%
%     leftDilationMultiplier: the NxN left multiplier of the
%     occupancyMatrix to produce the dilatedMatrix. This is output so that,
%     if future dilations are required for the map at the same dilation
%     level, this calculation does not need to be repeated, as this
%     calculation is a significant portion of the time required for the
%     function.
%
%     rightDilationMultiplier: the MxM right multiplier of the
%     occupancyMatrix to produce the dilatedMatrix. This is output so that,
%     if future dilations are required for the map at the same dilation
%     level, this calculation does not need to be repeated, as this
%     calculation is a significant portion of the time required for the
%     function.
% 
% DEPENDENCIES:
% 
%     (none outside base MATLAB)
% 
% EXAMPLES:
%
%     occupancyMatrix = rand(100,100)<0.1; % about 10 percent occupied
%     percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix, FigNum=28282);
%     dilationLevel = 1;
%
%     % Call the function
%     dilatedMatrix = fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, FigNum=1);
%
% See the script: script_test_fcn_MapGen_gridDilateByN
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
% -- renamed from fcn_GridMapGen_dilateByN (W009)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - Checks its inputs with MATLAB's own functions, not with DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - One multiplier without the other is always an error. Before, a left one
%   % given alone by position was ignored without a word, and so was either
%   % one in fast mode (B036)
% - Accepts a matrix of whole-number type, such as uint8; it stopped
% - Refuses multipliers with NaN

% TO DO
% -- none


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    occupancyMatrix
    dilationLevel
    leftDilationMultiplier = []             % OLD positional 3rd input, kept for existing callers
    rightDilationMultiplier = []            % OLD positional 4th input
    figNum = []                             % OLD positional 5th input
    options.LeftDilationMultiplier = []     % From an earlier call, for speed; [] to calculate it
    options.RightDilationMultiplier = []    % From an earlier call, for speed; [] to calculate it
    options.FigNum = []                     % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.

if isempty(leftDilationMultiplier)
    leftDilationMultiplier = options.LeftDilationMultiplier;
elseif ~isempty(options.LeftDilationMultiplier)
    error('MapGen:gridDilateByN:bothForms', ...
        'The left multiplier was given twice, by position and as LeftDilationMultiplier=... Give it once, as LeftDilationMultiplier=...');
end
if isempty(rightDilationMultiplier)
    rightDilationMultiplier = options.RightDilationMultiplier;
elseif ~isempty(options.RightDilationMultiplier)
    error('MapGen:gridDilateByN:bothForms', ...
        'The right multiplier was given twice, by position and as RightDilationMultiplier=... Give it once, as RightDilationMultiplier=...');
end
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:gridDilateByN:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end

% The multipliers go together: both, or none. This is checked in fast mode
% too, since one alone cannot be used, and would otherwise go unnoticed
if isempty(leftDilationMultiplier) ~= isempty(rightDilationMultiplier)
    if isempty(rightDilationMultiplier)
        error('MapGen:gridDilateByN:badRightDilationMultiplier', ...
            'LeftDilationMultiplier was given, but RightDilationMultiplier was not. Give both, or none.');
    else
        error('MapGen:gridDilateByN:badLeftDilationMultiplier', ...
            'RightDilationMultiplier was given, but LeftDilationMultiplier was not. Give both, or none.');
    end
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
            error('MapGen:gridDilateByN:badOccupancyMatrix', ...
                'occupancyMatrix must have 2 or more rows and 2 or more columns of numbers, 0 or larger, with no NaN.');
        end

        % Check the dilationLevel input: one whole number, 0 or larger
        if ~isnumeric(dilationLevel) || ~isscalar(dilationLevel) || isnan(dilationLevel) || dilationLevel<0 || round(dilationLevel)~=dilationLevel
            error('MapGen:gridDilateByN:badDilationLevel', ...
                'dilationLevel must be one whole number, 0 or larger.');
        end

        % Check the multipliers, if given
        if ~isempty(leftDilationMultiplier)
            nRows = size(occupancyMatrix,1);
            mColumns = size(occupancyMatrix,2);
            if ~(isnumeric(leftDilationMultiplier) || islogical(leftDilationMultiplier)) ...
                    || ~isequal(size(leftDilationMultiplier),[nRows nRows]) || ~all(leftDilationMultiplier>=0,'all')
                error('MapGen:gridDilateByN:badLeftDilationMultiplier', ...
                    'LeftDilationMultiplier must be a square matrix of numbers, 0 or larger, with as many rows as occupancyMatrix.');
            end
            if ~(isnumeric(rightDilationMultiplier) || islogical(rightDilationMultiplier)) ...
                    || ~isequal(size(rightDilationMultiplier),[mColumns mColumns]) || ~all(rightDilationMultiplier>=0,'all')
                error('MapGen:gridDilateByN:badRightDilationMultiplier', ...
                    'RightDilationMultiplier must be a square matrix of numbers, 0 or larger, with as many columns as occupancyMatrix.');
            end
        end

    end
end

% The multipliers are calculated below, unless both are given
flag_calculateMultipliers = isempty(leftDilationMultiplier) || isempty(rightDilationMultiplier);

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

% Do the multipliers need to be calculated?
if 1==flag_calculateMultipliers
    [n,m] = size(occupancyMatrix);
    if 1==0
    
        dilationOperator = fcn_INTERNAL_fillOpeator(m);
        
        leftDilationMultiplier   = dilationOperator^dilationLevel;
        rightDilationMultiplier = leftDilationMultiplier;
    else
        leftOperator  = fcn_INTERNAL_fillOpeator(n);
        rightOperator = fcn_INTERNAL_fillOpeator(m);

        leftDilationMultiplier    = leftOperator^dilationLevel;
        rightDilationMultiplier   = rightOperator^dilationLevel;
    end
end

% MATLAB does not multiply matrices of whole-number types, such as uint8
if isinteger(occupancyMatrix)
    occupancyMatrix = double(occupancyMatrix);
end

dilatedMatrix=leftDilationMultiplier*occupancyMatrix*rightDilationMultiplier;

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
    axesHandle = figHandle.CurrentAxes;
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end

    % Display dialated on top of original by making testOccupancy
    % pixels have value of 3, dilated have values of 2, 1 otherwise
    % Then use a colormap to map 3 values to white, 2 to grey, 1 to
    % white
    image(axesHandle,2*(occupancyMatrix>0) + 1.0*(dilatedMatrix>0) + 1);
    colormap(figHandle,[1 1 1;0.5 0.5 0.5;0 0 0])
    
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
% 
% % create the smoothing filters (left and right) generator (just first time)
% left_filter=diag(0.5*ones(m,1))+diag(0.25*ones(m-1,1),1)+diag(0.25*ones(m-1,1),-1);
% left_filter(1,1)=0.75;
% left_filter(m,m)=0.75;
% right_filter=diag(0.5*ones(n,1))+diag(0.25*ones(n-1,1),1)+diag(0.25*ones(n-1,1),-1);
% right_filter(1,1)=0.75;
% right_filter(n,n)=0.75;

%% fcn_INTERNAL_fillOpeator
function dilationOperator = fcn_INTERNAL_fillOpeator(m)
if 1==0
    % The following just expands in integer form. The result, however, is
    % that repeated multiplications can exponentially enlarge numerical
    % values. 
    dilationOperator = diag(ones(m,1),0) + diag(ones(m-1,1),1) + diag(ones(m-1,1),-1);
else
    dilationOperator = diag(0.5*ones(m,1))+diag(0.25*ones(m-1,1),1)+diag(0.25*ones(m-1,1),-1);
    dilationOperator(1,1)=0.75;
    dilationOperator(m,m)=0.75;
end
end % Ends fcn_INTERNAL_fillOpeator



