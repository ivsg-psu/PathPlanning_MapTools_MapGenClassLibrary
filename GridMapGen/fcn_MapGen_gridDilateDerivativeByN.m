function [rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
    fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, leftDilationMultiplier, rightDilationMultiplier, figNum, options)
% fcn_MapGen_gridDilateDerivativeByN  dilates a matrix by N cells
% 
% given an N-by-M inputMatrix, returns the m-th derivatives by dilating
% a 2nd order derivative appxoiamtion by n pixels.
%
% Method: performs diagonal plus off-diagonal left- and right- matrix
% multiplication of the derivative operator raised to powers of the derivativeOrder,
% thereby giving the derivative approximations at increasing powers
% 
% FORMAT:
%
%     [rowDerivative, colDerivative, leftDilationMultiplier, rightDilationMultiplier] = ...
%        fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, ...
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
%     inputMatrix: N-by-M matrix of numbers. They may be below 0
%   
%     derivativeOrder: 1 for the first derivative, 2 for the second, and so
%     on; 0 gives the matrix itself. It must be smaller than N and than M,
%     since a derivative of order k takes k+1 cells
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
%     rowDerivative: a matrix of the derivatives in the row direction. The
%     last derivativeOrder rows have no derivative of their own, since the
%     cells beyond the edge are missing: they repeat the last row that has
%
%     colDerivative: a matrix of the derivatives in the col direction, with
%     the last derivativeOrder columns in the same way
%
%     leftDilationMultiplier: the NxN left multiplier of the
%     inputMatrix to produce the fullDerivative. This is output so that,
%     if future dilations are required for the map at the same dilation
%     level, this calculation does not need to be repeated, as this
%     calculation is a significant portion of the time required for the
%     function.
%
%     rightDilationMultiplier: the MxM right multiplier of the
%     inputMatrix to produce the fullDerivative. This is output so that,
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
%     inputMatrix = rand(100,100)<0.1; % about 10 percent occupied
%     percentOccupied = fcn_MapGen_gridDilateOccupancyStats(inputMatrix, FigNum=28282);
%     derivativeOrder = 1;
%
%     % Call the function
%     [rowDerivative, colDerivative] = fcn_MapGen_gridDilateDerivativeByN(inputMatrix, derivativeOrder, FigNum=1);
%
% See the script: script_test_fcn_MapGen_gridDilateDerivativeByN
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
% -- renamed from fcn_GridMapGen_dilateDerivativeByN (W009)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - Checks its inputs with MATLAB's own functions, not with DebugTools
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Accepts its own multipliers when they are given back to it: they hold
%   % negative numbers, which the input check refused (B022)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - One multiplier without the other is always an error. Before, a left one
%   % given alone by position was ignored without a word, and so was either
%   % one in fast mode (B036)
% - For order 2 and higher, the last rows and columns were wrong, since only
%   % one row and column was replaced; for order 0, the last ones were
%   % replaced though they were right. Now as many as the order
% - An order too high for the size of the matrix is refused
% - Accepts numbers below 0, and whole-number types such as uint8

% TO DO
% -- none


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    inputMatrix
    derivativeOrder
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
    error('MapGen:gridDilateDerivativeByN:bothForms', ...
        'The left multiplier was given twice, by position and as LeftDilationMultiplier=... Give it once, as LeftDilationMultiplier=...');
end
if isempty(rightDilationMultiplier)
    rightDilationMultiplier = options.RightDilationMultiplier;
elseif ~isempty(options.RightDilationMultiplier)
    error('MapGen:gridDilateDerivativeByN:bothForms', ...
        'The right multiplier was given twice, by position and as RightDilationMultiplier=... Give it once, as RightDilationMultiplier=...');
end
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:gridDilateDerivativeByN:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end

% The multipliers go together: both, or none. This is checked in fast mode
% too, since one alone cannot be used, and would otherwise go unnoticed
if isempty(leftDilationMultiplier) ~= isempty(rightDilationMultiplier)
    if isempty(rightDilationMultiplier)
        error('MapGen:gridDilateDerivativeByN:badRightDilationMultiplier', ...
            'LeftDilationMultiplier was given, but RightDilationMultiplier was not. Give both, or none.');
    else
        error('MapGen:gridDilateDerivativeByN:badLeftDilationMultiplier', ...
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

        % Check the inputMatrix input: 2 or more rows and columns of
        % numbers (or true and false)
        if ~(isnumeric(inputMatrix) || islogical(inputMatrix)) || ~ismatrix(inputMatrix) || any(size(inputMatrix)<2) ...
                || any(isnan(inputMatrix),'all')
            error('MapGen:gridDilateDerivativeByN:badInputMatrix', ...
                'inputMatrix must have 2 or more rows and 2 or more columns of numbers, with no NaN.');
        end

        % Check the derivativeOrder input: one whole number, 0 or larger
        if ~isnumeric(derivativeOrder) || ~isscalar(derivativeOrder) || isnan(derivativeOrder) || derivativeOrder<0 || round(derivativeOrder)~=derivativeOrder
            error('MapGen:gridDilateDerivativeByN:badDerivativeOrder', ...
                'derivativeOrder must be one whole number, 0 or larger.');
        end
        if isempty(leftDilationMultiplier) && derivativeOrder>=min(size(inputMatrix))
            error('MapGen:gridDilateDerivativeByN:badDerivativeOrder', ...
                'derivativeOrder must be smaller than the number of rows, and than the number of columns, of inputMatrix.');
        end

        % Check the multipliers, if given
        % (Negative numbers are allowed: the multipliers that this function
        % calculates have them, since a derivative is a difference)
        if ~isempty(leftDilationMultiplier)
            nRows = size(inputMatrix,1);
            mColumns = size(inputMatrix,2);
            if ~(isnumeric(leftDilationMultiplier) || islogical(leftDilationMultiplier)) ...
                    || ~isequal(size(leftDilationMultiplier),[nRows nRows]) || any(isnan(leftDilationMultiplier),'all')
                error('MapGen:gridDilateDerivativeByN:badLeftDilationMultiplier', ...
                    'LeftDilationMultiplier must be a square matrix of numbers, with as many rows as inputMatrix.');
            end
            if ~(isnumeric(rightDilationMultiplier) || islogical(rightDilationMultiplier)) ...
                    || ~isequal(size(rightDilationMultiplier),[mColumns mColumns]) || any(isnan(rightDilationMultiplier),'all')
                error('MapGen:gridDilateDerivativeByN:badRightDilationMultiplier', ...
                    'RightDilationMultiplier must be a square matrix of numbers, with as many columns as inputMatrix.');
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
    [n,m] = size(inputMatrix);
    if 1==0 % Change to n==m if need speed for square matrices
    
        derivativeOperator = fcn_INTERNAL_fillOpeator(m);
        
        leftDilationMultiplier  = derivativeOperator^derivativeOrder;
        rightDilationMultiplier = leftDilationMultiplier;
    else
        leftOperator  = fcn_INTERNAL_fillOpeator(n);
        rightOperator = fcn_INTERNAL_fillOpeator(m);

        leftDilationMultiplier    = leftOperator^derivativeOrder;
        rightDilationMultiplier   = rightOperator^derivativeOrder;
    end
end

% MATLAB does not multiply matrices of whole-number types, such as uint8
if isinteger(inputMatrix)
    inputMatrix = double(inputMatrix);
end

% fullDerivative = leftDilationMultiplier*inputMatrix*rightDilationMultiplier';
rowDerivative  = leftDilationMultiplier*inputMatrix;
colDerivative  = inputMatrix*rightDilationMultiplier';

% The last columns and rows are not correct, because it is not possible to
% find a derivative there: one of order k needs the k cells that follow.
% They repeat the last column (or row) that is correct. The order is read
% from the multipliers, since they may come from an earlier call: the first
% row of a multiplier of order k has its last nonzero number in column k+1.
Ncols = size(inputMatrix,2);
colOrder = find(rightDilationMultiplier(1,:),1,'last') - 1;
if ~isempty(colOrder) && colOrder>0
    colDerivative(:,Ncols-colOrder+1:end) = repmat(colDerivative(:,Ncols-colOrder),1,colOrder);
end
Nrows = size(inputMatrix,1);
rowOrder = find(leftDilationMultiplier(1,:),1,'last') - 1;
if ~isempty(rowOrder) && rowOrder>0
    rowDerivative(Nrows-rowOrder+1:end,:) = repmat(rowDerivative(Nrows-rowOrder,:),rowOrder,1);
end



colorMin = min([rowDerivative colDerivative],[],"all");
colorMax = max([rowDerivative colDerivative],[],"all");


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

    numColors = 256;
    cmap = parula(numColors);

    axesHandle = subplot(2,2,1,'Parent',figHandle);
    colorizedImage = floor(rescale(inputMatrix,1,numColors));
    image(axesHandle,colorizedImage);
    colormap(axesHandle,cmap);
    title(axesHandle,'inputMatrix','FontSize',10);

    
    axesHandle = subplot(2,2,2,'Parent',figHandle);
    colorizedImage = fcn_INTERNAL_rescaleToColors(rowDerivative, colorMin, colorMax, numColors);
    image(axesHandle,colorizedImage);
    colormap(axesHandle,cmap);
    title(axesHandle,'rowDerivative','FontSize',10);

    axesHandle = subplot(2,2,3,'Parent',figHandle);
    colorizedImage = fcn_INTERNAL_rescaleToColors(colDerivative, colorMin, colorMax, numColors);
    image(axesHandle,colorizedImage);
    colormap(axesHandle,cmap);
    title(axesHandle,'colDerivative','FontSize',10);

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

%% fcn_INTERNAL_fillOpeator
function derivativeOperator = fcn_INTERNAL_fillOpeator(m)
derivativeOperator = -diag(ones(m,1),0) +diag(ones(m-1,1),1);

% derivativeOperator = diag(0.5*ones(m-1,1),1) -diag(0.5*ones(m-1,1),-1);

%derivativeOperator(1,1)   = -0.5;
% derivativeOperator(1,2)   =  1;
% derivativeOperator(m,m-1) = -1;
derivativeOperator(m,m)   =  0;
end % Ends fcn_INTERNAL_fillOpeator


%% fcn_INTERNAL_rescaleToColors
function rescaledToColorIntegers = fcn_INTERNAL_rescaleToColors(randomMatrixDilated, colorMin, colorMax, numColors)

colorInterval = (colorMax-colorMin)/(numColors-1); % The interval represents the "jump" between different colors
offsetRemovedMatrix = randomMatrixDilated - colorMin; % Remove the offset
countMatrix = floor(offsetRemovedMatrix./colorInterval)+1;
rescaledToColorIntegers = min(max(countMatrix,1),numColors);

end % Ends fcn_INTERNAL_rescaleToColors
