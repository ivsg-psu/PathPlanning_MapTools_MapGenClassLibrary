function [dilatedMatrix, leftDilationMultiplier, rightDilationMultiplier] = fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, varargin)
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
%        (leftDilationMultiplier), (rightDilationMultiplier), (fig_num));
% 
% INPUTS:
% 
%     occupancyMatrix: N-by-M matrix
%   
%     dilationLevel: number of cells (or pixels) to dilate by
% 
%     (optional inputs)
%
%     leftDilationMultiplier: an N-by-N matrix that is precalculated from
%     prior calls to the function, passed in to speed up the code. This
%     input supercedes any dilation level values. See outputs listed below.
%
%     rightDilationMultiplier: an M-by-M matrix that is precalculated from
%     prior calls to the function, passed in to speed up the code. This
%     input supercedes any dilation level values. See outputs listed below.
%     NOTE: both left and right multipliers must be entered for them to be
%     used. Otherwise, the matrix is recalculated.
%
%     fig_num: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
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
%     fcn_DebugTools_checkInputsToFunctions
% 
% EXAMPLES:
%
%     occupancyMatrix = rand(100,100)<0.1; % about 10 percent occupied
%     percentOccupied = fcn_MapGen_gridDilateOccupancyStats(occupancyMatrix*1.0, (28282));
%     dilationLevel = 1;
%     
%     % Call the function
%     dilatedMatrix = fcn_MapGen_gridDilateByN(occupancyMatrix, dilationLevel, (fig_num));
%
% See the script: script_test_fcn_MapGen_gridDilateByN
% for a full test suite.
% 
% This function was written on 2008_10_18 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu

% 
% REVISION HISTORY:
% 
% 2008_10_18 by Sean Brennan
% -- first write of function
% 2025_07_17 by Sean Brennan
% -- imported into MapGen library with updates to formatting
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- renamed from fcn_GridMapGen_dilateByN (W009)

% TO DO
% -- none

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the fig_num variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 5; % The largest Number of argument inputs to the function
flag_max_speed = 0;
if (nargin==MAX_NARGIN && isequal(varargin{end},-1))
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
    debug_fig_num = 999978; %#ok<NASGU>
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

        % Are there the right number of inputs?
        narginchk(2,MAX_NARGIN);

        % Check the occupancyMatrix input, must be [2+ 2+] in size
        fcn_DebugTools_checkInputsToFunctions(occupancyMatrix*1.0, 'positive_2orMorecolumn_of_numbers',[2 3]);

        % Check the dilationLevel input, must be [1 1] integer
        fcn_DebugTools_checkInputsToFunctions(dilationLevel, 'positive_1column_of_integers',[1 1]);
        
    end
end

% check variable argument mColumns
flag_calculateMultipliers = 1;
if 4 <= nargin
    temp1 = varargin{1};
    temp2 = varargin{2};
    if flag_check_inputs
        if ~isempty(temp1) && isempty(temp2)
            error('The leftDilationMultiplier is specified but rightDilationMultiplier was not. Code will not continue with just one entry.')
        end
        if ~isempty(temp2) && isempty(temp1)
            error('The rightDilationMultiplier is specified but leftDilationMultiplier was not. Code will not continue with just one entry.')
        end
    end
    if ~isempty(temp1) && ~isempty(temp2)
        leftDilationMultiplier = temp1;
        rightDilationMultiplier = temp2;
        flag_calculateMultipliers = 0;
        if flag_check_inputs
            % Check the inputs
            nRows = size(occupancyMatrix,1);
            mColumns = size(occupancyMatrix,2);
            assert(isequal(size(leftDilationMultiplier),[nRows nRows]));
            fcn_DebugTools_checkInputsToFunctions(leftDilationMultiplier, 'positive_');
            assert(isequal(size(rightDilationMultiplier),[mColumns mColumns]));
            fcn_DebugTools_checkInputsToFunctions(rightDilationMultiplier, 'positive_');

        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && (MAX_NARGIN == nargin) 
    temp = varargin{end};
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        fig_num = temp;
        figure(fig_num);
        flag_do_plots = 1;
    end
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
    figure(fig_num);

    % Display dialated on top of original by making testOccupancy
    % pixels have value of 3, dilated have values of 2, 1 otherwise
    % Then use a colormap to map 3 values to white, 2 to grey, 1 to
    % white
    image(2*(occupancyMatrix>0) + 1.0*(dilatedMatrix>0) + 1);
    colormap([1 1 1;0.5 0.5 0.5;0 0 0])
    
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



