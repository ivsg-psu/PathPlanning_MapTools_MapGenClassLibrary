function shrunkPolytope = fcn_MapGen_polytopeShrinkToRadius(shrinker, newRadius, figNum, options)
% fcn_MapGen_polytopeShrinkToRadius shrinks one polytope to achieve the
% specified maximum radius. The vertices are all porportionally pulled
% toward the centroid location such that the new maximum radius matches the
% specified maximum radius.
%
% FORMAT:
%     shrunkPolytope = fcn_MapGen_polytopeShrinkToRadius(shrinker, newRadius, (FigNum=figNum))
%
%     The older form, with figNum as the last input by position, still works.
%     It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     shrinker: original polytope with same fields as shrunkPolytopes
%     below
%
%     newRadius: desired polytope radius
%     
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     shrunkPolytope: a polytope structure containing the shrunken input
%     polytope. It keeps its cost and its parent_poly_id
%   
% DEPENDENCIES:
% 
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopesFillFieldsFromVertices
%     fcn_MapGen_plotPolytopes
% 
% EXAMPLES:
%      
% For additional examples, see: script_test_fcn_MapGen_polytopeShrinkToRadius
%
% This function was written on 2019_08_29 by Seth Tau
% Questions or comments? sat5340@psu.edu 
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021-06-08 by Sean Brennan, sbrennan@psu.edu
% - revised function to prep for MapGen class 
% - added plotting option
% - added comments, added debugging option
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% - fixed call to fcn_MapGen_polytopesFillFieldsFromVertices
% 
% 2025_07_16 by Sean Brennan, sbrennan@psu.edu
% - cleaned up documentation and typos
% - removed tolerance input as it wasn't being used
% - turned on fast mode for all internal calls to external functions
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
% - The figure number can be given by name, FigNum=3; the older form still
%   % works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Plots by handle; layout follows the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The obstacle keeps its cost (B040, fixed in
%   % fcn_MapGen_polytopesFillFieldsFromVertices)

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Vectorize the for loop if possible
% - check inputs are positive numbers where appropriate (e.g. make a
%    % "positive number" chec


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    shrinker
    newRadius
    figNum = []            % OLD positional 3rd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopeShrinkToRadius:bothForms', ...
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

        % Check the shrinker input
        fcn_MapGen_checkPolytopes(shrinker, 'polytopeShrinkToRadius');

        % Check the newRadius input: 1 number, zero or more
        if ~isnumeric(newRadius) || ~isscalar(newRadius) || isnan(newRadius) || any(newRadius<0)
            error('MapGen:polytopeShrinkToRadius:badNewRadius', ...
                'newRadius must be 1 number that is zero or more.');
        end

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum)
    flag_do_plots = 1;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Initialize the result:
shrunkPolytope = shrinker;

% pull values
vertices = shrinker.vertices;
centroid = shrinker.mean;
rad = shrinker.max_radius;

% determine scale factor
scale = newRadius/rad;

% calculation error can sometimes make the scale greater than 1, so if we
% are doing shrinking, check that actual shrinking is happening!
if scale < 1 
    % find new vertices
    new_vert = centroid + scale*(vertices-centroid);
    shrunkPolytope.vertices = new_vert;
end

% fill in other fields from the vertices field
shrunkPolytope = fcn_MapGen_polytopesFillFieldsFromVertices(shrunkPolytope, [], -1);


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
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    hold(axesHandle,'on');
    
    % Plot the cetroid in black
    plot(axesHandle,centroid(:,1),centroid(:,2),'ko','Markersize',10);
    
    % Plot the input shrinker in red
    % fcn_MapGen_plotPolytopes(shrinker,figNum,'r',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(shrinker, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>
    
    % plot the output polytope in blue
    % fcn_MapGen_OLD_plotPolytopes(shrunkPolytope,figNum,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(shrunkPolytope, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file); 
end

end % Ends function




