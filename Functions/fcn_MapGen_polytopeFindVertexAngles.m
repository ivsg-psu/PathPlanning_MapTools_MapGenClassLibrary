function [angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(vertices, figNum, options)
% fcn_MapGen_polytopeFindVertexAngles finds the angles, in radians, of each
% vertex relative to each other within a polytope. Note that the 1st angle
% corresponds to the 1st vertex, which is located at the 1nd point in the
% vertex list.
%
% This operation is done by doing the cross and dot products. The cross
% product determines the sign of the angle (+ or -) whereas the dot product
% determines the value. This, the angle returned is the OUTSIDE angle
% between the incoming line and the outgoing line: how far the outline turns
% at that vertex, positive to the left. For the INSIDE angle:
%     INSIDE = pi - OUTSIDE   if the vertices run counter-clockwise
%     INSIDE = pi + OUTSIDE   if they run clockwise, since the outline then
%                             turns the other way
%
% FORMAT:
%
%     [angles, unitInVectors, unitOutVectors] = fcn_MapGen_polytopeFindVertexAngles(vertices, (FigNum=figNum))
%
%     The older form, with figNum as the last input by position, still works.
%     It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     vertices: N x 2 vector of vertices, in [x y] format, with the first one
%     repeated at the end
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     angles: an Nx1 column of outside angles, from -pi to pi, one for each
%     vertex. Returns NaN if polytope is degenerate, e.g. a single repeating
%     point. Where the outline turns straight back, the angle is pi.
%
%     unitInVectors: the Nx2 matrix of unit vectors leading into each vertex
%
%     unitOutVectors: the Nx2 matrix of unit vectors leading out of each vertex
%
% DEPENDENCIES:
%
%     (none outside base MATLAB)
%
% EXAMPLES:
%
% For additional examples, see: script_test_fcn_MapGen_polytopeFindVertexAngles
%
% This function was written on 2021_08_01 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_08_01 by Sean Brennan, sbrennan@psu.edu
% - first write of the code
% 
% 2022_02_17 by Sean Brennan, sbrennan@psu.edu
% - added comment that NaN results if polytope is a single point
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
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
% - Plots by handle; layout follows the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles are found with atan2, so they are always real numbers. Rounding
%   % made many corners of exactly 90 degrees complex, and an outline that
%   % turns straight back gave 0 where it should give 180 degrees
% - The plot shows the inside angles also for vertices that run clockwise
% - Checks that the vertices are 2 columns of numbers

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block names the inputs and sets the defaults.
arguments
    vertices
    figNum = []            % OLD positional 2nd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopeFindVertexAngles:bothForms', ...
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

        % Check the vertices input. NaN is allowed: it gives NaN angles
        if ~isnumeric(vertices) || ~ismatrix(vertices) || size(vertices,2)~=2 || size(vertices,1)<2
            error('MapGen:polytopeFindVertexAngles:badVertices', ...
                'vertices must be 2 or more rows of 2 numbers, [x y], with the first row repeated at the end.');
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

% Start by defining the vectors - this is done by using sequences of
% three points to define two vectors.
Nvertices = length(vertices(:,1));
Nangles = Nvertices-1;

% Create a set of calculation vertices which are all the verticies,
% plus 2 wrap-arounds (1 is already there) so the difference
% calculations for start/end vectors are easy to represent
calculation_vertices = [vertices(end-1,:); vertices];

% Determine starting and ending vectors. Start is created from first
% points, the end is created from last 2 points
in_vectors = calculation_vertices(2:end-1,:)- calculation_vertices(1:end-2,:);
out_vectors = calculation_vertices(3:end,:)- calculation_vertices(2:end-1,:);

% Convert both to unit vectors
unitInVectors = in_vectors./(sum(in_vectors.^2,2).^0.5);
unitOutVectors   = out_vectors./(sum(out_vectors.^2,2).^0.5);

% Do the cross product, and pull out only z-component result
% cross_products = cross([unit_starting_vector zeros(Nangles,1)],[unit_ending_vector zeros(Nangles,1)]);
% cross_result = cross_products(:,3);
cross_result = fcn_INTERNAL_crossProduct(unitInVectors,unitOutVectors);

% Do the dot product
dot_products = dot(unitInVectors,unitOutVectors,2);

% Calculate the angles: the cross product is the sine of the angle, and the
% dot product is its cosine
angles = atan2(cross_result,dot_products);
angles(cross_result==0 & dot_products<0) = pi; % turns straight back: always +pi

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
    clf(figHandle);
    axesHandle = axes('Parent',figHandle);
    grid(axesHandle,'on');
    hold(axesHandle,'on');
    axis(axesHandle,'equal');

    % Plot the polytope in red
    plot(axesHandle,vertices(:,1),vertices(:,2),'r-','Linewidth',2);

    % Find size of vertices
    plotSize = max(max(vertices,[],1) - min(vertices,[],1));
    nudge = plotSize*0.01;

    % Label the vertices with their inside angles. An outline that runs
    % clockwise turns to the right in total
    turnDirection = 1;
    if sum(angles)<0
        turnDirection = -1;
    end
    for ith_angle = 1:Nangles
        ith_vertex = ith_angle;
        text(axesHandle,vertices(ith_vertex,1)+nudge,vertices(ith_vertex,2),...
            sprintf('%.0f deg',180-turnDirection*angles(ith_angle,1)*180/pi));
    end

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends function



%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% fcn_INTERNAL_crossProduct
function result = fcn_INTERNAL_crossProduct(v,w)
% Calculates the z-component of the cross product, row by row
result = v(:,1).*w(:,2)-v(:,2).*w(:,1);
end % Ends fcn_INTERNAL_crossProduct
