function polyMapStats = fcn_MapGen_statsPolytopes(polytopes, figNum, options)
% fcn_MapGen_statsPolytopes calculates key statistics for the
% polytopes
%
% FORMAT:
%
%     polyMapStats = fcn_MapGen_statsPolytopes( polytopes, (FigNum=figNum))
%
% The older form, with the figure number by position, still works. It is kept
% for existing code, and will be removed some day.
%
% INPUTS:
%
%     POLYTOPES: polytopes to analyze
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     polyMapStats: a structure whose fields contain the polytope map's
%     statistics. A summary copy is below:
%         SUMMARY STATISTICS: 
%         	 Number of polytopes: 21
%         	 Number of vertices: 110
%         
%         	 AREA METRICS:
%         	 Min_x: 0.00
%         	 Max_x: 1.00
%         	 Min_y: 0.00
%         	 Max_y: 1.00
%         	 Occupied Area: 1.00
%         	 Total Area: 1.00
%         	 Point density: 21.00
%         	 Theoretical Linear density: 4.58
%         
%         	 ANGLE METRICS:
%         	 Total number of vertices: 110.00
%         	 Average vertex angle (deg): 111.27
%         	 Std dev vertex angle (deg): 32.00
%         
%         	 LENGTH METRICS:
%         	 Average maximum radius: 0.2030
%         	 Std dev maximum radius: 0.0354
%         	 Average side length: 0.1788
%         	 Std dev side length: 0.1141
%         	 Total perimeter: 19.6705
%         
%         	 POLYTOPE ENCOUNTER METRICS:
%         	 Max similar path width (non-zero width of ratio_overlaps): 0.6043
%         	 Theoretical Linear density: 4.58
%         	 Experimental_linear_density mean/2sigma: 5.9000 +/- 1.4757
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopeFindVertexAngles
%     fcn_MapGen_plotPolytopes
%     fcn_Path_findSensorHitOnWall
%
% EXAMPLES:
%
% For additional examples, see: script_test_fcn_MapGen_statsPolytopes
%
% This function was written on 2021_07_11 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)
%

% REVISION HISTORY:
% 
% 2021_07_11 by Sean Brennan, sbrennan@psu.edu
% - first write of function
% 
% 2022_06_17 - S. Harnett
% - numerous features added to support length cost ratio prediction
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_10 by Sean Brennan, sbrennan@psu.edu
% - changed fcn_MapGen_findIntersectionOfSegments to use
%   % fcn_Path_findSensorHitOnWall instead, as the Path function is better
%   % tested/debugged and regularly updated
% - updated some variable naming
% - clean-up of comments
% 
% 2025_07_10 by Sean Brennan, sbrennan@psu.edu
% - updated header debugging and input area to fix global flags
% 
% 2025_07_17 by Sean Brennan, sbrennan@psu.edu
% - standardized Debugging and Input checks area, Inputs area
% - made codes use MAX_NARGIN definition at top of code, narginchk
% - made plotting flag_do_plots and code consistent across all functions
% - cleanup of header docstrings
% - added debugging visualization to see what is happening
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Fixed bug where a sample line that misses every polytope was counted as
%   % hitting one polytope (with ID 0). This made the function stop at random
%   % with "Unexpected results found in overlap calculations", and made the
%   % experimental linear density too high on sparse maps (B010)
% - Sample lines now stay inside the map when the map is too short to leave
%   % a margin of 2 radii at its top and bottom
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Every plotting command names its figure or axes
% - Works for polytopes with more than 20 vertices, and for polytopes
%   % without the fields radii, min_radius or mean_radius (B029)
% - Debug mode runs to its end: it used fig_for_debug, which was never set
%   % (B030)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The angles are inside angles also for polytopes whose vertices run
%   % clockwise, as some in the stored maps do (B034)
% - Stops with a clear error if there are no polytopes
% - The debug plot fits maps that are far from the origin
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - No longer needs the Mapping Toolbox: extractfield is replaced by
%   % fcn_INTERNAL_listField

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    figNum = []            % OLD positional 2nd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:statsPolytopes:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0;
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

        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the polytopes input
        fcn_MapGen_checkPolytopes(polytopes, 'statsPolytopes');

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum)
    figure(figNum);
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
if flag_do_debug
    % Prep the figure
    debugFigure = figure(debug_figNum);
    clf(debugFigure);
    debugAxes = axes('Parent',debugFigure);
    hold(debugAxes,'on');

    % Plot the input polytopes in black
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 0];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (debug_figNum)); 
    set(h_plot,'DisplayName','Input: polytopes');    

    % Set up to plot individual polytopes
    h_poly = fcn_MapGen_plotPolytopes(polytopes(1), (plotFormat), (fillFormat), (debug_figNum));
    set(h_poly,'DisplayName','current poly');    

    legend(debugAxes,'Interpreter','none','Location','best');

end

Npolys = length(polytopes);
if 0==Npolys
    error('MapGen:statsPolytopes:noPolytopes', ...
        'There are no polytopes, so there are no statistics.');
end

% Set up matrices, all_angles and all_lengths, that store in each row, the
% angles and lengths for each polytope, where each polytope is a column
% (room for at least 20 vertices per polytope, and more if one has more)
NverticesOfEach = arrayfun(@(thisPoly) size(thisPoly.vertices,1)-1, polytopes);
Nverticies_per_poly = max([20; NverticesOfEach(:)]);
NrealVertices   = 0; % Actual number of vertices
Ntotal_vertices = Npolys*Nverticies_per_poly;
all_walls_start = nan(Ntotal_vertices,3);
all_walls_end   = nan(Ntotal_vertices,3);
all_angles      = nan(Nverticies_per_poly,Npolys);
all_lengths     = nan(Nverticies_per_poly,Npolys);
all_side_count  = zeros(Npolys,1);

% Some older maps do not have all the radius fields: work out the missing
% ones from the vertices and the mean, as
% fcn_MapGen_polytopesFillFieldsFromVertices does
radiusFields = {'radii','min_radius','mean_radius'};
if ~all(isfield(polytopes,radiusFields))
    polytopesWithRadii = polytopes;
    for ith_poly = 1:Npolys
        cornersFromMean = polytopes(ith_poly).vertices(1:end-1,:) - polytopes(ith_poly).mean;
        theseRadii = sqrt(sum(cornersFromMean.^2,2));
        if ~isfield(polytopes,'radii')
            polytopesWithRadii(ith_poly).radii = theseRadii;
        end
        if ~isfield(polytopes,'min_radius')
            polytopesWithRadii(ith_poly).min_radius = min(theseRadii);
        end
        if ~isfield(polytopes,'mean_radius')
            polytopesWithRadii(ith_poly).mean_radius = mean(theseRadii);
        end
    end
    polytopes = polytopesWithRadii;
end

% Fill in values that are easily extracted
all_radii = fcn_INTERNAL_listField(polytopes,'radii');
all_x_vertices  = fcn_INTERNAL_listField(polytopes,'xv');
all_y_vertices  = fcn_INTERNAL_listField(polytopes,'yv');
all_max_radius  = fcn_INTERNAL_listField(polytopes,'max_radius');
all_min_radius  = fcn_INTERNAL_listField(polytopes,'min_radius');
all_mean_radius = fcn_INTERNAL_listField(polytopes,'mean_radius');
all_areas       = fcn_INTERNAL_listField(polytopes,'area');
all_sharpness_ratios = all_max_radius./all_min_radius;

% Update the AABB to fit vertices (make it bigger/smaller as needed)
AABB(1) = min(all_x_vertices);
AABB(2) = min(all_y_vertices);
AABB(3) = max(all_x_vertices);
AABB(4) = max(all_y_vertices);

% Loop through the polytopes to fill in:
% - angles in each polytope
% - where side "walls" start/stop
% - number of sides in the polytope
allPlottingVertices = [];
for ith_poly = 1:Npolys
    % Grab this polytope
    thisPoly = polytopes(ith_poly);

    % Show what poly we are looking at by plotting it in red
    if flag_do_debug
        % Remove previous poly from legend
        h_poly.('HandleVisibility') = 'off'; % Take previous poly off legend
        h_poly.Color = 0.8*[1 1 1]; % Dim previous poly

        % Plot the current polytope in red
        plotFormat.LineWidth = 2;
        plotFormat.MarkerSize = 10;
        plotFormat.LineStyle = '-';
        plotFormat.Color = [1 0 0];
        plotFormat.DisplayName = 'current poly';
        fillFormat = [];
        h_poly = fcn_MapGen_plotPolytopes(polytopes(ith_poly), (plotFormat), (fillFormat), (debug_figNum));
        pause(0.01);
    end
    
    % Grab the vertices
    vertices = thisPoly.vertices;
    Nvertices = length(vertices(:,1))-1;
    NrealVertices = NrealVertices + Nvertices;

    % Save for plotting?
    if 1==flag_do_plots
        allPlottingVertices = [allPlottingVertices; vertices; nan nan]; %#ok<AGROW>
    end

    % Save the start/end wall locations created by the polytope walls
    offset_row = (ith_poly-1)*Nverticies_per_poly;
    rows_to_fill = (1:Nvertices) + offset_row;
    all_walls_start(rows_to_fill,1:2) = vertices(1:end-1,:);
    all_walls_start(rows_to_fill,3) = ith_poly;
    all_walls_end(rows_to_fill,1:2) = vertices(2:end,:);
    all_walls_end(rows_to_fill,3) = ith_poly;

    % Determine number of sides. This is # vertices minus 1
    Nsides = length(vertices(:,1))-1;
    all_side_count(ith_poly,1) = Nsides;

    % Calculate the angles. The function gives outside angles, so we have to
    % subtract them from 180 degrees to get the interior angles. If the
    % vertices run clockwise, which makes the area below negative, the
    % outside angles have the opposite sign.
    [angles] = fcn_MapGen_polytopeFindVertexAngles(vertices, -1);
    fromFirst = vertices - vertices(1,:);
    signedArea = sum(fromFirst(1:end-1,1).*fromFirst(2:end,2) - fromFirst(2:end,1).*fromFirst(1:end-1,2))/2;
    if signedArea<0
        angles = -angles;
    end
    all_angles(1:Nsides,ith_poly)  = pi - angles;

    % Save lengths for use in perimeter calculations later
    all_lengths(1:Nsides,ith_poly) = thisPoly.distances;
end

% Remove the NaN values from all_walls variables
all_walls_start_no_nan = all_walls_start(~isnan(all_walls_start(:,1)),:);
all_walls_end_no_nan   = all_walls_end(~isnan(all_walls_end(:,1)),:);

% Now, reshape the angles into one column, remove the NaN values, and
% calculate means and standard deviations
angle_column = reshape(all_angles,Nverticies_per_poly*Npolys,1);
% angle_column = reshape(all_angles,1,[]); % this line is a useful alternative if the above line fails
angle_column_no_nan = angle_column(~isnan(angle_column));
average_vertex_angle = mean(angle_column_no_nan*180/pi,'omitnan');
std_vertex_angle = std(angle_column_no_nan*180/pi,'omitnan');

% Find the mean and std deviations of radii metrics
max_max_radius = max(all_max_radius,[],'all','omitnan');
average_max_radius = mean(all_max_radius,'omitnan');
average_min_radius = mean(all_min_radius,'omitnan');
average_mean_radius = mean(all_mean_radius,'omitnan');
average_radius = mean(all_radii,'omitnan');
average_sharpness = mean(all_sharpness_ratios,'omitnan');
std_max_radius = std(all_max_radius,'omitnan');
% all_mean_radii = extractfield(polytopes,'true_mean_radius');
% average_mean_radius = nanmean(all_mean_radii);

% Determine the length properties related to sides of polytopes
length_column = reshape(all_lengths,Nverticies_per_poly*Npolys,1);
% length_column = reshape(all_lengths,1,[]); % this line is a useful alternative if the above fails
length_column_no_nan = length_column(~isnan(length_column));
total_perimeter = sum(length_column_no_nan);
average_side_length = mean(length_column_no_nan,'omitnan');
std_side_length = std(length_column_no_nan,'omitnan');
average_perimeter = total_perimeter/Npolys;

% Determine the area properties of the map
occupied_area = sum(all_areas);
total_area    = (AABB(3)-AABB(1))*(AABB(4)-AABB(2));

% Determine the density properties
point_density = Npolys/total_area;
linear_density = point_density.^0.5;
Nangles = length(angle_column_no_nan(:,1));

polyMapStats.Npolys = Npolys;
polyMapStats.NtotalVertices = NrealVertices;
avg_r_D = average_max_radius*linear_density;


%% Find ratio_overlaps
% Check to see how often a line through the polytopes hits the same
% polytopes around it (e.g. the effective size of polytopes)

% Sample the map randomly, NrandomRepeats times, at different y values in
% the map. At each location, find the ratio_overlaps value and add these up
% to generate the total ratio_overlaps.
NrandomRepeats = 10;
minY = AABB(2)+2*max_max_radius; % Have to go by 2 times because the search delta_y_range goes this far below and above.
maxY = AABB(4)-2*max_max_radius;
if maxY<=minY
    % The map is too short to leave these margins: use its full height
    minY = AABB(2);
    maxY = AABB(4);
end
range_y = maxY - minY;
random_y_values_to_try = rand(NrandomRepeats,1)*range_y + minY;

delta_y_range = linspace(-max_max_radius*2,max_max_radius*2,31)';
ratio_overlaps = 0*delta_y_range;

% Loop through the y-values. A line that hits no polytopes has no polytopes
% to compare with its neighbors, so it is left out of the average.
NlinesWithHits = 0;
for ith_try = 1:NrandomRepeats
    % Find overlap for this y-case
    this_y = random_y_values_to_try(ith_try);
    this_overlap = fcn_INTERNAL_findRatioOverlaps(...
        this_y, AABB,all_walls_start_no_nan,all_walls_end_no_nan,...
        delta_y_range);

    if isempty(this_overlap)
        continue; % This line hit no polytopes
    end

    % Add up the results
    NlinesWithHits = NlinesWithHits + 1;
    ratio_overlaps = ratio_overlaps + this_overlap;
    if this_overlap(16)~=1 || this_overlap(1)~=0 || this_overlap(end)~=0
        error('Unexpected results found in overlap calculations between adjacent paths.');
    end
end

% Average results (all zeros if no line hit a polytope)
if NlinesWithHits>0
    ratio_overlaps = ratio_overlaps/NlinesWithHits;
end
ratio_overlaps_ySampling = delta_y_range;

% For debugging
if 1==0
    overlapAxes = axes('Parent',clf(figure(47474)));
    plot(overlapAxes,ratio_overlaps_ySampling,ratio_overlaps)
end

firstIndex = find(ratio_overlaps~=0,1,'first');
lastIndex = find(ratio_overlaps~=0,1,'last');
if isempty(firstIndex)
    maxSimilarPathWidth = nan; % No line hit a polytope: width is unknown
else
    maxSimilarPathWidth = delta_y_range(lastIndex) - delta_y_range(firstIndex);
end

%% Find the experimental linear density
% Samples at 10 points in y direction, evenly spaced

NdensityLines = 10;
lowestY  = AABB(2)+average_max_radius*2;
highestY = AABB(4)-average_max_radius*2;
if highestY<=lowestY
    % The map is too short to leave these margins: use its full height,
    % split into equal bands with one line in the middle of each
    bandHeight = (AABB(4)-AABB(2))/NdensityLines;
    lowestY  = AABB(2)+bandHeight/2;
    highestY = AABB(4)-bandHeight/2;
end
y_search_range = linspace(lowestY, highestY, NdensityLines)';
line_crossing_hits = fcn_INTERNAL_findLinearDensityStats(...
    y_search_range, AABB, all_walls_start_no_nan,all_walls_end_no_nan);

experimental_linear_density = line_crossing_hits;
experimental_linear_density_ySampling = y_search_range;
experimental_linear_density_mean = mean(line_crossing_hits);
experimental_linear_density_std = std(line_crossing_hits);


%% Save metrics
polyMapStats.AABB = AABB; % The axis-aligned bounding box for the polytopes
polyMapStats.min_x = AABB(1); % Minimum of all x values
polyMapStats.max_x = AABB(3); % Maximum of all x values
polyMapStats.min_y = AABB(2); % Minimum of all y values
polyMapStats.max_y = AABB(4); % Maximum of all x values
polyMapStats.occupied_area = occupied_area;   % Sum of all areas of all polytopes
polyMapStats.total_area = total_area;         % Total area within the AABB
polyMapStats.point_density = point_density;   % Number of polytopes per unit area in AABB
polyMapStats.linear_density = linear_density; % Square root of point density
polyMapStats.Nangles = Nangles; % Number of angles within polytopes
polyMapStats.average_vertex_angle = average_vertex_angle; % Average vertex angle (interior angle)
polyMapStats.std_vertex_angle = std_vertex_angle;  % Standard deviation of vertex angle
polyMapStats.angle_column_no_nan = angle_column_no_nan; % Column of all angles
polyMapStats.average_max_radius = average_max_radius; % Mean of max radius of each poly
polyMapStats.average_min_radius = average_min_radius; % Mean of min radius of each poly
polyMapStats.average_mean_radius = average_mean_radius; % Mean of mean radius of each poly
polyMapStats.average_radius = average_radius; % Average radius across all polys
polyMapStats.all_average_radius = all_mean_radius; % A column of all mean radii from each poly
polyMapStats.all_radii = all_radii; % A column of all radii from each poly
polyMapStats.average_sharpness = average_sharpness; % Average sharpness 
polyMapStats.std_max_radius = std_max_radius; % Std in max radius
polyMapStats.average_side_length = average_side_length; % Average side length
polyMapStats.std_side_length = std_side_length; % Std in side length
polyMapStats.total_perimeter = total_perimeter; % Total perimeter, e.g. sum of all side lengths
polyMapStats.avg_r_D = avg_r_D; % average_max_radius*linear_density (scalar)
polyMapStats.NtotalVertices = NrealVertices; % Total number of vertices in polys
polyMapStats.average_perimeter = average_perimeter; % Average perimeter of all polys
polyMapStats.ratio_overlaps = ratio_overlaps; % Measures similarity of paths to each other. 
polyMapStats.ratio_overlaps_ySampling = ratio_overlaps_ySampling; % The y-spacing from mean where ratio_overlaps is calculated
polyMapStats.experimental_linear_density = experimental_linear_density; % Linear density raw data
polyMapStats.experimental_linear_density_ySampling = experimental_linear_density_ySampling; % The y-spacing values for linear density
polyMapStats.experimental_linear_density_mean = experimental_linear_density_mean; % Ave number of polys encountered in straight-line pass across map in y-direction
polyMapStats.experimental_linear_density_std = experimental_linear_density_std; % Std deviation in poly count, of polys encountered in straight-line pass across map in y-direction
polyMapStats.maxSimilarPathWidth = maxSimilarPathWidth; % Maximum width wherein one y-traversal is similar to another.

if flag_do_debug
    debugFigure = figure(debug_figNum+1);
    clf(debugFigure);
    debugAxes = axes('Parent',debugFigure);
    hold(debugAxes,'on');
    scale = max(AABB(3)-AABB(1), AABB(4)-AABB(2));
    new_axis = [AABB(1)-scale/2 AABB(3)+scale/2 AABB(2)-scale/2 AABB(4)+scale/2];
    axis(debugAxes,new_axis);

    % plot the polytopes
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (debug_figNum+1));

    % plot all vertices
    plot(debugAxes,all_walls_start_no_nan(:,1),all_walls_start_no_nan(:,2),'c.','Markersize',10);

    % plot the means in black
    temp = zeros(Npolys,2);
    for ith_poly = 1:Npolys
        temp(ith_poly,:) = polytopes(ith_poly).mean;
    end
    plot(debugAxes,temp(:,1),temp(:,2),'ko','Markersize',3);

    % number the polytopes at seed points
    for ith_poly = 1:Npolys
        text_location = polytopes(ith_poly).mean;
        text(debugAxes,text_location(1,1),text_location(1,2),sprintf('%.0d',ith_poly));
    end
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

    fprintf(1,'\n\nSUMMARY STATISTICS: \n');
    fprintf(1,'\t Number of polytopes: %.0d\n',polyMapStats.Npolys);
    fprintf(1,'\t Number of vertices: %.0d\n',polyMapStats.NtotalVertices);

    fprintf(1,'\n\t AREA METRICS:\n');
    fprintf(1,'\t Min_x: %.2f\n',polyMapStats.min_x);
    fprintf(1,'\t Max_x: %.2f\n',polyMapStats.max_x);
    fprintf(1,'\t Min_y: %.2f\n',polyMapStats.min_y);
    fprintf(1,'\t Max_y: %.2f\n',polyMapStats.max_y);
    fprintf(1,'\t Occupied Area: %.2f\n',occupied_area);
    fprintf(1,'\t Total Area: %.2f\n',total_area);
    fprintf(1,'\t Point density: %.2f\n',point_density);
    fprintf(1,'\t Theoretical Linear density: %.2f\n',polyMapStats.linear_density);

    fprintf(1,'\n\t ANGLE METRICS:\n');
    fprintf(1,'\t Total number of vertices: %.2f\n',polyMapStats.Nangles);
    fprintf(1,'\t Average vertex angle (deg): %.2f\n',average_vertex_angle);
    fprintf(1,'\t Std dev vertex angle (deg): %.2f\n',std_vertex_angle);

    fprintf(1,'\n\t LENGTH METRICS:\n');
    fprintf(1,'\t Average maximum radius: %.4f\n',average_max_radius);
    fprintf(1,'\t Std dev maximum radius: %.4f\n',std_max_radius);
    fprintf(1,'\t Average side length: %.4f\n',average_side_length);
    fprintf(1,'\t Std dev side length: %.4f\n',std_side_length);
    fprintf(1,'\t Total perimeter: %.4f\n',total_perimeter);

    fprintf(1,'\n\t POLYTOPE ENCOUNTER METRICS:\n');
    fprintf(1,'\t Max similar path width (non-zero width of ratio_overlaps): %.4f\n',maxSimilarPathWidth);
    fprintf(1,'\t Theoretical Linear density: %.2f\n',polyMapStats.linear_density);
    fprintf(1,'\t Experimental_linear_density mean/2sigma: %.4f +/- %.4f\n',experimental_linear_density_mean,2*experimental_linear_density_std);

    figHandle = figure(figNum);

    axesHandle = subplot(2,3,1,'Parent',figHandle);
    axis(axesHandle,'equal');
    grid(axesHandle,'on');
    grid(axesHandle,'minor');

    % Plot polytopes
    plot(axesHandle, allPlottingVertices(:,1),allPlottingVertices(:,2),'-','Linewidth',2);
    title(axesHandle, 'Polytopes being analyzed');

    axesHandle = subplot(2,3,2,'Parent',figHandle);
    histogram(axesHandle, angle_column_no_nan*180/pi,36);
    ave_value = average_vertex_angle;
    std_value = std_vertex_angle;
    xline(axesHandle, ave_value,'g-');
    xline(axesHandle, ave_value-2*std_value,'r-');
    xline(axesHandle, ave_value+2*std_value,'r-');
    text(axesHandle, ave_value,0,'Mean','Rotation',90,'Color',[0 1 0]);
    text(axesHandle, ave_value+2*std_value,0,'+2sigma','Rotation',90,'Color',[1 0 0]);
    text(axesHandle, ave_value-2*std_value,0,'-2sigma','Rotation',90,'Color',[1 0 0]);
    xlabel(axesHandle, 'Angles (deg)');
    title(axesHandle, 'Histogram of angles');

    axesHandle = subplot(2,3,3,'Parent',figHandle);
    histogram(axesHandle, all_side_count,10);
    ave_value = mean(all_side_count,'omitnan');
    std_value = std(all_side_count,'omitnan');
    xline(axesHandle, ave_value,'g-');
    xline(axesHandle, ave_value-2*std_value,'r-');
    xline(axesHandle, ave_value+2*std_value,'r-');
    text(axesHandle, ave_value,0,'Mean','Rotation',90,'Color',[0 1 0]);
    text(axesHandle, ave_value+2*std_value,0,'+2sigma','Rotation',90,'Color',[1 0 0]);
    text(axesHandle, ave_value-2*std_value,0,'-2sigma','Rotation',90,'Color',[1 0 0]);
    xlabel(axesHandle, 'N vertices (count)');
    title(axesHandle, 'Histogram of side count');

    axesHandle = subplot(2,3,4,'Parent',figHandle);
    histogram(axesHandle, length_column_no_nan,20);
    ave_value = average_side_length;
    std_value = std_side_length;
    xline(axesHandle, ave_value,'g-');
    xline(axesHandle, ave_value-2*std_value,'r-');
    xline(axesHandle, ave_value+2*std_value,'r-');
    text(axesHandle, ave_value,0,'Mean','Rotation',90,'Color',[0 1 0]);
    text(axesHandle, ave_value+2*std_value,0,'+2sigma','Rotation',90,'Color',[1 0 0]);
    text(axesHandle, ave_value-2*std_value,0,'-2sigma','Rotation',90,'Color',[1 0 0]);
    xlabel(axesHandle, 'Side Lengths');
    title(axesHandle, 'Histogram of side length');

    axesHandle = subplot(2,3,5,'Parent',figHandle);
    histogram(axesHandle, all_max_radius,20);
    ave_value = average_max_radius;
    std_value = std_max_radius;
    xline(axesHandle, ave_value,'g-');
    xline(axesHandle, ave_value-2*std_value,'r-');
    xline(axesHandle, ave_value+2*std_value,'r-');
    text(axesHandle, ave_value,0,'Mean','Rotation',90,'Color',[0 1 0]);
    text(axesHandle, ave_value+2*std_value,0,'+2sigma','Rotation',90,'Color',[1 0 0]);
    text(axesHandle, ave_value-2*std_value,0,'-2sigma','Rotation',90,'Color',[1 0 0]);
    xlabel(axesHandle, 'Max radius [m]');
    title(axesHandle, 'Histogram of max radius');

    axesHandle = subplot(2,3,6,'Parent',figHandle);
    hold(axesHandle,'on');
    plot(axesHandle, delta_y_range,ratio_overlaps,'k-');
    xline(axesHandle, -average_max_radius,'g-');
    xline(axesHandle, average_max_radius,'g-');
    xline(axesHandle, -maxSimilarPathWidth/2,'r-');
    xline(axesHandle, maxSimilarPathWidth/2,'r-');
    text(axesHandle, -average_max_radius,0,'- Ave. Max radius','Rotation',90,'Color',[0 1 0]);
    text(axesHandle, average_max_radius,0,'+ Ave. Max radius','Rotation',90,'Color',[0 1 0]);
    text(axesHandle, -maxSimilarPathWidth/2,0,'-maxSimilarPathWidth/2,','Rotation',90,'Color',[1 0 0]);
    text(axesHandle, maxSimilarPathWidth/2,0,'maxSimilarPathWidth/2,','Rotation',90,'Color',[1 0 0]);
    xlabel(axesHandle, 'Range of deviation [m]');
    title(axesHandle, '% Similarity of polytopes hit versus range of deviation');

    if flag_do_debug
        radiiFigure = figure(debug_figNum+2);
        clf(radiiFigure);
        axesHandle = subplot(2,2,1,'Parent',radiiFigure);
        histogram(axesHandle, all_radii);
        box(axesHandle,'on');
        ave_value = mean(all_radii);
        std_value = std(all_radii);
        xline(axesHandle, ave_value,'g-');
        xline(axesHandle, ave_value-2*std_value,'r-');
        xline(axesHandle, ave_value+2*std_value,'r-');
        text(axesHandle, ave_value,0,'Mean','Rotation',90,'Color',[0 1 0]);
        text(axesHandle, ave_value+2*std_value,0,'+2sigma','Rotation',90,'Color',[1 0 0]);
        text(axesHandle, ave_value-2*std_value,0,'-2sigma','Rotation',90,'Color',[1 0 0]);
        title(axesHandle, 'Distribution of All Polytope Radii');

        axesHandle = subplot(2,2,2,'Parent',radiiFigure);
        histogram(axesHandle, all_min_radius);
        box(axesHandle,'on');
        ave_value = mean(all_min_radius);
        std_value = std(all_min_radius);
        xline(axesHandle, ave_value,'g-');
        xline(axesHandle, ave_value-2*std_value,'r-');
        xline(axesHandle, ave_value+2*std_value,'r-');
        text(axesHandle, ave_value,0,'Mean','Rotation',90,'Color',[0 1 0]);
        text(axesHandle, ave_value+2*std_value,0,'+2sigma','Rotation',90,'Color',[1 0 0]);
        text(axesHandle, ave_value-2*std_value,0,'-2sigma','Rotation',90,'Color',[1 0 0]);
        title(axesHandle, 'Distribution of Min Polytope Radii');

        axesHandle = subplot(2,2,3,'Parent',radiiFigure);
        histogram(axesHandle, all_max_radius);
        box(axesHandle,'on');
        ave_value = mean(all_max_radius);
        std_value = std(all_max_radius);
        xline(axesHandle, ave_value,'g-');
        xline(axesHandle, ave_value-2*std_value,'r-');
        xline(axesHandle, ave_value+2*std_value,'r-');
        text(axesHandle, ave_value,0,'Mean','Rotation',90,'Color',[0 1 0]);
        text(axesHandle, ave_value+2*std_value,0,'+2sigma','Rotation',90,'Color',[1 0 0]);
        text(axesHandle, ave_value-2*std_value,0,'-2sigma','Rotation',90,'Color',[1 0 0]);
        title(axesHandle, 'Distribution of Max Polytope Radii');

        axesHandle = subplot(2,2,4,'Parent',radiiFigure);
        histogram(axesHandle, all_mean_radius);
        box(axesHandle,'on');
        ave_value = mean(all_mean_radius);
        std_value = std(all_mean_radius);
        xline(axesHandle, ave_value,'g-');
        xline(axesHandle, ave_value-2*std_value,'r-');
        xline(axesHandle, ave_value+2*std_value,'r-');
        text(axesHandle, ave_value,0,'Mean','Rotation',90,'Color',[0 1 0]);
        text(axesHandle, ave_value+2*std_value,0,'+2sigma','Rotation',90,'Color',[1 0 0]);
        text(axesHandle, ave_value-2*std_value,0,'-2sigma','Rotation',90,'Color',[1 0 0]);
        title(axesHandle, 'Distribution of Mean Radius per Polytope');
    end
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends function



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function line_crossing_hits = fcn_INTERNAL_findLinearDensityStats(...
    y_search_range, AABB,walls_start,walls_end)
% Finds how many polytopes are encountered for a straight line "ray" in
% y-direction across polytopes. Results are recorded for each value in
% y_search_range

flag_do_debug = 0;
fig_for_debug = 8456;  %#ok<NASGU>

if flag_do_debug
    linesAxes = axes('Parent',clf(figure(fig_for_debug)));
    grid(linesAxes,'on');
    hold(linesAxes,'on');

    % Fill in the x and y data to plot the polytopes
    Nwalls = length(walls_start(:,1));
    polytope_plot_data_x = zeros(3*length(walls_start(:,1)),1);
    polytope_plot_data_y = zeros(3*length(walls_start(:,1)),1);
    for ith_wall = 1:Nwalls % plot each wall
        row_range = (ith_wall-1)*3 + (1:3);
        polytope_plot_data_x(row_range,1) = [walls_start(ith_wall,1); walls_end(ith_wall,1); nan];
        polytope_plot_data_y(row_range,1) = [walls_start(ith_wall,2); walls_end(ith_wall,2); nan];
    end

    % Plot polytopes
    plot(linesAxes,polytope_plot_data_x,polytope_plot_data_y,'-','Linewidth',2)
    title(linesAxes,'Polytopes being analyzed for linear density statistics');

end

line_crossing_hits = zeros(length(y_search_range(:,1)),1);
for ith_y = 1:length(y_search_range)
    this_y = y_search_range(ith_y);
    polytopes_hit = fcn_INTERNAL_findPolysCrossedAtY(...
        this_y,AABB,walls_start,walls_end);
    line_crossing_hits(ith_y,1) = length(polytopes_hit(:,1));

    if flag_do_debug
        yline(linesAxes,this_y,'r-');
        text(linesAxes,AABB(3),this_y,sprintf('%.0d hits',line_crossing_hits(ith_y,1)));
    end
end


end

%% fcn_INTERNAL_findPolysCrossedAtY
function polytopes_hit = fcn_INTERNAL_findPolysCrossedAtY(...
    y_value,AABB,walls_start,walls_end)
% Finds the polytopes that are passed through if a projection is made at a
% y-value offset. Saves the IDs of the polytopes that were hit, one per row.
% If no polytopes were hit, the result is empty (0 rows).

width = AABB(3)-AABB(1);

% Start the bisector just a little bit outside the AABB in both the low and
% high x directions.
bisector_start = [AABB(1)-0.1*width, y_value];
bisector_end = [AABB(3)+0.1*width,  y_value];

% Find which walls were hit
[~,~,walls_that_were_hit] = ...
        fcn_Path_findSensorHitOnWall(...
        walls_start(:,1:2),...   % wall start
        walls_end(:,1:2),...     % wall end
        bisector_start,...       % sensor_vector_start
        bisector_end,...         % sensor_vector_end
        (1), ...                 % (flag_search_return_type) -- 1 means ALL hits of any results,
        (0), ...                 % (flag_search_range_type)  -- 0 means only if overlapping wall/sensor, ...
        ([]),...                 % (tolerance) -- default is eps * 1000,
        (-1));                   % (figNum) -- -1 means to use "fast mode")

% Keep only unique values. The polytope ID is saved in the 3rd column of
% the walls_start array.
if ~all(isnan(walls_that_were_hit))
    polytopes_hit = unique(walls_start(walls_that_were_hit,3));
else
    polytopes_hit = zeros(0,1);
end

end % Ends fcn_INTERNAL_findPolysCrossedAtY

%% fcn_INTERNAL_findRatioOverlaps
function ratio_overlaps = fcn_INTERNAL_findRatioOverlaps(...
    midpoint_y,AABB,all_walls_start_no_nan,all_walls_end_no_nan,...
    delta_y_range)
% Given a midpoint_y value and the AABB, finds how many polytopes are hit
% at the midpoint by passing a "ray" through the AABB at the y value and
% recording each polytope index. It then searches through a delta_y_range
% and again shoots a ray value through, counting how many of the midpoint
% polytope list are still hit. This result is then saved as a ratio. Thus,
% a 100% ratio means that the ray went through exactly the same polys as
% the midpoint, whereas a 0% ratio means the ray did not encounter any
% hits. The ratio is therefore a good metric of how similar one path is to
% another adjacent path, if they are both going in the same direction but
% offset from each other. For maps to be reused at different areas, their
% ratios at different areas should be zero; otherwise, the results will be
% correlated to each other. If the midpoint line hits no polytopes, there is
% nothing to compare and the result is empty.

flag_do_debug = 0;
fig_for_debug = 999; %#ok<NASGU>

% Find which polytopes are hit at the midpoint y-value
original_polytopes_hit = fcn_INTERNAL_findPolysCrossedAtY(...
    midpoint_y,AABB,all_walls_start_no_nan,all_walls_end_no_nan);

original_num_hit = length(original_polytopes_hit);

if flag_do_debug
    midpointAxes = axes('Parent',figure(fig_for_debug));
    yline(midpointAxes,midpoint_y,...
        'k-','Linewidth',3);
end

if 0==original_num_hit
    ratio_overlaps = [];
    return;
end

ratio_overlaps = zeros(length(delta_y_range(:,1)),1);
for ith_y = 1:length(delta_y_range)
    this_y = delta_y_range(ith_y)+midpoint_y;
    new_polytopes_hit = fcn_INTERNAL_findPolysCrossedAtY(...
        this_y,AABB, all_walls_start_no_nan, all_walls_end_no_nan);
    number_overlap = sum(ismember(new_polytopes_hit,original_polytopes_hit));
    ratio_overlaps(ith_y) = number_overlap/original_num_hit;
end
end % Ends fcn_INTERNAL_findRatioOverlaps

%% fcn_INTERNAL_listField
function allValues = fcn_INTERNAL_listField(polytopes, fieldName)
% Lists the numbers that all polytopes have in one field, in one row, the
% first polytope's numbers first
valuesOfEach = cellfun(@(values) reshape(values,1,[]), {polytopes.(fieldName)}, 'UniformOutput', false);
allValues = [valuesOfEach{:}];
end % Ends fcn_INTERNAL_listField
