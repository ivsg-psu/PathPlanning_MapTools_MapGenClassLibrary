function [ ...
DX_err, ...
DY_err, ...
DZ_err ...
] = ...
fcn_MapGen_ugvSensorError( ...
Scanning_Results, ...
Position_Uncertainty, ...
Angular_Uncertainty, ...
Laser_Uncertainty, ...
figNum, ...
options...
)
% fcn_MapGen_ugvSensorError
% calculates error in sensed locations from a UGV perspective
% 
%     Detailed description is as follows:
%     - scanning_results is a cell array, {R, beta, kappa}. Each entry is a
%     number, or a matrix with one value per received
%     lidar points or sensor scans
%         -- entry 1: R (range or distance of laser point)
%         -- entry 2: beta (scanning angle of respective laser point)
%         -- entry 3: kappa (heading of vehicle wrt Euclidian line)
%     
%     - position_uncertainty is a cell array of constants
%         -- entry 1: dx0 (uncertainty of sensor location in x direction)
%         -- entry 2: dy0 (uncertainty of sensor location in y direction)
%         -- entry 3: dz0 (uncertainty of sensor location in z direction)
%     
%     -angular_uncertainty is a cell array of constants
%         -- entry 1: domega (uncertainty of sensor pointing angle around the
%         x axis)
%         -- entry 2: dpsi (uncertainty of sensor pointing angle around the
%         y axis)
%         -- entry 3: dkappa (uncertainty of sensor pointing angle around the
%         z axis)
%     
%     -laser_uncertainty is a cell array of constants
%         -- entry 1: dbeta (uncertainty of scanning angle around x axis)
%         -- entry 2: dR (uncertainty of scanning range value)
%     
% Enter in units of meters and degrees.
%     
% This function is designed to output a 'bubble' or 'shadow' of uncertainty
% that pertains to how well a sensor on a UGV perceives the objects within
% its scanning range. The inputs to this function are primarily error values
% specified by the sensor itself, as well as the distance and scanning angles
% to the object or point (e.g. for lidar, consider one reflection from an
% emitted pulse at a given scanning angle). Error values will be defined on a
% global (map) coordinate system, not the local (sensor/vehicle) system.
%     
% - x,y,z : local coordinate system of sensor, beam origin [meters]
%     - x : direction of forward travel
%     - y : direction of sideways travel (i.e. left, right)
%     - z : altitude or distance above ground
% - X,Y,Z : global coordinate system of ground or targeted object, nadir [meters]
%     - X : intended path of travel (parallel to Euclidian distance line)
%     - Y : deviations from intended path occur along Y (for flat ground)
%     - Z : global reference to ground for altitude/height
% - omega : roll, rotation around x axis [degrees]
% - psi : pitch, rotation around y axis [degrees]
% - kappa : yaw, rotation around z axis, angle from Euclidian line to actual
%     line of travel, should include the heading uncertainty [degrees]
% - beta : scan angle from x0,y0,z0 to X0,Y0,Z0 [degrees]
% - R : range or distance from perceived object [meters]
%     
% Assumptions:
%     - flat terrain
%     - rake scanning across y axis (or y-z plane but not considering
%     elevation or angle), path of laser is parallel to y-x plane (flat)
%     - assumes that scanning frequency (scanning paths completed per second)
%     is much greater than vehicle velocity (essentially, the vehicle moves a
%     negligible distance between each return of the laser within a scan)
%     - ignoring other error sources: time offset (scanner to clock),
%     calibration offset or misalignment between sensors, possible errors in
%     the transformation (post-processing)in the local coordinate system, 
%     number, distribution, and distance of GPS reference stations, quality
%     of the GPS/INS postprocessing, correction of the relative errors
%     through block adjustment of the scan strips, etc.
% 
% *Total Error is actually magnitude error, calculated by taking the square
% root of the sum of the square of individual error values.
% 
% Ref: 
% - Baltsavias 1999 "Airborne Laser Scanning: Basic Relations and
% Formulas"
% - Baltsavias 1999 "Airborne Laser Scanning: Existing Systems and Firms and
% Other Resources"   
% 
% FORMAT:
% 
%    [ ...
%    DX_err, ...
%    DY_err, ...
%    DZ_err ...
%    ] = ...
%    fcn_MapGen_ugvSensorError( ...
%    Scanning_Results, ...
%    Position_Uncertainty, ...
%    Angular_Uncertainty, ...
%    Laser_Uncertainty, ...
%    (FigNum=figNum) ...
%    )
% 
% The older form, with the figure number by position, still works. It is kept
% for existing code, and will be removed some day.
%
% INPUTS:
% 
%     Scanning_Results: a cell array, {R, beta, kappa}, for the received
%     lidar points or sensor scans (see long description)
% 
%     Position_Uncertainty: a cell array of 3 constants defining uncertainty 
%     in the x, y, and z directions
% 
%     Angular_Uncertainty: a cell array of 3 constants defining uncertainty 
%     in the x, y, and z pointing angle (in degrees)
% 
%     Laser_Uncertainty: a cell array of 2 constants defining uncertainty in 
%     the LIDAR (see long description)
% 
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. Default is [] (no figure).
%      If set to -1, skips any input checking or debugging, no figures will
%      be generated, and sets up code to maximize speed.
% 
% 
% OUTPUTS:
% 
%     DX_err: Error in the x position
% 
%     DY_err: Error in the y position
% 
%     DZ_err: Error in the z position. Always 0: the terrain is taken as flat
% 
% 
% DEPENDENCIES:
% 
%     (none outside base MATLAB)
% 
% 
% EXAMPLES:
% 
% See the script: script_test_fcn_MapGen_ugvSensorError
% for a full test suite.
% 
% This function was written on 2021_07_07 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% 
% REVISION HISTORY:
% 
% 2021_07_07 by Sean Brennan, sbrennan@psu.edu
% - first write of function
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
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - The header says that the inputs are cell arrays, as the code needs
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - A figure number shows the points and their errors; it showed nothing

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.



% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    Scanning_Results
    Position_Uncertainty
    Angular_Uncertainty
    Laser_Uncertainty
    figNum = []            % OLD positional 5th input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:ugvSensorError:bothForms', ...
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

        % Check the Scanning_Results input
        if ~iscell(Scanning_Results) || numel(Scanning_Results)<3
            error('MapGen:ugvSensorError:badScanningResults', 'Scanning_Results must be a cell array, {R, beta, kappa}.');
        end

        % Check the Position_Uncertainty input
        if ~iscell(Position_Uncertainty) || numel(Position_Uncertainty)<2
            error('MapGen:ugvSensorError:badPositionUncertainty', 'Position_Uncertainty must be a cell array, {dx0, dy0, dz0}.');
        end

        % Check the Angular_Uncertainty input
        if ~iscell(Angular_Uncertainty) || numel(Angular_Uncertainty)<3
            error('MapGen:ugvSensorError:badAngularUncertainty', 'Angular_Uncertainty must be a cell array, {domega, dpsi, dkappa}.');
        end

        % Check the Laser_Uncertainty input
        if ~iscell(Laser_Uncertainty) || numel(Laser_Uncertainty)<2
            error('MapGen:ugvSensorError:badLaserUncertainty', 'Laser_Uncertainty must be a cell array, {dbeta, dR}.');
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




% REVISION HISTORY:
%     Nick Carder 2/15/21
%     v3  - for specific use in scripts, intended for handling vectors for use
%     in plotting
%         - equations based on simple 2D trigonometry
%         - beginning to explicitly apply assumptions for 2D flat terrain

%% Initialization and Variable Assignment

%Re-assigning variable names
R =     Scanning_Results{1};
beta =  Scanning_Results{2};
kappa = Scanning_Results{3};

dx0 =   Position_Uncertainty{1};
dy0 =   Position_Uncertainty{2};
% dz0 =   Position_Uncertainty{3};

% domega =    Angular_Uncertainty{1};
% dpsi =      Angular_Uncertainty{2};
dkappa =    Angular_Uncertainty{3};

dbeta = Laser_Uncertainty{1};
dR =    Laser_Uncertainty{2};

clear Scanning_Results Position_Uncertainty Angular_Uncertainty Laser_Uncertainty

%Initialization
% DX=[];   DY=[];   DZ=[];

%% For 3D Cases (Future Work)
%{

%% Influence of Roll (domega) 
% negligible for 2D, flat terrain

dx=0;

% dy=h*(sin(beta+domega)-sin(beta))/cos(beta);
% appoximated to:
dy = D*domega;

DX_omega = -dy*sind(kappa);
DX = [DX , DX_omega]; 

DY_omega = dy*cosd(kappa);
DY = [DY , DY_omega];

% DZ_omega = h*(1-cos(beta+domega)/cos(beta))];
% approximated to:
DZ_omega =  D*domega*tand(beta);
DZ = [DZ , DZ_omega];

%% Influence of Pitch (dpsi)
% negligible for 2D, flat terrain

dx=(-D*sind(dpsi));
% approximates to:
% dx = h*dpsi;

dy=0;

DX_psi = dx*cosd(kappa);
DX = [DX , DX_psi];

DY_psi = dx*sind(kappa);
DY = [DY , DY_psi];

DZ_psi = D*(1-cosd(dpsi));
DZ = [DZ , DZ_psi];

%}
%% Influence of Yaw (dkappa)

DX_kappa = R.*cosd(beta+dbeta+kappa+dkappa)-R.*cosd(beta+dbeta+kappa);
% DX = [DX , DX_kappa];
    
DY_kappa = R.*sind(beta+dbeta+kappa+dkappa)-R.*sind(beta+dbeta+kappa);
% DY = [DY , DY_kappa];

% DZ_kappa = 0;
% DZ = [DZ , DZ_kappa];


%% Influence of Scan Mirror Angle (dbeta)

DX_beta = R.*cosd(beta+dbeta+kappa+dkappa)-R.*cosd(beta+kappa+dkappa);
% DX = [DX , DX_beta];

DY_beta = R.*sind(beta+dbeta+kappa+dkappa)-R.*sind(beta+kappa+dkappa);
% DY = [DY , DY_beta];

% DZ_beta = h*(1 - cosd(beta + dbeta)/cosd(beta));
% approximates to:
% DZ_beta = D*dbeta*tand(beta);
% DZ = [DZ , DZ_beta];

%% Influence of Ranging (dR)

DX_R = dR*cosd(beta+dbeta+kappa+dkappa);
% DX = [DX , DX_R];

DY_R = dR*sind(beta+dbeta+kappa+dkappa);
% DY = [DY , DY_R];

% DZ_R = -dR*cosd(abs(beta));
% DZ = [DZ , DZ_R];

%% Influence of Laser Beam Origin Position (dx0, dy0, dz0)

DX_x0 = dx0*ones(size(R));
DX_y0 = zeros(size(R));
% DX_z0 = zeros(size(dx0));
% DX = [DX , DX_x0, DX_y0];

DY_x0 = zeros(size(R));
DY_y0 = dy0*ones(size(R));
% DY_z0 = zeros(size(dx0));
% DY = [DY , DY_x0, DY_y0];

% DZ_x0 = 0;
% DZ_y0 = 0;
% DZ_z0 = dz0;
% DZ = [DZ , DZ_x0, DZ_y0, DZ_z0];

%% Total Error Values

% 3D case
% DX_err=sqrt(sum(DX.^2,2));
% DY_err=sqrt(sum(DY.^2,2));
% DZ_err=sqrt(sum(DZ.^2));

% no D_omega or D_psi or Dz0 for 2D
DX_err= sqrt(DX_kappa.^2 + DX_beta.^2 + DX_R.^2 + DX_x0.^2 + DX_y0.^2);
DY_err= sqrt(DY_kappa.^2 + DY_beta.^2 + DY_R.^2 + DY_x0.^2 + DY_y0.^2);
DZ_err = 0*DX_err; % Placeholder for 3d solution

% for displaying individual error values
% DX_table=table(h, beta, kappa, DX_omega, DX_psi, DX_kappa, DX_beta, DX_R, DX_x0, DX_y0, DX_z0);
% DY_table=table(h, beta, kappa, DY_omega, DY_psi, DY_kappa, DY_beta, DY_R, DY_x0, DY_y0, DY_z0);
% DZ_table=table(h, beta, kappa, DZ_omega, DZ_psi, DZ_kappa, DZ_beta, DZ_R, DZ_x0, DZ_y0, DZ_z0);

% 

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
    % Where the points are, seen from the sensor at (0,0), and their errors
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes('Parent',figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    pointX = (R.*cosd(beta+kappa)).*ones(size(DX_err));
    pointY = (R.*sind(beta+kappa)).*ones(size(DX_err));
    errorbar(axesHandle, pointX(:), pointY(:), DY_err(:), DY_err(:), DX_err(:), DX_err(:), 'b.', 'DisplayName', 'points, with their errors in x and y');
    plot(axesHandle, 0, 0, 'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'sensor');
    axis(axesHandle,'equal');
    xlabel(axesHandle,'x');
    ylabel(axesHandle,'y');
    legend(axesHandle);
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


