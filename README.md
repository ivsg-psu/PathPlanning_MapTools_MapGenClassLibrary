# PathPlanning_MapTools_MapGenClassLibrary

The class library for functions to generate new maps, started from Seth Tau's original work.
<!-- PROJECT LOGO -->
<br>
<p align="center">
  <h2 align="center">
    PathPlanning_MapTools_MapGenClassLibrary
  </h2>
  <pre align="center">
        <img src=".\Images\MapGenClass.jpg" alt="main mapgen picture" width="960" height="540">
        <!-- figcaption>Fig.1 - The typical progression of map generation.</figcaption -->
        <font size="-2">Photo by <a href="https://unsplash.com/@marjan_blan?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Marjan Blan | @marjanblan</a> on <a href="https://unsplash.com/photos/6bXvYyAYVrE?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a>
    </font>
  </pre>
</p>

<p align="left">
    The MapGen class library hosts tools to build maps useful for studying path planning, autonomy, etc. The purpose of this code is to generate, modify, and analyze maps of obstacle fields.  The obstacles are stored as polytopes in vertex representation.  For information on this procedure and its utilities please see <a href="https://etda.libraries.psu.edu/catalog/18657sat5340">Seth Tau's thesis</a> or <a href="http://gvsets.ndia-mich.org/documents/AAIR/2022/Path-Free%20Estimation%20of%20Navigation%20Distance%20using%20Obstacle%20Shape%20Statistics%20and%20Density.pdf"> this paper </a>.
    <br>
    <a href="https://github.com/ivsg-psu/ivsg_master/wiki/Path-Planning#map-tools"><strong>Explore the docs</strong></a>
    <a href="https://github.com/ivsg-psu/PathPlanning_MapTools_MapGenClassLibrary">View Demo</a>
    <a href="https://github.com/ivsg-psu/PathPlanning_MapTools_MapGenClassLibrary/issues">Report Bug</a>
    <a href="https://github.com/ivsg-psu/PathPlanning_MapTools_MapGenClassLibrary/issues">Request Feature</a>
</p>

<!-- TABLE OF CONTENTS -->
<details open="open">
  <summary><h2 style="display: inline-block">Table of Contents</h2></summary>
    <ol>
        <li>
            <a href="#about-the-project">About the Project</a>
        </li>
        <li>
        <a href="#getting-started">Getting Started</a>
        <ul>
                <li><a href="#installation">Installation</a></li>
        </ul>
        </li>
        <li><a href="structure">Repo Structure</a>
            <ul>
                <li><a href="#directories">Top-Level Directories</li>
                <li><a href="#dependencies">Dependencies</li>
            </ul>
        </li>
        <li><a href="#functions">Functions</li>
            <ul>
                <li><a href="#single-polytope-functions">Single Polytope Functions</li>
                <ul>
                    <li><a href="#fcn_mapgen_aabbiswithin">fcn_MapGen_AABBisWithin - a method to test if points are within an AABB</li>
                    <li><a href="#fcn_mapgen_plotpolytopes">fcn_MapGen_plotPolytopes - a method to plot polytope arrays</li>
                    <li><a href="#fcn_mapgen_polytopecentroidandarea">fcn_MapGen_polytopeCentroidAndArea - calculates polytope centroid and area from vertices</li>
                    <li><a href="#fcn_mapgen_polytopesfillfieldsfromvertices">fcn_MapGen_polytopesFillFieldsFromVertices - calculates polytope properties from vertices</li>
                </ul>
                <li><a href="#polytope-field-generation-functions">Polytope Field Generation Functions</li>
                <ul>
                    <li><a href="#fcn_mapgen_generatepolysfromvoronoiaabb">fcn_MapGen_generatePolysFromVoronoiAABB - a method to generate polytope fields by "manaully" bounding the Voronoi diagram</li>
                    <li><a href="#fcn_mapgen_generatepolysfromvoronoiaabbwithtiling">fcn_MapGen_generatePolysFromVoronoiAABBWithTiling - produces polytope fields that tile /li>
                    <li><a href="#fcn_mapgen_verticestiling">fcn_MapGen_verticesTiling - a method to tile points</li>
                </ul>
            </ul>
        <li><a href="#usage">Usage</a></li>
            <ul>
                <li><a href="#examples">Examples</li>
                <li><a href="#definition-of-endpoints">Definition of Endpoints</li>
            </ul>
        <li><a href="#license">License</a></li>
        <li><a href="#contact">Contact</a></li>
    </ol>
</details>

***
<!-- ABOUT THE PROJECT -->
## About The Project

The MapGen class library hosts tools to build maps useful for studying path planning, autonomy, etc. The result of these operations is usually a map representation of the expected obstacle environment, and for nearly all the mapping work in the team, maps are stored as polytopes.

Thus, a challenge when testing navigration algorithms is to generate polytope maps either from random inputs or from real data. Most of this library is coded to support random procedurally-generated map creation. As shown in Fig. 1 below, the process typically begins with user-selected seed points. These are then used to generate the Voronoi boundaries - the lines that are equidistant from other points. Next, an axis-aligned bounding box (AABB) is applied that crops the Voronoi boundaries to a specific working area. After this, the statistics for polytopes can be found (such as the mean of all verticies). These polytopes can then be used a the starter polytopes for shrinkage operations including shrinking polytopes to a particular radius, or shrinking equally from each polytope edge. The use of a procedural creation method to create obstacle maps allows the controlled re-creation of these maps across algorithms, and thereby permits analysis of map properties to discover relationships between vehicle mobility and obstacle characteristics.

The most common usage of the maps from this repository is to generate maps for use in testing path planners and path following controllers.  This repository also includes tools for modifying generated maps such as changing obstalce traversal costs, obstacle size, and obstacle size distribution.  Finally, some obstacle field analysis tools are included as well.

Note: MapGen's functions that shrink polytopes equally from each edge (the vertex skeleton method, such as fcn_MapGen_polytopeShrinkEvenly) use the [VertexSkeleton library](https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton) (functions fcn_VSkel_*), release VSkel_2026_12_26 or newer, which is installed with MapGen.

* Inputs:
  * desired number of obstalces
  * obstacle size distribution
* Outputs
  * Polytope struct array representing an obstacle field that can be plotted or passed to a path planner

<pre align="center">
    <img src=".\Images\MapGenProgression.png " alt="typical progression of map generation" width="960" height="450">
    <figcaption>Fig.1 - The typical progression of map generation.</figcaption>
    <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

***
<!-- GETTING STARTED -->
## Getting Started

To get a local copy up and running follow these simple steps.

### Installation

1. Make sure to run MATLAB R2021a or higher. Why? The demos and test scripts give options by name, such as `FigNum=3`, and MATLAB reads that way of writing since R2021a.

2. Clone the repo

   ```sh
   git clone https://github.com/ivsg-psu/PathPlanning_MapTools_MapGenClassLibrary
   ```

3. Run the main code in the root of the folder (`script_demo_MapGen.m`). The first time it runs, it downloads the latest release of each required library from GitHub (the libraries are listed in `dependencies.json`), unzips each into its own folder under ./Utilities, and adds those folders to the MATLAB path. An internet connection is needed for this first run. On later runs, or if the computer is offline, the newest release of each library already in ./Utilities is used. Note: to force the install to occur again, delete the Utilities directory and run `script_demo_MapGen` again.
4. Confirm it works! Run `script_demo_MapGen`. After the install, it opens a menu of 13 demos in its own window: click a demo, or press Enter to run the next one not yet shown. Each demo plays as panels in one figure, with buttons to pause and to step back and forward. Each is also explained, with a picture, in the Documents folder (Documentation_MapGen_DemoExplanation_&lt;topic&gt;.md). If the code works, every demo should run without errors.

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

<!-- STRUCTURE OF THE REPO -->
***

## Structure

### Directories

The following are the top level directories within the repository:
<ul>
    <li>/Data folder: Small data files used by the library, such as the test maps read by fcn_MapGen_loadTestMap.</li>
    <li>/DemoScripts folder: Demo scripts that show the functions at work; the menu that script_demo_MapGen opens runs them. They are not functions and have no test scripts. Each has an explanation file in /Documents.</li>
    <li>/Documents folder: Descriptions of the functionality and usage of the various MATLAB functions and scripts in the repository.</li>
    <li>/Functions folder: The majority of the code functionalities are implemented in this directory. All functions as well as test scripts are provided. Functions/DEPRECATED holds older functions kept for old callers.</li>
    <li>/GridMapGen folder: Functions and test scripts for grid (occupancy) maps.</li>
    <li>/GUIs folder: Scripts with a user interface, such as script_ui_manuallyDefineMapLayers.</li>
    <li>/Images folder: Images used in this README.</li>
    <li>/Installer folder: The installer function that the demo script uses to download and install the dependencies, a copy of fcn_DebugTools_autoInstallRepos from DebugTools.</li>
    <li>/OLD and /ToDo folders: Older code and code not yet finished. They are not put on the MATLAB path.</li>
    <li>/Utilities folder: Created by the installer on the first run of the demo script. Holds the dependencies, one folder per library, named by library and release date. Not part of the repo (it is in .gitignore).</li>
  <li>/testFixtures folder: This includes .mat workspace files that some test scripts use as inputs so that they can opperate on a known workspace without having to run numerous preprocessing steps and other functions.  This saves time and prevents test flaking.</li>
</ul>

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

### Dependencies

* [Errata_Tutorials_DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools) - The DebugTools repo is used for the initial automated folder setup, and by the two scripts that run all tests. The functions themselves do not need it. The repo can be found at: [https://github.com/ivsg-psu/Errata_Tutorials_DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools)

* [PathPlanning_PathTools_PathClassLibrary](https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary) - Path functions, such as fcn_Path_findSensorHitOnWall, used by many MapGen functions.

* [ivsg-psu-PathPlanning_MapTools_VertexSkeleton](https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton) - Shrinks polytopes, for fcn_MapGen_polytopeShrinkEvenly and the functions that use it.

* MATLAB's Statistics and Machine Learning Toolbox, for the seed points of most maps (such as `haltonset`) and for fcn_MapGen_polytopesShrinkToRadius (`normrnd`). It is part of MATLAB, so it is not installed by script_demo_MapGen.

The other dependencies are listed in `dependencies.json` at the repo root. DebugTools is always installed first; script_demo_MapGen installs all of them, and their own dependencies, into the Utilities folder (see <a href="#installation">Installation</a>).

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

<!-- FUNCTION DEFINITIONS -->
## Functions

### Single Polytope Functions

The following are basic functions that operate on single polytopes

#### fcn_MapGen_AABBisWithin

The function  **fcn_MapGen_AABBisWithin** checks if the points are within the given axis-aligned bounding box, AABB, returning a vector of 1' or 0's the same length as the nubmer of rows of points. Each point must be strictly within the AABB - e.g. this function returns "false" if a point is on the "wall" of the AABB.

<pre align="center">
<img src=".\Images\fcn_MapGen_isWithinAABB.png " alt="AABB example" width="420" height="315">
<figcaption>fcn_MapGen_AABBisWithin - applied over the unit square with random points.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>
***

#### fcn_MapGen_plotPolytopes

The function  **fcn_MapGen_plotPolytopes** plots a polytope array. Note: it only requires the verticies subfield to exist in order to work. For example:

```MATLAB
clear polytopes % Clear the variable
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];

% How to draw the edges
plotFormat = struct('Color',[1 0 0], 'LineStyle','-', 'LineWidth',2);

fcn_MapGen_plotPolytopes(polytopes, PlotFormat=plotFormat, FigNum=1);
```

will give the following figure

<pre align="center">
<img src=".\Images\fcn_MapGen_plotPolytopes.png " alt="plotting example" width="420" height="315">
<figcaption>fcn_MapGen_plotPolytopes - an example of plotting a polytope of three points.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>
***

#### fcn_MapGen_polytopeCentroidAndArea

The function  **fcn_MapGen_polytopeCentroidAndArea** calculates the centroid and area of a polytope, given the closed-form X and y points for the polytope vertices.

For example:

```MATLAB
% Define some points
x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];

% Call the function
[Centroid,Area] = fcn_MapGen_polytopeCentroidAndArea([x,y], FigNum=2);

```

will give the following figure

<pre align="center">
<img src=".\Images\fcn_MapGen_polytopeCentroidAndArea.png " alt="centroid and area calculation example" width="420" height="315">
<figcaption>fcn_MapGen_polytopeCentroidAndArea - an example of calculating centroid and area of a polytope.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>
***

#### fcn_MapGen_polytopesFillFieldsFromVertices

The function  **fcn_MapGen_polytopesFillFieldsFromVertices** fills in all fields of a polytope given the vertices.

For example:

```MATLAB
clear polytopes % Clear the variable
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0]; % Fill in the verticies
% Call the function to fill in all other fields
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, FigNum=3);
% Show that a new field now exists
assert(isequal(round(polytopes(1).max_radius,4),2.8284));
```

will give a structure with all the fields filled in

```sh
>> polytopes

polytopes =

  struct with fields:

       vertices: [4x2 double]
             xv: [0 4 2]
             yv: [0 2 4]
      distances: [3x1 double]
           mean: [2 2]
           area: 6
     max_radius: 2.8284
     min_radius: 2
    mean_radius: 2.2761
          radii: [3x1 double]
           cost: 0.0688
```

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>
***

### Polytope Field Generation Functions

There are several functions build to generate polytope fields.

#### fcn_MapGen_generatePolysFromVoronoiAABB

The function  **fcn_MapGen_generatePolysFromVoronoiAABB** calculates a polytope field given a set of seed points by calculating the Voronoi diagram and manually bounding it. The method's steps are illustrated by the following figure:

<pre align="center">
    <img src=".\Images\MapGenProgression.png " alt="typical progression of map generation" width="960" height="450">
    <figcaption>Fig.1 - The typical progression of map generation.</figcaption>
    <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The steps are:

1. Given a set of seed points, calculate the Voronoi boundaries.
2. Given the Vornoi boundaries, contain them by imposing an AABB, including calculating new polytopes as needed.
3. With the new polytopes, calculate the statistics.
4. Shrink the polytopes, if necessary, to produce obstacles either by shrinking to a radius, or
5. Shrink the polytopes from their edges

The following code illustrates a basic call:

```Matlab
% Demos fcn_MapGen_generatePolysFromVoronoiAABB
% and script_test_fcn_MapGen_generatePolysFromVoronoiAABB

% pull halton set
halton_points = haltonset(2); % Generate the 2-D Halton set
points_scrambled = scramble(halton_points,'RR2'); % scramble values


% pick values from halton set
Halton_range = [1 100]; % Define number of points we want (e.g 1 to 100)
low_pt = Halton_range(1,1);
high_pt = Halton_range(1,2);
seed_points = points_scrambled(low_pt:high_pt,:);
[V,C] = voronoin(seed_points); % Calculate the Voronoi diagram

AABB = [0 0 1 1]; % Define the axis-aligned bounding box
stretch = [1 1]; % Define the stretch factor on each axis

% fill polytopes from tiling, and give a figure number to show results
fcn_MapGen_generatePolysFromVoronoiAABB(seed_points, V, C, AABB, stretch, FigNum=10);
```

And it produces the following plot:

<pre align="center">
<img src=".\Images\fcn_MapGen_generatePolysFromVoronoiAABB.png " alt="AABB calculation of polytope fields" width="420" height="315">
<figcaption>fcn_MapGen_generatePolysFromVoronoiAABB - an example of calculating a polytope field constrained by an Axis-Aligned Bounding Box.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>
***

#### fcn_MapGen_generatePolysFromVoronoiAABBWithTiling

The function  **fcn_MapGen_generatePolysFromVoronoiAABBWithTiling** calculates a polytope field given a set of seed points, as in fcn_MapGen_generatePolysFromVoronoiAABB, but modifies the edge properties of the Voronoi diagram so that the map is truly tiled.

<pre align="center">
    <img src=".\Images\fcn_MapGen_generatePolysFromVoronoiAABBWithTiling.png " alt="example of polytope field tiling" width="960" height="450">
    <figcaption> Example of polytope field tiling, via fcn_MapGen_generatePolysFromVoronoiAABBWithTiling.</figcaption>
    <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The following code illustrates a basic call:

```Matlab
% Pull halton set
rng(1111);
halton_points = haltonset(2);
points_scrambled = scramble(halton_points,'RR2'); % scramble values
unit_AABB = [0 0 1 1]; % Define the axis-aligned bounding box
stretch = [1 1];

% Pick values from halton set
Npoints = 100;
Halton_range = [1 Npoints];
low_pt = Halton_range(1,1);
high_pt = Halton_range(1,2);
original_seed_points = points_scrambled(low_pt:high_pt,:);

% Call the function
polytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(original_seed_points, unit_AABB, stretch, FigNum=112);
assert(isstruct(polytopes));

```

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>
***

#### fcn_MapGen_verticesTiling

The function  **fcn_MapGen_verticesTiling** takes as an input set of Nx2 vector of points that specify a points in an area "X". The function returns a tiling of the points by repeating them but with coordinate displacements along the Axis-aligned Bounding Box (AABB), a certain tile "depth". For example, if a region "X" is specified and a tiling depth of 1 is used, this returns tiling points that make a 1-unit boundary around X, as:

```sh
    Y Y Y
    Y X Y
    Y Y Y
```

For a tiling depth of 2, then a boundary of 2 repetitions are formed around the region "X" as:

```sh
    Y Y Y Y Y
    Y Y Y Y Y
    Y Y X Y Y
    Y Y Y Y Y
```

Note: a tile depth of 0 returns simply X, the center region.

The points are ordered such that the resulting matrix is Kx2, with K = (N*(2d+1)^2), and where d is the depth. Thus a depth of 2, which produces a 5x5 tiling, will produce N*25x2 matrix. The original points are in the middle-most portion of the matrix. Specifically, the resulting tile sets, S1 to SK, are organized as follows, using the depth=1 case as an example:

```sh
    S3 S6 S9
    S2 S5 S8
    S1 S4 S7
```

Thus, S1 contains the points on rows (1..N), S2 is ((N+1)...(2N)), S3 is ((2N+1)...(3N)), etc.

Below is an example output illustrating how the center original points are tiled:

<pre align="center">
<img src=".\Images\fcn_MapGen_verticesTiling_BasicCall.png " alt="Tiling points example" width="420" height="315">
<figcaption>fcn_MapGen_verticesTiling - the basic call.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Note that the tiling does not require the points to be inside the AABB. If, for example, the center points are offset from the AABB, then the points are still tiled, resulting in points that are offset from the tiling pattern:

<pre align="center">
<img src=".\Images\fcn_MapGen_verticesTiling_OffsetPoints.png " alt="Tiling points example with offsets" width="420" height="315">
<figcaption>fcn_MapGen_verticesTiling - showing point offsets.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Here's an example with a tiling depth of 2, e.g. the number of cells that will "fence" the original points.

<pre align="center">
<img src=".\Images\fcn_MapGen_verticesTiling_DepthOf2.png " alt="Tiling points example, depth of 2" width="420" height="315">
<figcaption>fcn_MapGen_verticesTiling - a depth of 2.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

#### fcn_MapGen_generatePolysFromVoronoiAABBWithTiling

The function  **fcn_MapGen_generatePolysFromVoronoiAABBWithTiling** is similar to **fcn_MapGen_generatePolysFromVoronoiAABB** in that it calculates a polytope field given a set of seed points by calculating the Voronoi diagram and manually bounding it. However, it "bounds" the polytope by creating a tiling of seed points around the original set, using the AABB for the tiling, before generating the Voronoi diagram. This prevents edge polytopes from extending to infinity or having close-off issues. Further, the resulting polytope field has a perfect tiling. The method's steps are illustrated by the following figure:

<pre align="center">
    <img src=".\Images\fcn_MapGen_generatePolysFromVoronoiAABBWithTiling.png " alt="steps in creating a Voronio polytope field via tiling" width="960" height="450">
    <figcaption>fcn_MapGen_generatePolysFromVoronoiAABBWithTiling - creates a Voronio polytope field via tiling.</figcaption>
    <!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

The steps are:

1. Given a set of seed points, tile these to create a "border" of one copy thick around the original points
2. Calculate the Voronoi boundaries for the tiled points.
3. Extract the middle set and use these to create a polytope field.
4. Shrink the polytopes, if necessary, to produce obstacles either by shrinking to a radius, and
5. Note that the polytopes "tile", e.g. they align along their borders.

The following code illustrates a basic call:

```Matlab
%% pull halton set
halton_points = haltonset(2);
points_scrambled = scramble(halton_points,'RR2'); % scramble values

%% pick values from halton set
Halton_range = [1801 1901];
low_pt = Halton_range(1,1);
high_pt = Halton_range(1,2);
seed_points = points_scrambled(low_pt:high_pt,:);

%% fill polytopes from tiling
AABB = [0 0 1 1];
stretch = [1 1];
polytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seed_points, AABB, stretch, FigNum=1);
```

And it produces the following plot:

<pre align="center">
<img src=".\Images\fcn_MapGen_generatePolysFromVoronoiAABBWithTiling_Example.png " alt="creating a polytope field via tiling" width="420" height="315">
<figcaption>fcn_MapGen_generatePolysFromVoronoiAABBWithTiling - an example of calculating a polytope field constrained by an Axis-Aligned Bounding Box and tiling.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

This mapping method is particularly good for moving obstacles, such as a single polytope:

<pre align="center">
<img src=".\Images\testAnimated_onePoly_25Hz.gif " alt="animated single polytope" width="420" height="315">
<figcaption>A test animation of a single moving polytope, 25 Hz.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

Or many polytopes:

<pre align="center">
<img src=".\Images\testAnimated_allPoly_25Hz.gif " alt="animated many polytopes" width="420" height="315">
<figcaption>A test animation of a many moving polytopes, 25 Hz.</figcaption>
<!--font size="-2">Photo by <a href="https://unsplash.com/ko/@samuelchenard?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Samuel Chenard</a> on <a href="https://unsplash.com/photos/Bdc8uzY9EPw?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a></font -->
</pre>

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>
***

#### Basic Support Functions


`fcn_MapGen_polytopesIncreaseVertexCount.m` : Some path planners may be restricted to navigating to points that are polytope vertices.  To provide a field that gives these planners higher resolution paths, it may be desirable to have colinear vertices on polytope sides.  This function accomplishes that.

<img src=".\Images\fcn_MapGen_polytopesIncreaseVertexCount.png " alt="vertex interpolation example">

`fcn_MapGen_polytopesPredictLengthCostRatio.m` (unfinished, in Functions/SCRIPTS_comeBackLater): This is an example of a map analysis tool.  Given a field of polytopes, without planning a path, this will approximate the typical distance cost-to-go for that field.  As expected, this increases with denser fields and larger obstacles.

<img src=".\Images\fcn_MapGen_polytopesPredictLengthCostRatio.png " alt="predicted and measured length cost ratio">

`fcn_MapGen_polytopesPredictLengthCostRatioStraightPath.m` : This performs a similar analysis to what was described above, but rather than approxiting the behavior of a path planner that routes around obstacles, this approximates the cost resulting path planner that routes through all obstacles in a straight line, traversing all encountered obstacles.

<img src=".\Images\fcn_MapGen_polytopesPredictLengthCostRatioStraightPath.png " alt="predicted and measured length cost ratio for straight path">

`fcn_MapGen_polytopesPredictUnoccupancyRatio.m` : This function, given a polytope field, both before and after shrinking, will use different methods to predict linear and area unoccupancy, i.e. the amount of free length or area relative to the amount of total length or area.

<img src=".\Images\fcn_MapGen_polytopesPredictUnoccupancyRatio.png " alt="estimated occupancy ratio">

`fcn_MapGen_polytopesRadiusDistributions.m` : This function rotates polytopes about their centroids to produce a radial probability of occupation and therefore an effective polytope width, independent of position and orientation.

<img src=".\Images\fcn_MapGen_polytopesRadiusDistributions_diagram.png " alt="diagram of statistical polytope representation">

<img src=".\Images\fcn_MapGen_polytopesRadiusDistributions_plot.png " alt="plot of polytope effective depths">

`script_ui_manuallyDefineMapLayers.m` : This script starts a command line and GUI utility that allows the user to load an image of their choosing, often a satellite map, and draw potentially overlapping polytopes on this image in multiple layers.  The layers will then be flattened into a non-overlapping, convex polytope struct array.

Example drawn polytopes:

<img src=".\Images\script_ui_manuallyDefineMapLayers.png " alt="polytopes manually drawn">

Example path planned through this:

<img src=".\Images\script_ui_manuallyDefineMapLayers_path.png " alt="polytopes manually drawn and used for path planning">

`fcn_MapGen_polytopesFlattenMap.m` : This takes a potentially overlapping set of polytopes and breaks them into non-overlapping triangles to enforce convexity.  Note, polytope traversal costs will be linearlly combined.
Example overlapping polytopes:

<img src=".\Images\fcn_MapGen_polytopesFlattenMap.png " alt="overlapping polytopes on a satellite map">

Example non-overlapping but potentially convex polytopes:

<img src=".\Images\fcn_MapGen_polytopesFlattenMap_2.png " alt="non-overlapping flattened polytopes">

Example non-convex and non-overlapping triangular polytopes:

<img src=".\Images\fcn_MapGen_polytopesFlattenMap_3.png " alt="triangulated flattened polytopes">

`fcn_MapGen_polytopesExpandEvenlyForConcave.m`: can be used as an alternative to `fcn_MapGen_polytopesExpandEvenly`.  The existing function moves every edge of a convex polytope outward by the same distance, but unexpected behavior can occur with concave polytopes.  The new function uses Matlab's polyshape object and polybuffer method to create a buffer around the polytope that is robust to concave input polytopes.

![image](https://github.com/ivsg-psu/PathPlanning_MapTools_MapGenClassLibrary/assets/82562987/501b21a1-d26e-45c0-b6ce-5d08b0839f35)

`fcn_MapGen_statsConvexHullOverlapRatio.m`: can be used to calculate the area of obstacle convex hulls that overlap relative to the total area covered by obstacles.  This is useful for assessing how much obstacles protrude into concavities of other obstacles.

![image](https://github.com/user-attachments/assets/f5cefffa-9149-472b-8990-cafb9c6ee310)

`fcn_MapGen_generateVoronoiDiagramBetweenPolytopes.m`: implemented as a wrapper for MATLAB's `voronoi` function to call `voronoi` on polytope vertices.  If you're looking to create the medial axis graph, this is not the function to use.  This is useful for comparing the voronoi diagram formed from vertices to the medial axis around the obstacles.  To generate the medial axis between polytopes without these errant edges, you may wish to use the `fcn_MedialAxis_*` functions in [PathPlanning_GridFreePathPlanners_BoundedAStar](https://github.com/ivsg-psu/PathPlanning_GridFreePathPlanners_BoundedAStar)

`fcn_MapGen_isCrossingAABB.m` (an older function, kept in Functions/DEPRECATED): checks if line segments intersect the axis-aligned bounding boxes of polytopes.  This is useful for partially modifying the visibility graph by adding or removing edges while only checking for collisions with polytopes whose AABB contacts the graph edge.

`fcn_MapGen_snapInteriorPointToVertex.m` (unfinished, in Functions/SCRIPTS_comeBackLater): checks if points are interior to polytopes.  If they are, it overwrites these points with the nearest polytope vertex of the containing polytope.  This is useful when dilating polytopes such that if dilation overlaps a point of interest, that point can be moved to the outside of the polytope.  See [here ](https://github.com/ivsg-psu/PathPlanning_GridFreePathPlanners_BoundedAStar/blob/main/Functions/script_test_polytope_canyon_replan_with_dilation.m) for an example of this in use.

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

#### Core Functions

`fcn_MapGen_polytopesFillFieldsFromVertices.m` : This is the core function for this repo that creates a polytope struct from an input set of vertices.  An example of the fields in this struct is shown below:

```matlab
       vertices: [4×2 double]
         xv: [0 4 2]
         yv: [0 2 4]
  distances: [3×1 double]
       mean: [2 2]
       area: 6
 max_radius: 2.8284
 min_radius: 2
mean_radius: 2.2761
      radii: [3×1 double]
       cost: 0.9058
```

</ul>
Each of the functions has an associated test script, using the convention

```sh
script_test_fcn_fcnname
```

where fcnname is the function name as listed above.

As well, each of the functions includes a well-documented header that explains inputs and outputs. These are supported by MATLAB's help style so that one can type:

```sh
help fcn_fcnname
```

for any function to view function details.

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

<!-- USAGE EXAMPLES -->
## Usage
<!-- Use this space to show useful examples of how a project can be used.
Additional screenshots, code examples and demos work well in this space. You may
also link to more resources. -->

### Examples

1. Run the main script to set up the workspace and demonstrate main outputs, including the figures included here:

   ```sh
   script_demo_MapGen
   ```

2. After running the main script to define the included directories for utility functions, one can then navigate to the Functions directory and run any of the functions or scripts there as well. All functions for this library are found in the Functions sub-folder, and each has an associated test script. Run any of the various test scripts, such as:

   ```sh
   script_test_fcn_MapGen_plotPolytopes
   ```

For more examples, please refer to the [Documentation](https://github.com/ivsg-psu/PathPlanning_MapTools_MapGenClassLibrary/tree/main/Documents)

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE` for more information.

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

## Major release versions

This code is still in development (alpha testing)

### MapGenClass_v2026_12_26

This release fixes every bug known so far. Many returned numbers are more accurate, so some change: see "What may break".

Fixed, where a result was wrong:

* **Costs are kept.** Shrinking, expanding and other functions that reshape polytopes replaced each cost by a new random number. A polytope now keeps its cost, and the pieces of a split one get their parent's. The stored test maps 2 to 6 now come with their stored costs. The same seed, or map name, still gives the same map, costs included.
* **Maps in large coordinates**, such as UTM meters, could have wrong corners, some of them at infinity.
* **Few seed points.** Maps can be made from one or two seed points, from points in one line, and from repeated points.
* **Shrinking** (`SkeletonMethod='convex'`) works for polytopes with extra corners on a side, repeated corners, or corners listed clockwise, and for turned right angles, which stopped at random. A polytope that is not convex gives an error that names `SkeletonMethod='nonconvex'`.
* **Predictions and statistics:** fcn_MapGen_polytopesPredictUnoccupancyRatio, fcn_MapGen_polytopesRadiusDistributions (polytopes with upright sides), and average_vertex_angle in fcn_MapGen_statsPolytopes.
* **Cropping and snapping:** fcn_MapGen_verticesCropToAABB lost corners of very small or very large shapes; fcn_MapGen_AABBsnapTo and fcn_MapGen_AABBprojectVectorTo did not always choose the closest wall in a box that is not square; fcn_MapGen_polytopeFindSelfIntersections found crossings that are not there in very small outlines.
* **Grid maps:** second and higher derivatives had wrong last rows and columns, and fcn_MapGen_gridDilateOccupancyByN could fill cells that are too far away in small matrices.

Fixed, where a function stopped or left something out:

* A column list of polytopes is plotted, shrunk and expanded completely; before, only its first polytope was.
* Shrinking with `SkeletonMethod='nonconvex'` could run forever for almost symmetric obstacles with corners that point inward. It now ends with the right shape. This needs VertexSkeleton release VSkel_2026_12_26 or newer, which script_demo_MapGen installs.
* Empty maps, vanished polytopes, and polytopes without some fields, such as stored map 8, no longer stop the functions that work on maps.
* script_ui_manuallyDefineMapLayers finishes the map that was drawn.
* The older functions in Functions/DEPRECATED plot again.
* The code examples in this README run.

What's new:

* The **Mapping Toolbox** is no longer needed.
* fcn_MapGen_generatePolysFromVoronoiAABB has the option `FlagRemoveEdgePolytopes`. fcn_MapGen_generatePolysFromTiling, which held a copy of the same code, now calls it.

What may break:

* Costs, predicted free space, radius statistics and mean corner angles can differ from before, for the reasons above.
* fcn_MapGen_verticesCropToAABB stops for a corner at infinity, where it guessed before, and was mostly wrong. Use fcn_MapGen_verticesCropCellToAABB.
* fcn_MapGen_verticesRemoveInfinite is in Functions/DEPRECATED and warns, since it guesses too.
* fcn_MapGen_polytopeFindVertexSkeleton, fcn_MapGen_polytopeShrinkFromEdges and fcn_MapGen_polytopeShrinkFromEdges_fast, which were deprecated, are removed. Use fcn_MapGen_polytopeShrinkEvenly, or the VertexSkeleton library.
* One dilation multiplier without the other, a plot format such as `'rg'`, and grid maps with numbers other than 0 and 1 are errors now. Before, part of the input was ignored.
* fcn_MapGen_plotPolytopes plots nothing for the figure number -1, as the other functions do.
* `seed_point` in the maps of fcn_MapGen_generatePolysFromVoronoiAABBWithTiling holds [x y], no longer only x.

### MapGenClass_v2026_12_25b

Every function takes its options by name, none needs DebugTools any more, and shrinking uses the VertexSkeleton library, which can also shrink obstacles with corners that point inward. Nine older faults are fixed. Some old names are gone: see "What may break".

What's new:

* **New names for the five grid map functions**, so that every function of this library starts with fcn_MapGen_. **The old names are gone:** code that calls one stops with an error, and must change to the new name. The inputs and outputs are the same.

| Old name | New name |
|---|---|
| fcn_GridMapGen_generateRandomOccupancyMap | fcn_MapGen_gridGenerateRandomOccupancyMap |
| fcn_GridMapGen_dilateByN | fcn_MapGen_gridDilateByN |
| fcn_GridMapGen_dilateDerivativeByN | fcn_MapGen_gridDilateDerivativeByN |
| fcn_GridMapGen_dilateOccupancyByN | fcn_MapGen_gridDilateOccupancyByN |
| fcn_GridMapGen_dilateOccupancyStats | fcn_MapGen_gridDilateOccupancyStats |

* **The demo on growing obstacles** (script_demo_MapGen_expandObstacles) shows the vehicle and the obstacle side by side: one shrinks to a point while the other grows by the same distance, half the vehicle's diagonal, which is safe also when the vehicle spins in place.

* **Options by name.** Every function takes its options by name, such as `fcn_MapGen_AABBConvertToWalls(AABB, FigNum=3)`. The older calls, with options by position, still work.
* **The functions no longer need DebugTools:** they check their inputs with MATLAB's own functions. Two new functions help: fcn_MapGen_checkPolytopes and fcn_MapGen_plotFormatFromText.
* **Shrinking uses the VertexSkeleton library**, with a choice of method in fcn_MapGen_polytopeShrinkEvenly, fcn_MapGen_polytopesShrinkEvenly and fcn_MapGen_polytopesShrinkToGapSize. `SkeletonMethod='convex'`, the default, gives the same results as before. `SkeletonMethod='nonconvex'` also shrinks obstacles with corners that point inward; one obstacle can then become several, or none, and parent_poly_id tells which obstacle each piece came from.
* **fcn_MapGen_polytopeShrinkEvenly_FAST** still works, and warns once per MATLAB session to use fcn_VSkel_polytopeShrinkFromEdges_fast instead.

Fixed:

* **script_demo_dilateCompareDilateByNSpeeds**, in GridMapGen, runs again.
* **fcn_MapGen_polytopesShrinkToRadius** ran forever when minRadius was larger than desiredRadius, and in some other cases. It now ends, with an error if the radius cannot be reached.
* **fcn_MapGen_statsPolytopes** works for all nine stored test maps, and for polytopes with any number of corners.
* **fcn_MapGen_statsConvexHullOverlapRatio** plots three or more polytopes, and accepts a single one.
* **fcn_MapGen_verticesCropToAABB** crops correctly in boxes other than the unit square when the interior point is on or outside the box.
* **fcn_MapGen_AABBprojectVectorTo** returns the wall number also for snap type 1 with a start point inside the box.
* **fcn_MapGen_verticesTiling** accepts a single point.
* **fcn_MapGen_generatePolysFromSeedGeneratorNames** accepts a list of names without boxes and stretches.
* **fcn_MapGen_gridDilateDerivativeByN** accepts its own multipliers when they are given back to it.
* **fcn_MapGen_generatePolysFromName** uses its axis limits and axis style, which it ignored before.

What may break:

* The old names of the grid map functions (table above).
* **MapGen no longer lists the Geometry library** (GeometryClass) as one to install, since no MapGen function uses it. A repo must list every library that its own code calls in its own dependencies.json, and not count on getting one through another library.
* Wrong inputs give new error identifiers, `MapGen:<function>:bad<Input>`. Some wrong inputs that used to slip through are now refused: 3D arrays, and text or true/false in place of numbers.
* Calls of fcn_MapGen_generatePolysFromName that gave axis limits or a style now get them in the plot.

Known problems:

* fcn_MapGen_statsPolytopes gives a wrong average_vertex_angle on stored maps 2, 3, 5, 6 and 8.
* fcn_MapGen_verticesCropToAABB can lose corners in very small boxes, about 0.01 wide or less.

### MapGenClass_v2026_12_25

MapGen has 13 new demos, makes maps from any seed points, and gives obstacles the right size, center and radii in many cases where it did not. Some returned numbers change: see "What may break".

What's new:

* **13 new demos** that play as panels in one figure, chosen from a menu window: building, comparing, tiling, moving, shrinking, expanding, measuring and loading maps; sensor error; repairing outlines; paths between obstacles; overlapping obstacles; and predicting free space. They replace the older demos of the same subjects (Documents/Documentation_MapGenClassLibrary_demos.md lists what went where).
* **New functions** fcn_MapGen_demoPanels, fcn_MapGen_demoMenu and fcn_MapGen_demoIcon play the demos. They are copies from the IVSG template.
* **New function** fcn_MapGen_verticesCropCellToAABB finds the part of one seed point's Voronoi cell that is inside a box.

Fixed:

* **Maps from any seed points.** fcn_MapGen_generatePolysFromVoronoiAABB and fcn_MapGen_generatePolysFromTiling, and the functions that use them, stopped with an error for many sets of seed points, or left part of the box empty. The cells now always fill the box, also when some seed points are outside it.
* **fcn_MapGen_polytopesExpandEvenly** moves every edge outward by the whole distance. Before, it scaled the polytope: growing a 4 x 0.8 bar by 0.4 moved its long sides by only 0.08.
* **fcn_MapGen_ugvSensorErrorBubble** uses the distance and direction of each corner from the sensor, which is at (0,0). Before, it used the lengths of the obstacle's sides, so the bubbles of far obstacles were much too small.
* **fcn_MapGen_loadTestMap** gives the starts and finishes of maps 4 and 5, and the first pair of map 6, in the coordinates of the map. Before, they were far away from it.
* **fcn_MapGen_polytopesFillFieldsFromVertices and fcn_MapGen_polytopeCentroidAndArea** give the true center, and radii measured from it, also when the corners are listed clockwise. Before, the center was then the average of the corners. This also corrects the results of fcn_MapGen_polytopesExpandEvenlyForConcave, and some obstacles of the stored test maps 2, 3, 5 and 6.
* **fcn_MapGen_polytopesIncreaseVertexCount** keeps every corner of a polytope. Before, it left out many of them, which changed the shape. All fields now agree with the new vertices, no longer only xv and yv.
* **Polytopes far from the origin**, for example in UTM meters, get the right center and area. Before, rounding errors spoiled both.
* **Stored test map 1** (fcn_MapGen_loadTestMap): the centers of the 20 obstacles north of the canyon are now where the obstacles are, no longer 1.5 below them.
* **script_demo_MapGen** runs to its end.
* **fcn_MapGen_polytopesFlattenMap** works for polytopes that overlap, and without a figure number. Where polytopes overlap, their costs add up exactly.
* **fcn_MapGen_generateVoronoiDiagramBetweenPolytopes** shows its result in the figure it is given; the figure was left empty before.
* **fcn_MapGen_polytopesRadiusDistributions** works with a figure number, is about 40 times faster, and no longer writes d_eff_*.fig files. fcn_MapGen_polytopesPredictUnoccupancyRatio, which uses it, is faster too.

What may break:

* **fcn_MapGen_generateVoronoiDiagramBetweenPolytopes** no longer draws into the current figure when it is called without a figure number, unless its third output (the plot handles) is asked for. In fast mode (figure number -1) it never draws, and the third output is empty.
* The older demo scripts are gone from DemoScripts.
* **Expanded obstacles are larger.** fcn_MapGen_polytopesExpandEvenly returns larger polytopes than before, so gaps that were open may now be closed. A very sharp corner moves by much more than the distance asked for.
* **Error bubbles are different.** The bubbles of far obstacles are larger, and the fields x and y of the result hold one value per corner, no longer a square table.
* **Starts and finishes** of maps 4, 5 and 6 changed. Code that converted them itself must stop doing so.
* **Cells at the edge of a map** list the same corners, but may start at another one. Their corners are no longer rounded to 6 decimals.
* **Fewer polytopes than seed points** come back when a seed point is outside the box and no part of its cell is inside.
* **Corners listed clockwise.** The fields mean, max_radius, min_radius, mean_radius and radii of such polytopes changed (see "Fixed"). Where fcn_MapGen_polytopesFillFieldsFromVertices turns the corners around, xv, yv and distances now follow the new order too. A shape with an inward corner keeps the order it was given.
* **Added vertices are in other places.** fcn_MapGen_polytopesIncreaseVertexCount now steps along each side from its first corner, and lists each corner once. The number of vertices changes, and with it the diagram that fcn_MapGen_generateVoronoiDiagramBetweenPolytopes makes for nonconvex polytopes.

Known problem: the polytope-shrinking code here is an older copy. The maintained version is the VertexSkeleton library, [https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton](https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton).

### MapGenClass_v2026_12_24

MapGen now installs the libraries it needs, no longer stops at random on small or sparse maps, and loads its stored maps from any folder.

What's new:

* **Installs its own libraries.** DebugTools, PathClass and Geometry are listed in `dependencies.json`. script_demo_MapGen, or any repo that lists MapGen, installs the newest release of each into ./Utilities.
* **A demo menu.** The demo scripts moved from Functions to the new DemoScripts folder, and script_demo_MapGen opens with a menu of them. Demos marked "not working yet" still stop with an error.
* **Repeatable costs.** fcn_MapGen_polytopesFillFieldsFromVertices gives each polytope a random cost. The new option `'CostSeed', 5` (any whole number, 0 or larger), added after the other inputs, gives the same costs every time.
* **Test scripts** for the 9 functions that had none.

Fixed:

* **fcn_MapGen_statsPolytopes** stopped at random with "Unexpected results found in overlap calculations" on small or sparse maps. A sample line that misses every polytope was counted as hitting one; it now counts as 0.
* **fcn_MapGen_loadTestMap** found its stored maps only when MATLAB was in MapGen's own folder. It now finds them from any folder. Maps 6 and 8 can be loaded with a boundary.
* **fcn_MapGen_polytopesPredictUnoccupancyRatio, fcn_MapGen_polytopesRadiusDistributions and fcn_MapGen_polytopesPredictLengthCostRatioStraightPath** stopped with "Unrecognized field name".
* **fcn_MapGen_polytopesShrinkToGapSize** stopped when given a figure number.
* **fcn_MapGen_plotPolytopes** always plots into the figure it is given.

What may break:

* **Sparse maps give lower numbers.** The experimental linear density from fcn_MapGen_statsPolytopes, and the predictions that use it, are lower than in earlier releases on maps where some sample lines miss every polytope. On maps too short for the usual margins at the top and bottom, the lines now stay inside the map.
* **`maxSimilarPathWidth` is NaN** when no sample line hits a polytope.
* **fcn_GridMapGen_generateRandomOccupancyMap** refuses a seedMap matrix with only one column.

Known problems: script_demo_MapGen stops partway through its older demos, after the menu, with "Unrecognized function or variable 'trimmed_polytopes'". The install is finished by then, so the functions can be used.

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

<!-- CONTACT -->
## Contact

Sean Brennan - sbrennan@psu.edu

Project Link: [https://github.com/ivsg-psu/PathPlanning_MapTools_MapGenClassLibrary](https://github.com/ivsg-psu/PathPlanning_MapTools_MapGenClassLibrary)

<a href="#pathplanning_maptools_mapgenclasslibrary">Back to top</a>

<!-- MARKDOWN LINKS & IMAGES -->

<!-- https://www.markdownguide.org/basic-syntax/#reference-style-links
[contributors-shield]: https://img.shields.io/github/contributors/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.svg?style=for-the-badge
[contributors-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/graphs/contributors
[forks-shield]: https://img.shields.io/github/forks/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.svg?style=for-the-badge
[forks-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/network/members
[stars-shield]: https://img.shields.io/github/stars/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.svg?style=for-the-badge
[stars-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/stargazers
[issues-shield]: https://img.shields.io/github/issues/ivsg-psu/reFeatureExtraction_Association_PointToPointAssociationpo.svg?style=for-the-badge
[issues-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/issues
[license-shield]: https://img.shields.io/github/license/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.svg?style=for-the-badge
[license-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/blob/master/LICENSE.txt -->
