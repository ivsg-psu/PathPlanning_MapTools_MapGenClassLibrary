# Demo: compare five ways of scattering seed points

*Script `DemoScripts/script_demo_MapGen_compareSeedPoints.m`; it shows `fcn_MapGen_generatePolysFromSeedGeneratorNames`. Demo 2 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_compareSeedPoints
```
To open it at panel 4:
```
demoStartPanel = 4; script_demo_MapGen_compareSeedPoints
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | Find which way of scattering seed points covers a map most evenly. | Every map in this demo fills this same box. |
| 2 of 5 | Each map gets 100 seed points in the same box. If all its cells were equal, each would be as large as the square shown here. | The gray square is 1% of the box. |
| 3 of 5 (5 steps) | The five maps. Orange cells are less than half the average size, blue ones more than twice. | The normal random map crowds its points in the middle, which leaves very large cells at the edges. |
| 4 of 5 | How much the cell areas vary, for each way. Shorter bars mean more even maps. | The two sets made for even spreading, Halton and Sobol, are the shortest bars. |
| 5 of 5 | In these maps, Sobol set is the most even (22%) and Normal random the least (177%). | The numbers of the random ways change with `randomSeed`; the Halton set always gives the same map. Random points clump and leave holes; Halton and Sobol points are chosen to avoid both. |

## The idea

How evenly the seed points are spread decides how alike the obstacles are in size. The spread shown here is the standard deviation of the cell areas, as a percentage of the average area. Pure random numbers are not even: by chance, some points fall close together, and other places get none.

```matlab
cells = fcn_MapGen_generatePolysFromSeedGeneratorNames('haltonset', [1 100], [0 0 1 1], [1 1]);
areaSpread = 100*std([cells.area])/mean([cells.area]);
```

## The last panel

![The last panel of the demo: compare five ways of scattering seed points](../Images/DemoExplanation_compareSeedPoints_lastPanel.png)

## Try this

- Change `Nseeds = 100` to `Nseeds = 200`: smaller cells; the order of the bars stays about the same.
- Change `secondsPerMap = 4` to `secondsPerMap = 8`: more time to look at each map.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_generatePolysFromSeedGeneratorNames.m`.
