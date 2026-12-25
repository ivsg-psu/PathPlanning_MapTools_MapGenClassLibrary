# Demo: make a map that repeats without seams

*Script `DemoScripts/script_demo_MapGen_tileMap.m`; it shows `fcn_MapGen_generatePolysFromVoronoiAABBWithTiling`. Demo 3 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_tileMap
```
To open it at panel 5:
```
demoStartPanel = 5; script_demo_MapGen_tileMap
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | Cover a large area by repeating one small map, with no seams between the copies. | The box that will be repeated. |
| 2 of 7 | 30 seed points in one box. | These are the only points that are chosen; all the others are copies of them. |
| 3 of 7 | Copy the seed points into the eight boxes around it, then find the Voronoi cells of them all. | Around the middle box, the cells know their neighbors in the next boxes. |
| 4 of 7 | Keep only the cells of the middle box's own seeds. This is the tile. Some cells stick out of the box, and in other places the box is not filled. | The tile's outline is jagged, not square. |
| 5 of 7 (9 steps) | Place copies of the tile. What sticks out of one copy fills what is missing in the next. | Watch the jagged edges fit together as each copy is placed. |
| 6 of 7 | Compare with cells that are cut off at the box. Their copies meet in straight seams, which become long straight roads once the cells are shrunk into obstacles. | The straight lines between the copies. |
| 7 of 7 | The tile's area is 1.0000, the box's is 1.0000, so the copies leave no gaps and no overlaps. | The two areas are equal, which only a seamless tile can have. Try to find where one copy ends and the next begins without looking at the colors. |

## The idea

Cells cut off at the edge of a box do not know what comes after the edge. If the seed points are first copied into the boxes all around, the cells at the edge are shaped by the points of the next copy. The middle copy's cells then fit the next copy exactly, like floor tiles.

```matlab
tilePolytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedPoints, [0 0 1 1], [1 1]);
```

## The last panel

![The last panel of the demo: make a map that repeats without seams](../Images/DemoExplanation_tileMap_lastPanel.png)

## Try this

- Change `Nseeds = 30` to `Nseeds = 60`: the pattern gets finer, and the repeats are harder to see.
- Change `secondsPerCopy = 0.7` to `secondsPerCopy = 2`: time to look at each new edge.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_generatePolysFromVoronoiAABBWithTiling.m`.
