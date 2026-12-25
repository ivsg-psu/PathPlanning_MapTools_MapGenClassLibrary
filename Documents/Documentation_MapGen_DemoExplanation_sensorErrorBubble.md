# Demo: allow for the error of a vehicle's sensor

*Script `DemoScripts/script_demo_MapGen_sensorErrorBubble.m`; it shows `fcn_MapGen_ugvSensorError`. Demo 9 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_sensorErrorBubble
```
To open it at panel 3:
```
demoStartPanel = 3; script_demo_MapGen_sensorErrorBubble
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | Plan a safe path, although the sensor does not see exactly where the obstacles are. | The four obstacles have the same shape. |
| 2 of 6 | The vehicle measures each corner's distance (within 0.1 m) and direction. Its own position is known within 0.1 m, and its heading within 1.5 degrees. | The beams to the far obstacles are close together in angle. |
| 3 of 6 | The nearest obstacle, 6 m away. Each corner could be anywhere in its ellipse. The error is about 0.24 m. | The ellipses are nearly round: the vehicle's position error matters most here. |
| 4 of 6 | The farthest one, 42 m away, at the same scale. The error is about 1.13 m: a small error in heading moves far things more than near ones. | The ellipses are long and thin, across the line of sight: the heading error matters most here. |
| 5 of 6 | Around each obstacle, a bubble that holds all its ellipses. As long as the errors stay within the sizes given, a path outside the bubbles is safe. | The bubbles grow with distance; the obstacles do not. |
| 6 of 6 | The error grows from 0.24 m at 6 m to 1.13 m at 42 m. | The points lie almost on a straight line. As the vehicle gets closer, the bubbles shrink, so planning again on the way opens up more room. |

## The idea

A scanner measures a distance and an angle. An error in the angle moves a point sideways by the distance times that angle, so the same small error matters more far away. The function gives the error of each measured point; the smallest convex shape around all the ellipses is the bubble to plan around. (`fcn_MapGen_ugvSensorErrorBubble` makes bubbles too, but does not use the distance to the vehicle: MapGen's bug B013.)

```matlab
[errorX, errorY] = fcn_MapGen_ugvSensorError({range, angle, heading}, ...
    {0.10, 0.10, 0}, {0, 0, 1.5}, {0.2, 0.10});
```

## The last panel

![The last panel of the demo: allow for the error of a vehicle's sensor](../Images/DemoExplanation_sensorErrorBubble_lastPanel.png)

## Try this

- Change `headingError = 1.5` to `headingError = 0.2`: a good compass: the far bubbles become nearly as small as the near ones.
- Change `positionError = 0.10` to `positionError = 1`: a poor position: now all the bubbles are large.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_ugvSensorError.m`.
