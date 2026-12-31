# Repulsive Curves for Java

This library is a Java port of [the original C++ implementation](https://github.com/ythea/repulsive-curves) of
[Repulsive Curves](https://www.cs.cmu.edu/~kmcrane/Projects/RepulsiveCurves/) by Yu, Schumacher and Crane (2021).
The port works exclusively in 2D, where open lines, closed loops and networks of curves can grow and spread out
without crossing.

The algorithm minimises *tangent-point energy*, which penalises tight bends and close approaches between strands.
A Sobolev gradient spreads each adjustment along the curve while constraints keep points fixed or control the length.

![A spiral relaxing, curves filling an L-shaped polygon and a disc, a polygon with holes, a planar graph, a curve through fixed points and a loop aligned with a vector field](resources/gallery.png)

## What you can do

- Grow one or more short lines to fill a polygon, including a polygon with holes.
- Grow a small closed loop into a winding contour that fills the available space.
- Draw a smooth, non-crossing curve through a sequence of fixed points.
- Spread out a planar graph while keeping its junctions connected.
- Relax a tightly wound curve while preserving its length or centre of mass.
- Steer curves around obstacles, along a track or parallel to a vector field.

## Getting started

With **Java 17** and Maven, run `mvn install` from the repository root. Then add the dependency below to your project's
`pom.xml`. [JTS Topology Suite](https://github.com/locationtech/jts) 1.20 is the only runtime dependency.

```xml
<dependency>
    <groupId>com.github.micycle1</groupId>
    <artifactId>repulsive-curves</artifactId>
    <version>0.1.0</version>
</dependency>
```

## Working with JTS

`RepulsiveCurves.of(...)` accepts JTS lines, polygons and collections of them. It scales the geometry internally and
returns the same geometry type and structure in your original coordinates. For a polygon, the curves are its exterior
ring and any holes.

### Grow a line to fill a polygon

Start with a straight line inside a disc. As the line grows, it bends to stay inside the boundary and folds back
and forth to keep neighbouring strands apart. The examples use JShell syntax. In a Java method, handle or declare
`ParseException` from `WKTReader.read()`.

```java
import com.github.micycle1.repulsivecurves.jts.RepulsiveCurves;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.io.WKTReader;

var wkt = new WKTReader();
Geometry domain = wkt.read("POINT (200 200)").buffer(200, 32);
Geometry seed = wkt.read("LINESTRING (60 200, 340 200)");

var curves = RepulsiveCurves.of(seed)
        .inside(domain)
        .resample(5)       // initial vertex spacing in input units
        .growTo(8)         // target eight times the initial length
        .growthRate(0.03)
        .subdivisions(2)   // allow two rounds of edge splitting
        .build();

curves.run(200);
Geometry result = curves.geometry();
```

To **grow a closed loop**, replace the seed with a small polygon inside the same domain.

```java
Geometry seed = wkt.read("POINT (200 200)").buffer(60, 32);
```

To **grow several lines together**, use a `MultiLineString` as the seed. Each line repels the others as well as itself.

```java
Geometry seed = wkt.read("MULTILINESTRING ((110 140, 300 165), (100 255, 270 235))");
```

`run(200)` takes up to 200 steps. Check `curves.growing()` to see whether the length target is still active.
For animation, call `curves.step()` once per frame. Use `positions()` and `paths()` to draw directly from the
interleaved coordinates and vertex indices without rebuilding JTS geometry each frame.

### Draw a smooth curve through fixed points

Using the same `WKTReader`, connect the points in the order the curve should visit them. `pinAll()` fixes the original vertices.
The extra vertices inserted by `resample()` are free to move, giving the curve room to round the corners.

```java
Geometry guide = wkt.read("LINESTRING (0 0, 10 20, 20 0, 30 20, 40 0)");
var path = RepulsiveCurves.of(guide)
        .pinAll()
        .resample(1)
        .equaliseEdges(100)
        .penaliseLength(0.1)
        .build();

path.run(30);
Geometry smooth = path.geometry();
```

Use `pinEndpoints()` to fix just the ends, or `pin(points)` to fix the input vertices nearest to selected coordinates.

## Choosing constraints and spacing

| Goal | Builder methods |
|---|---|
| Keep each segment at its original length | `fixEdgeLengths()` |
| Keep the total length but let it redistribute | `fixTotalLength()` |
| Keep the centre of mass fixed | `fixBarycenter()` |
| Fix junctions or tangent directions | `pinJunctions()`, `pinTangents(points)` |
| Let selected vertices slide along a line | `slideAlong(track, points)` |
| Stay inside a boundary or avoid an obstacle | `inside(domain)`, `avoid(geometry, weight)` |
| Follow a vector field or add a custom energy | `alignWith(field, weight)`, `potential(p)` |

**Start with non-crossing geometry.** Lines that share a vertex form a junction. If a crossing should be a junction,
use `geometry.union()` on the linework first to insert a vertex there. Curves must start inside their domain and
clear of its boundary and any obstacles.

**Estimate the length from the gap you want.** For a roughly even fill, an area of 10,000 square units and a desired
gap of 5 units suggest a total length of about 2,000 units (area divided by gap). If the input lines total 250 units,
use `growTo(8)`.

**Sample finely enough for the turns.** Aim for a vertex spacing of about a third of the gap or less.
As the curve grows, `subdivisions(n)` lets it split edges each time their average length doubles, up to `n` times.

## Using the core API

For direct access to vertices and edges, use `CurveNetwork` and `RepulsiveFlow`. Work at a scale of roughly one or two
units across because the core API uses the coordinates you give it directly.

```java
import com.github.micycle1.repulsivecurves.CurveNetwork;
import com.github.micycle1.repulsivecurves.RepulsiveFlow;

var loop = CurveNetwork.loop(-1, 0, -0.4, 0.6, 0.5, 0.8, 1, 0, 0.3, -0.7, -0.6, -0.4);
var flow = new RepulsiveFlow(loop, 3, 6);
flow.run(30);
double[] xy = flow.curve().positions();
```

With no explicit constraints, the flow fixes the barycentre and edge lengths. The numbers `3` and `6` are the
energy exponents, also the defaults in the JTS API. Try `2` and `4.5` for more influence from distant strands.

The planar solver shares one matrix factorisation between the x and y coordinates. Above 1,000 vertices it switches
to multigrid automatically. Collision detection is enabled by default.