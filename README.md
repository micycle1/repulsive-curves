[![](https://jitpack.io/v/micycle1/repulsive-curves.svg)](https://jitpack.io/#micycle1/repulsive-curves)

# Repulsive Curves

Curves that repel themselves and each other, in Java.

![Eight short lines growing to fill a polygon with a hole](resources/packed-lines.png)

## Overview

*Repulsive Curves* moves lines, loops and networks of curves so that they spread out without crossing. It can unwind a tightly coiled curve, grow a few short lines until they fill a polygon, or draw a smooth curve through a set of points.

The library is a 2D port of the [C++ implementation](https://github.com/ythea/repulsive-curves) of [Repulsive Curves](https://www.cs.cmu.edu/~kmcrane/Projects/RepulsiveCurves/) by *Yu, Schumacher & Crane*.

Each curve is given a *tangent-point energy*. For every pair of points, this considers the circle that touches the curve at one point and passes through the other. The circle is small where the curve bends sharply or where two strands come close together, and small circles have a high energy. Neighbouring points on a smooth curve give a large circle, so they aren't penalised simply for being close to each other.

The curve then moves step by step to lower its energy. Following the plain gradient would need very small steps, as it mostly moves individual vertices. The paper instead uses a *Sobolev gradient*, which spreads each movement along the curve so that large sections move together. After each step the curve is corrected to satisfy its constraints, such as a fixed length or pinned points.

Unlike the C++ version, this one checks for collisions along the whole of each step, so a curve can't jump over itself or an obstacle. Growth also slows down when a curve runs short of space, giving it time to rearrange.

### Features

* Open lines, closed loops, polygons with holes, and graphs with junctions
* Growth to a target length, with optional subdivision along the way
* Boundaries and obstacles
* Constraints on length, position, tangent direction and centre of mass
* Alignment with a vector field, and support for custom energies
* [JTS](https://github.com/locationtech/jts) geometry as input and output

## Quick Start

```java
Geometry domain = ... // polygon to fill
Geometry seed = ...   // line(s) or polygon(s) inside the domain

RepulsiveCurves curves = RepulsiveCurves.of(seed)
        .inside(domain)
        .resample(5)       // distance between vertices
        .growTo(8)         // grow to 8x the initial length
        .growthRate(0.03)  // by up to 3% per step
        .subdivisions(2)
        .build();

curves.run(200); // up to 200 steps
Geometry result = curves.geometry();
```

The result has the same type and structure as the seed: a `LineString` grows into a winding line, and a `Polygon` into a winding outline. To animate the process, call `curves.step()` once per frame.

To draw a smooth curve through a sequence of points, join them with a line and pin its vertices. The vertices added by `resample()` remain free to move.

```java
Geometry guide = ... // line through the points, in order

RepulsiveCurves curves = RepulsiveCurves.of(guide)
        .pinAll()
        .resample(1)
        .equaliseEdges(100)
        .penaliseLength(0.1)
        .build();

curves.run(30);
Geometry smooth = curves.geometry();
```

The library is available as a Maven or Gradle dependency via [JitPack](https://jitpack.io/#micycle1/repulsive-curves).

## Options

Distances are in the units of the input geometry.

| Method | Description |
| --- | --- |
| `resample(spacing)` | Distance between vertices. By default, the input is resampled to about 256 vertices. |
| `keepVertices()` | Use the input's vertices as they are, without resampling. |
| `growTo(scale)` | Grow (or shrink) the curve to this multiple of its initial length. |
| `growthRate(rate)` | Fraction of its length the curve grows by per step. Defaults to 0.01. |
| `subdivisions(limit)` | Split every edge in two each time growth has doubled their average length, up to this many times. |
| `inside(domain)` | Keep the curve inside a polygon. An optional weight sets how strongly the boundary repels it. |
| `avoid(obstacle, weight)` | Make the curve avoid other lines or polygon boundaries. |
| `fixEdgeLengths()` | Keep the length of every edge, so that the curve behaves like string. |
| `fixTotalLength()` | Keep the total length, but let parts of the curve stretch or shrink. |
| `fixBarycenter()` | Keep the centre of mass in place. |
| `pin(points)` | Fix the input vertices nearest to these points. See also `pinAll()`, `pinEndpoints()` and `pinJunctions()`. |
| `pinTangents(points)` | Fix the direction of the curve at these points. |
| `slideAlong(track, points)` | Let these points move along a line, but not leave it. |
| `penaliseLength(weight)` | Encourage the curve to shorten, or to lengthen if the weight is negative. |
| `equaliseEdges(weight)` | Encourage neighbouring edges to have equal lengths. |
| `alignWith(field, weight)` | Encourage the curve to run parallel to a vector field. |
| `potential(p)` | Add a custom energy. |
| `exponents(alpha, beta)` | Exponents of the tangent-point energy. Defaults to (3, 6). Lower values such as (2, 4.5) give more influence to distant parts of the curve. |

If no constraints are given, edge lengths and the centre of mass are fixed. With `growTo()`, every edge grows by the same amount unless `fixTotalLength()` is used.

The input curves must not cross. Lines that share a vertex are joined there, so to turn crossings into junctions, node the lines first with `geometry.union()`.

When filling a shape, the gap between strands is roughly the shape's area divided by the final length of the curve. Vertex spacing works best at about a third of this gap or less, allowing for edges lengthening as the curve grows.

## Illustrations

### Fixed length

![Eight folded lines spreading out inside a polygon](resources/packed-fixed-length.png)

Folded lines spreading out inside a polygon, without changing length.

### Shapes and constraints

![A spiral, filled shapes, a polygon with holes, a planar graph, a curve through points and a loop aligned with a vector field](resources/gallery.png)

Starting curves and boundaries are in grey.

## Core API

`RepulsiveCurves` is a wrapper around `RepulsiveFlow`, which works directly on arrays of coordinates and doesn't involve JTS. It doesn't rescale its input, so curves should be about one or two units across.

```java
CurveNetwork loop = CurveNetwork.loop(-1, 0, -0.4, 0.6, 0.5, 0.8, 1, 0, 0.3, -0.7, -0.6, -0.4); // x0, y0, x1, y1, ...

RepulsiveFlow flow = new RepulsiveFlow(loop, 3, 6)
        .add(Constraints.barycenter())
        .add(Constraints.totalLength());

flow.run(30);
double[] xy = flow.curve().positions();
```
