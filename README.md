# Repulsive Curves, in the plane, in Java

A Java 17 port of [ythea/repulsive-curves](https://github.com/ythea/repulsive-curves), the C++ code behind
[Repulsive Curves](https://www.cs.cmu.edu/~kmcrane/Projects/RepulsiveCurves/) (Yu, Schumacher and Crane, 2021).
It handles 2D only. Curves repel themselves, so they untangle, spread out or fill a shape without ever crossing.

![gallery](resources/gallery.png)

Build with `mvn install`. JTS 1.20 is the only runtime dependency.

## With JTS geometry

```java
Geometry blob = new GeometryFactory().createPoint(new Coordinate(550, 150)).buffer(70);
RepulsiveCurves r = RepulsiveCurves.of(blob)   // any lines, polygons (with holes), or collections of them
        .inside(domain)                        // a Polygon or MultiPolygon, holes respected
        .resample(4)                           // vertex spacing, in your units
        .growTo(18)                            // 18 times its present length
        .growthRate(0.03)
        .subdivisions(3)                       // split edges as they stretch
        .build();

// once per frame
r.step();
Polygon now = (Polygon) r.geometry();          // same type and structure as the input
```

`r.positions()` and `r.paths()` give raw coordinates if building JTS objects every frame is too slow.
Other options: `fixEdgeLengths` (a string), `fixTotalLength` (a string that may slide along itself), `fixBarycenter`,
`pin`, `pinAll` (a smooth curve through given points), `pinTangents`, `slideAlong(track, points)`, `avoid(geometry, weight)`,
`penaliseLength`, `alignWith(vectorField, weight)`, and `potential(...)` for your own forces.

Lines that share a vertex are joined there, so a `MultiLineString` can be a graph. Lines that merely cross are
rejected: in the plane, repulsion cannot undo a crossing. Node them first with `geometry.union()`.

Two things to get right:

- **Vertex spacing.** Keep it well below the gap you expect between strands, a third of it or less. Coarser than that and
  the result turns jagged.
- **Growth.** A strand of length L in an area A ends up about A / L from its neighbours. Pick `growTo` from that.

## Without JTS

```java
RepulsiveFlow flow = new RepulsiveFlow(CurveNetwork.loop(x0, y0, x1, y1, /* ... */), 3, 6)
        .add(Constraints.edgeLengths())
        .add(Obstacles.circle(0, 0, 2, 3, 1))
        .growTo(5);
flow.step();
double[] xy = flow.curve().positions();
```

`RepulsiveFlow` does not rescale. Give it curves about one or two units across; the JTS facade does this for you.

## What two dimensions bought

- A tangent is one angle, and its derivative one number, where the original carries 3x3 Jacobians. The normal projection
  in the energy becomes a 2D cross product.
- The metric is the same for x and y, so one n x n Cholesky factorisation serves both, followed by a Schur complement for
  the constraints. The original runs LU on the whole 3n + m saddle-point system.
- The Barnes-Hut tree has four axes (position, tangent) in place of six.
- Pinning a tangent takes one equation. In the original it takes three, one of them redundant.
- Curves can only cross where a vertex passes through an edge, so exact collision detection is a quadratic equation.

Time per step on 4 cores, wobbly loop, edge lengths and barycentre fixed. Up to 1000 vertices it uses the dense solver,
beyond that multigrid.

| vertices | 200 | 400 | 1000 | 1500 | 3000 | 6000 |
|---|---|---|---|---|---|---|
| ms / step | 5 | 14 | 132 | 265 | 674 | 1985 |

The C++ dense solver took about 750 ms at 400 vertices on the same machine (`-O2`).

## Is it the same algorithm?

Yes: the same discrete energy, fractional Sobolev gradient, saddle-point projection, line search and Newton projection.
`ReferenceTest` runs the port beside the C++ for ten steps on four planar curves. Energies must agree to 1e-9, positions
to 1e-10. For that comparison the port's additions are switched off (exact energy, dense solver, no collision detection).

The reference files come from `src/test/cpp/driver.cpp`, linked against the original, with curves made by `gen.py`. The closed
curves use the original untouched (plus `vertex_body.cpp` and a stub for `HalfedgeMesh::getVertexIndices`, without which it does not link). The open curve and the theta graph use it with one line changed, the first item below.

### Bugs in the original, not reproduced

- `DualLength()` divides by the vertex degree, but its gradient assumes a division by two. They disagree at endpoints
  and junctions.
- `TotalLengthPotential` differentiates with respect to the wrong vertex and applies its weight twice.
- `LengthDifferencePotential` loses the sign of the difference; `PinBendingPotential` has the wrong sign.
- `VectorFieldPotential` and `MeshObstacle` report an energy that their gradients do not belong to.
- `AddTangentTriplets` gets the derivative for the middle vertex wrong. `NegativeSurfaceViolation` writes to the wrong row.
- `BackprojectMultigrid` projects its correction to zero, so constraint corrections are not the smallest possible.
- The Barnes-Hut energy uses the average tangent of a cluster, which cancels for antiparallel strands. The port averages
  T T^t, which cannot cancel.

### Deliberate differences

- **Collision detection is on.** The paper describes it (section 5.4); the C++ trusts the energy to prevent crossings, and a big step
  can jump over it. Turn it off with `collisionDetection(false)`.
- **Walls are part of the metric.** The Sobolev metric makes it nearly free to translate the whole curve, walls make it
  very expensive, and that conflict forced steps of 1e-6 on a line squeezed between two walls. Adding the walls' second derivative as a
  diagonal term brings them back to about 1. Custom potentials can do the same through `addStiffness`.
- **Growth waits.** If a curve cannot reach its next target length, it relaxes for a step and tries a smaller increment.
  The original goes on raising the target.
- **Multigrid** V-cycles precondition conjugate gradients. On their own, with the original's stopping test, they left a
  45% error in the gradient.
- Constraint tolerance scales with edge length, and a constraint projection that raises the energy is rejected.
- Polygon obstacles are integrated along their edges, not sampled at vertices, so long edges do not leak.

## Left out

Scene files, the viewer, exporters, and everything 3D: surface constraints, mesh obstacles, implicit surfaces.
`CurveNetwork` does not merge or split curves, and holes do not appear or vanish.

MIT licence, as the original. See `LICENSE`.
