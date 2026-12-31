package com.github.micycle1.repulsivecurves.jts;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.MultiLineString;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.io.WKTReader;

import com.github.micycle1.repulsivecurves.CurveNetwork;
import com.github.micycle1.repulsivecurves.Potential;

class RepulsiveCurvesTest {

	private static Geometry wkt(String s) {
		try {
			return new WKTReader().read(s);
		} catch (Exception e) {
			throw new IllegalArgumentException(e);
		}
	}

	@Test
	void roundTripKeepsStructure() {
		for (String s : new String[] { "POLYGON ((0 0, 9 0, 9 9, 0 9, 0 0), (2 2, 2 4, 4 4, 2 2), (6 6, 7 8, 8 6, 6 6))",
				"MULTILINESTRING ((0 0, 5 5), (5 5, 9 0), (5 5, 5 9, 3 9))", "LINESTRING (0 0, 1 1, 2 0)",
				"MULTIPOLYGON (((0 0, 5 0, 5 5, 0 5, 0 0)), ((5 0, 9 0, 9 5, 5 5, 5 0)))",
				"GEOMETRYCOLLECTION (POINT (3 3), LINESTRING (0 0, 1 1), POLYGON ((5 5, 6 5, 6 6, 5 5)))" }) {
			Geometry g = wkt(s);
			assertTrue(g.equalsExact(JtsCurves.toGeometry(JtsCurves.toNetwork(g), g)), s);
			CurveNetwork fine = JtsCurves.toNetwork(g, .1).subdivide();
			Geometry r = JtsCurves.toGeometry(fine, g);
			assertEquals(g.getGeometryType(), r.getGeometryType());
			assertEquals(1, r.getLength() / g.getLength(), .02, s);
			assertEquals(g.isValid(), r.isValid(), s); // polygons that share an edge are not a valid MultiPolygon
		}
	}

	@Test
	void linesSharingAVertexAreJoined() {
		CurveNetwork c = JtsCurves.toNetwork(wkt("MULTILINESTRING ((0 0, 5 5), (5 5, 9 0), (5 5, 5 9, 3 9))"), 1);
		int junctions = 0;
		for (int v = 0; v < c.vertexCount(); v++) {
			junctions += c.degree(v) == 3 ? 1 : 0;
		}
		assertEquals(1, junctions);
	}

	@Test
	void polygonGrowsInsideDomainWithoutCrossing() {
		Geometry domain = wkt("POLYGON ((0 0, 800 0, 800 300, 400 300, 400 600, 0 600, 0 0), (150 150, 150 250, 250 250, 250 150, 150 150))");
		Geometry blob = wkt("POINT (500 150)").buffer(60);
		RepulsiveCurves r = RepulsiveCurves.of(blob).inside(domain).resample(8).growTo(8).growthRate(.05).subdivisions(1).build();
		for (int i = 0; i < 120; i++) {
			r.step();
			Geometry g = r.geometry();
			assertTrue(g instanceof Polygon && g.isValid(), "invalid at step " + i);
			assertTrue(domain.covers(((Polygon) g).getExteriorRing()), "escaped at step " + i);
		}
		assertTrue(r.geometry().getLength() > 4 * blob.getLength());
	}

	@Test
	void symmetricStartsFillADisc() {
		Geometry disc = wkt("POINT (200 200)").buffer(200, 32);
		for (Geometry g : new Geometry[] { wkt("LINESTRING (60 200, 340 200)"), wkt("POINT (200 200)").buffer(60, 32) }) {
			RepulsiveCurves r = RepulsiveCurves.of(g).inside(disc).resample(5).growTo(8).growthRate(.03).subdivisions(1).build();
			for (int i = 0; i < 200 && r.growing(); i++) {
				r.step();
			}
			assertEquals(8, r.geometry().getLength() / g.getLength(), .1);
			assertTrue(disc.covers(r.geometry()) && r.geometry().isValid() && r.geometry().isSimple());
		}
	}

	@Test
	void linesInARowDoNotGrowIntoEachOther() {
		Geometry domain = wkt("POLYGON ((0 0, 400 0, 400 400, 0 400, 0 0))");
		Geometry lines = wkt("MULTILINESTRING ((60 200, 190 200), (210 200, 340 200))");
		RepulsiveCurves r = RepulsiveCurves.of(lines).inside(domain).resample(5).growTo(3).growthRate(.03).build();
		for (int i = 0; i < 50; i++) {
			r.step();
			Geometry g = r.geometry();
			assertTrue(!g.getGeometryN(0).intersects(g.getGeometryN(1)), "overlap at step " + i);
		}
	}

	@Test
	void resultDoesNotDependOnUnits() {
		Geometry a = wkt("POLYGON ((0 0, 5 0, 5 5, 4 5, 4 1, 3 1, 3 4, 2 4, 2 1, 1 1, 1 5, 0 5, 0 0))");
		AffineTransformation t = AffineTransformation.scaleInstance(256, 256).translate(8192, -4096);
		Geometry b = t.transform(a);
		RepulsiveCurves ra = RepulsiveCurves.of(a).build(), rb = RepulsiveCurves.of(b).build();
		ra.run(15);
		rb.run(15);
		assertTrue(t.transform(ra.geometry()).equalsExact(rb.geometry(), 1e-3));
	}

	@Test
	void pinnedVerticesStay() {
		Geometry g = wkt("LINESTRING (0 0, 10 20, 20 0, 30 20, 40 0)");
		RepulsiveCurves r = RepulsiveCurves.of(g).resample(1).pinAll().equaliseEdges(100).penaliseLength(.1).build();
		r.run(30);
		for (Coordinate c : g.getCoordinates()) {
			double d = java.util.Arrays.stream(r.geometry().getCoordinates()).mapToDouble(c::distance).min().getAsDouble();
			assertTrue(d < .01, "moved by " + d);
		}
		assertTrue(r.geometry().isSimple());
	}

	@Test
	void endpointsSlideAlongATrack() {
		Geometry g = wkt("LINESTRING (0 0, 3 1, 6 -1, 9 1, 10 0)"), track = wkt("LINESTRING (10 -50, 10 50)");
		RepulsiveCurves r = RepulsiveCurves.of(g).fixEdgeLengths().pin(new Coordinate(0, 0))
				.slideAlong(track, new Coordinate(10, 0)).build();
		r.run(20);
		Coordinate[] c = r.geometry().getCoordinates();
		assertEquals(10, c[c.length - 1].x, .01);
		assertTrue(Math.abs(c[c.length - 1].y) > .01);
	}

	@Test
	void customPotentialsSeeUserCoordinates() {
		Geometry g = wkt("LINESTRING (1000 1000, 1100 1000)");
		// Pulls the first vertex upwards; the curve must follow.
		RepulsiveCurves r = RepulsiveCurves.of(g).resample(5).fixEdgeLengths().potential(new Potential() {
			@Override
			public double value(CurveNetwork c) {
				double d = 1050 - c.y(0);
				return d * d;
			}

			@Override
			public void addGradient(CurveNetwork c, double[] gradient) {
				gradient[1] += 2 * (c.y(0) - 1050);
			}
		}).build();
		r.run(100);
		assertEquals(1050, r.geometry().getCoordinates()[0].y, 1);
	}

	@Test
	void graphKeepsItsJunctions() {
		Geometry g = wkt("MULTILINESTRING ((0 0, 5 1, 10 0), (0 0, 5 -1, 10 0), (0 0, 5 .2, 10 0))");
		RepulsiveCurves r = RepulsiveCurves.of(g).build();
		r.run(20);
		MultiLineString m = (MultiLineString) r.geometry();
		for (int i = 1; i < 3; i++) {
			assertEquals(m.getGeometryN(0).getCoordinates()[0], m.getGeometryN(i).getCoordinates()[0]);
		}
		assertTrue(m.isSimple());
	}

	@Test
	void rejectsCrossings() {
		assertThrows(IllegalArgumentException.class,
				() -> RepulsiveCurves.of(wkt("LINESTRING (0 0, 10 10, 10 0, 0 10)")).build().step());
		assertThrows(IllegalArgumentException.class, () -> RepulsiveCurves.of(wkt("LINESTRING (0 0, 10 10)"))
				.avoid(wkt("LINESTRING (0 10, 10 0)"), 1).build());
		assertThrows(IllegalArgumentException.class, () -> RepulsiveCurves.of(wkt("LINESTRING (0 0, 10 10)"))
				.inside(wkt("POLYGON ((0 0, 5 0, 5 5, 0 0))")).build());
	}
}
