"""Build Open CASCADE chainring prototypes from shared optimization results."""
import argparse
from pathlib import Path

import numpy as np
from build123d import Circle, Edge, Face, Location, Solid, Vector, Wire, export_step
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from .profiles import CASES, PITCH, TEETH, optimize_power


def place_rollers(outline, phase=0., *, teeth=TEETH):
    """Return a closed pitch polygon and the applied profile scale."""
    closed = np.vstack((outline, outline[0]))
    lengths = np.linalg.norm(np.diff(closed, axis=0), axis=1)
    keep = np.r_[True, lengths > 1e-8]
    distance = np.r_[0., np.cumsum(lengths)][keep]
    points = closed[keep].copy()
    points[-1] = points[0]
    perimeter = distance[-1]
    curve = CubicSpline(distance, points, axis=0, bc_type='periodic')
    start = phase % 1 * perimeter

    def advance(scale, coordinates=False):
        position = start
        rollers = [curve(position)]
        for _ in range(teeth):
            current = curve(position)
            position = brentq(
                lambda s: np.linalg.norm(curve(s) - current) - PITCH / scale,
                position, position + 2 * PITCH / scale, xtol=1e-11,
            )
            rollers.append(curve(position))
        if coordinates:
            return scale * np.array(rollers[:-1])
        return position - start - perimeter

    scale = brentq(advance, .95, 1.05, xtol=1e-12)
    centers = advance(scale, coordinates=True)
    pitches = np.linalg.norm(np.roll(centers, -1, axis=0) - centers, axis=1)
    if not np.allclose(pitches, PITCH, rtol=0, atol=1e-7):
        raise RuntimeError('Roller pitch or closing pitch is outside tolerance.')
    return centers, scale


def tooth_outline(centers, tip_height, tip_radius, pocket_radius):
    """Build a periodic outline of tangent roller arcs, flanks, and tip arcs."""
    seat_angle = np.deg2rad(30)
    cap_angle = np.deg2rad(24)
    seat = np.array([-PITCH / 2 + pocket_radius * np.cos(seat_angle),
                     -pocket_radius * np.sin(seat_angle)])
    cap = np.array([-tip_radius * np.cos(cap_angle),
                    tip_height - tip_radius + tip_radius * np.sin(cap_angle)])
    seat_tangent = np.array([np.sin(seat_angle), np.cos(seat_angle)])
    cap_tangent = np.array([np.sin(cap_angle), np.cos(cap_angle)])
    span = np.linalg.norm(cap - seat)
    controls = [seat, seat + .31 * span * seat_tangent,
                cap - .29 * span * cap_tangent, cap]
    reflect = np.array([-1, 1])

    teeth = []
    outward_normals = []
    for left, right in zip(centers, np.roll(centers, -1, axis=0)):
        tangent = (right - left) / np.linalg.norm(right - left)
        outward = np.array([tangent[1], -tangent[0]])
        midpoint = (left + right) / 2

        def point(x, y):
            return Vector(*(midpoint + x * tangent + y * outward), 0)

        rising = [point(*control) for control in controls]
        falling = [point(*(control * reflect)) for control in reversed(controls)]
        teeth.append((
            rising[0],
            falling[-1],
            Edge.make_bezier(*rising),
            Edge.make_three_point_arc(rising[-1], point(0, tip_height), falling[0]),
            Edge.make_bezier(*falling),
        ))
        outward_normals.append(outward)

    edges = []
    for i, (_, end, rise, tip, fall) in enumerate(teeth):
        following = (i + 1) % len(teeth)
        bisector = outward_normals[i] + outward_normals[following]
        root = centers[following] - pocket_radius * bisector / np.linalg.norm(bisector)
        pocket = Edge.make_three_point_arc(end, Vector(*root, 0), teeth[following][0])
        edges.extend((rise, tip, fall, pocket))
    return Wire(edges)


def relief_windows(centers, outside, bore, bolt_positions, bolt_clock, bolt_diameter):
    """Fit five rounded sector windows between the spokes."""
    pitch_angles = np.arctan2(centers[:, 1], centers[:, 0])
    pitch_radii = np.linalg.norm(centers, axis=1)
    inner = bore / 2 + 9
    windows = []
    for index in range(5):
        first, last = np.deg2rad(bolt_clock + 72 * index + np.array([14., 58.]))
        measured = np.interp(np.linspace(first, last, 121), pitch_angles, pitch_radii, period=2*np.pi)
        outer = measured.min() - 14
        if outer - inner < 9:
            raise ValueError('Insufficient web width to add the five windows.')

        def point(radius, angle):
            return Vector(radius * np.cos(angle), radius * np.sin(angle), 0)

        mid = (first + last) / 2
        a, b = point(inner, first), point(outer, first)
        c, d = point(outer, last), point(inner, last)
        wire = Wire([Edge.make_line(a, b),
                     Edge.make_three_point_arc(b, point(outer, mid), c),
                     Edge.make_line(c, d),
                     Edge.make_three_point_arc(d, point(inner, mid), a)])
        window = wire.fillet_2d(3.5, wire.vertices())
        if window.distance_to(outside) < 6:
            raise ValueError('A lightening window is too close to the toothed rim.')
        if any(window.distance_to(Vector(x, y, 0)) < bolt_diameter / 2 + 4
               for x, y in bolt_positions):
            raise ValueError('A lightening window is too close to a bolt hole.')
        windows.append(window)
    return windows


def tooth_taper_cutters(centers, thickness, tip_height, tip_thickness):
    """Cut both faces locally with a smooth axial taper over each tooth."""
    half_width = PITCH * .24
    start = .4
    end = tip_height + .8
    drop = (thickness - tip_thickness) / 2
    cutters = []
    for left, right in zip(centers, np.roll(centers, -1, axis=0)):
        tangent = (right - left) / np.linalg.norm(right - left)
        outward = np.array([tangent[1], -tangent[0]])
        base = (left + right) / 2 - half_width * tangent
        for sign, z_face in ((1, thickness), (-1, 0)):
            def point(y, height):
                return Vector(*(base + y * outward), z_face + sign * height)

            a = point(start, 0)
            b = point(tip_height, -drop)
            c, d, e = point(end, -drop), point(end, 1), point(start, 1)
            ramp = Edge.make_bezier(a, point(start + .8, 0),
                                    point(tip_height - .8, -drop), b)
            profile = Face(Wire([ramp, Edge.make_line(b, c), Edge.make_line(c, d),
                                 Edge.make_line(d, e), Edge.make_line(e, a)]))
            cutters.append(Solid.extrude(profile, Vector(*(2 * half_width * tangent), 0)))
    return cutters


def scalloped_bore(centers, outside, positions, bolt_clock, bolt_diameter, *,
                   rim_inset=21., minimum_web=8., tab_radius=46.5):
    """Single opening with a shallow root at each bolt and lobes between bolts."""
    pitch_theta = np.arctan2(centers[:, 1], centers[:, 0])
    pitch_radius = np.linalg.norm(centers, axis=1)
    angles = np.array([0, 7, 11, 16, 23, 31, 36, 41, 49, 56, 61, 65])
    blend = np.array([0, 0, .04, .37, .82, .99, 1, .99, .82, .37, .04, 0])
    samples = []
    for i in range(5):
        theta = np.deg2rad(bolt_clock + 72 * i + angles)
        lobe_rim = np.interp(theta, pitch_theta, pitch_radius, period=2*np.pi) - rim_inset
        radius = tab_radius + blend * (lobe_rim - tab_radius)
        samples.extend(Vector(x, y, 0) for x, y in zip(radius*np.cos(theta), radius*np.sin(theta)))
    opening = Wire([Edge.make_spline(samples, periodic=True)])
    if opening.distance_to(outside) < minimum_web:
        raise ValueError('Scalloped opening is too close to the toothed rim.')
    face = Face(opening)
    for x, y in positions:
        center = Vector(x, y, 0)
        if face.is_inside(center) or opening.distance_to(center) < bolt_diameter/2 + 2.5:
            raise ValueError('Scalloped opening leaves insufficient bolt-tab material.')
    return opening


def build_ring(outline, *, thickness=1.8, pocket_radius=4.0, tip_height=3.4,
               tip_radius=1.0, bore=70., phase=0., edge_radius=.6,
               bolt_circle=110., bolt_diameter=10., bolt_clock=90.,
               tip_thickness=.45, lightening=True, teeth=TEETH, scalloped=False,
               bore_rim_inset=21., minimum_bore_web=8.):
    """Extrude the tooth and roller-seat boundary around a placeholder bore."""
    if not (0 < tip_radius < tip_height and 0 < pocket_radius < PITCH / 2
            and thickness > 0 and bore > 0):
        raise ValueError('Require positive dimensions, tip radius < tip height, and pocket radius < half pitch.')
    centers, scale = place_rollers(outline, phase, teeth=teeth)
    outside = tooth_outline(centers, tip_height, tip_radius, pocket_radius)
    if not (0 <= edge_radius < thickness / 2):
        raise ValueError('Edge radius must be less than half the plate thickness.')
    if tip_thickness is not None and (not 0 < tip_thickness < thickness or tip_height <= .8):
        raise ValueError('Taper requires a positive tip thickness below plate thickness and tip height above 0.8 mm.')
    holes = [Circle(bore / 2).wire()]
    if bolt_circle is not None:
        if not 0 < bolt_diameter < bolt_circle - bore:
            raise ValueError('Bolt holes must clear the center bore.')
        angles = np.deg2rad(bolt_clock + 72 * np.arange(5))
        positions = bolt_circle / 2 * np.column_stack((np.cos(angles), np.sin(angles)))
        blank = Face(outside)
        for x, y in positions:
            center = Vector(x, y, 0)
            if not blank.is_inside(center) or outside.distance_to(center) <= bolt_diameter / 2 + edge_radius:
                raise ValueError('The bolt pattern crosses the toothed rim at this clocking.')
            holes.append(Location(center) * Circle(bolt_diameter / 2).wire())
        if scalloped:
            holes[0] = scalloped_bore(
                centers, outside, positions, bolt_clock, bolt_diameter,
                rim_inset=bore_rim_inset, minimum_web=minimum_bore_web,
            )
        elif lightening:
            holes.extend(relief_windows(centers, outside, bore, positions, bolt_clock, bolt_diameter))
    face = Face(outside, holes)
    ring = Solid.extrude(face, (0, 0, thickness))
    if edge_radius:
        perimeter_edges = [edge for face in ring.faces() if face.geom_type.name == 'PLANE'
                           and abs(face.normal_at().Z) > .999
                           for edge in face.outer_wire().edges()]
        ring = ring.fillet(edge_radius, perimeter_edges)

    if tip_thickness is not None:
        ring = ring.cut(*tooth_taper_cutters(centers, thickness, tip_height, tip_thickness))

    if len(ring.solids()) != 1 or not ring.is_valid:
        raise RuntimeError('Expected one valid toothed solid.')
    pocket_faces = [f for f in ring.faces() if f.geom_type.name == 'CYLINDER'
                    and abs(f.radius - pocket_radius) < 1e-6]
    if len(pocket_faces) != teeth:
        raise RuntimeError(f'Expected {teeth} distinct roller seats, found {len(pocket_faces)}.')
    tip_faces = [f for f in ring.faces() if f.geom_type.name == 'CYLINDER'
                 and abs(f.radius - tip_radius) < 1e-6]
    if len(tip_faces) != teeth:
        raise RuntimeError(f'Expected {teeth} distinct rounded tips, found {len(tip_faces)}.')
    if bolt_circle is not None:
        planar_faces = [f for f in ring.faces() if f.geom_type.name == 'PLANE'
                        and abs(f.normal_at().Z) > .999]
        expected = 11 if lightening and not scalloped else 6
        if len(planar_faces) != 2 or any(len(f.inner_wires()) != expected for f in planar_faces):
            raise RuntimeError(f'Expected {expected} interior openings on both faces.')
    return ring, centers, scale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('highw.avg'))
    parser.add_argument('--output', type=Path, default=Path('cad-output'))
    parser.add_argument('--cases', choices=CASES, nargs='+', default=['tight', 'smooth', 'rounded', 'convex'])
    parser.add_argument('--show', action='store_true', help='Send solids to a running OCP CAD Viewer.')
    parser.add_argument('--port', type=int, default=3939, help='OCP viewer port.')
    parser.add_argument('--thickness', type=float, default=1.8)
    parser.add_argument('--pocket-radius', type=float, default=4.0)
    parser.add_argument('--tip-height', type=float, default=3.4)
    parser.add_argument('--tip-radius', type=float, default=1.0)
    parser.add_argument('--edge-radius', type=float, default=.6)
    parser.add_argument('--bolt-circle', type=float, default=110., help='Five-bolt pitch-circle diameter in mm.')
    parser.add_argument('--bolt-diameter', type=float, default=10., help='Prototype bolt clearance diameter in mm.')
    parser.add_argument('--bolt-clock', type=float, default=90., help='First bolt angle from +X in degrees.')
    parser.add_argument('--tip-thickness', type=float, default=.45,
                        help='Nominal axial thickness at the tip in mm. Use 0 to omit the taper.')
    parser.add_argument('--solid-web', action='store_true', help='Omit the five lightening windows.')
    parser.add_argument('--unmounted', action='store_true', help='Omit mounting holes.')
    parser.add_argument('--bore', type=float, help='Override the placeholder bore diameter in mm.')
    parser.add_argument('--phase', type=float, default=0., help='Roller indexing offset as a fraction of one lap.')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    models = []
    for case in args.cases:
        profile = optimize_power(args.data, case)
        ring, centers, scale = build_ring(
            profile.outline, thickness=args.thickness, pocket_radius=args.pocket_radius,
            tip_height=args.tip_height, tip_radius=args.tip_radius,
            bore=args.bore if args.bore is not None else (55. if case == "convex" else 70.),
            phase=args.phase, edge_radius=args.edge_radius,
            bolt_circle=None if args.unmounted or case == 'convex' else args.bolt_circle,
            bolt_diameter=args.bolt_diameter, bolt_clock=args.bolt_clock,
            tip_thickness=args.tip_thickness or None, lightening=not args.solid_web,
        )
        if case == 'convex' and not args.unmounted:
            print('convex: mounting holes omitted because the five-bolt circle extends beyond the narrow ring')
        export_step(ring, args.output/f'{case}-48t.step')
        np.savetxt(args.output/f'{case}-roller-centers.csv', centers, delimiter=',',
                   header='x_mm,y_mm', comments='')
        ring.label = f'{case.capitalize()} · 48 teeth'
        models.append(ring)
        print(f'{case}: {profile.power:.2f} W, pitch scale {scale:.8f}, 48 verified roller seats and rounded tips')
    if args.show:
        from ocp_viewer import set_port, show
        set_port(args.port)
        separation = max(ring.bounding_box().size.X for ring in models) + 25
        show(*[Location((i * separation, 0, 0)) * ring for i, ring in enumerate(models)],
             names=[ring.label for ring in models])


if __name__ == '__main__':
    main()
