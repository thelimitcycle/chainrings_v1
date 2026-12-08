"""Orthographic engineering drawings from exported Open CASCADE solids."""
import argparse
from collections import Counter
from pathlib import Path

from build123d import Plane, import_step, section
from OCP.BRepAdaptor import BRepAdaptor_Surface
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection
import numpy as np

INK = '#1b2636'
DIM = '#385c70'


def dimension(ax, a, b, label, offset=(0, 0), *, vertical=False):
    a, b, offset = map(np.asarray, (a, b, offset))
    start, end = a + offset, b + offset
    if np.any(offset):
        for edge, tip in ((a, start), (b, end)):
            ax.plot(*np.vstack((edge, tip + .12 * offset)).T, color=DIM, lw=.55)
    ax.annotate('', xy=end, xytext=start,
                arrowprops={'arrowstyle': '<->', 'color': DIM, 'lw': .65,
                            'shrinkA': 0, 'shrinkB': 0})
    mid = (start + end) / 2
    ax.annotate(label, xy=mid, xytext=(-5, 0) if vertical else (0, 4),
                textcoords='offset points', ha='right' if vertical else 'center',
                va='center' if vertical else 'bottom', rotation=90 if vertical else 0,
                color=DIM, fontsize=8)


def projected_lines(part, viewpoint, up):
    """Project the STEP solid with Open CASCADE hidden-line removal."""
    view = part.drawing_view(viewpoint, up=up, look_at=(0, 0, 0))

    def sample(edges):
        lines = []
        for edge in edges:
            segments = 1 if edge.geom_type.name == 'LINE' else max(16, int(edge.length * 4))
            lines.append(np.array([tuple(edge.position_at(t))[:2]
                                   for t in np.linspace(0, 1, segments + 1)]))
        return lines

    return sample(view.visible), sample(view.hidden)


def draw(path):
    solid = import_step(path)
    box = solid.bounding_box()
    edges, _ = projected_lines(solid, (0, 0, 400), (0, 1, 0))
    iso_edges, _ = projected_lines(solid, (400, -400, 400), (0, 0, 1))
    if not edges or not iso_edges:
        raise RuntimeError(f'An Open CASCADE drawing view was empty for {path}')
    centers = np.loadtxt(path.with_name(path.stem.rsplit('-', 1)[0] + '-roller-centers' + '.csv'),
                         delimiter=',', skiprows=1)
    left, right = centers[:2]
    pitch = np.linalg.norm(right - left)
    midpoint = (left + right) / 2
    tangent = (right - left) / pitch
    outward = np.array([tangent[1], -tangent[0]])
    local = np.column_stack((tangent, outward))
    tooth_section = section(solid, section_by=Plane(origin=(*midpoint, 0), z_dir=(*tangent, 0)))
    section_lines = []
    for edge in tooth_section.edges():
        xyz = np.array([tuple(edge.position_at(t)) for t in np.linspace(0, 1, 81)])
        section_lines.append(np.column_stack(((xyz[:, :2] - midpoint) @ outward, xyz[:, 2])))
    local_edges = [(edge - midpoint) @ local for edge in edges]
    top_face = max((face for face in solid.faces() if face.geom_type.name == 'PLANE'
                    and face.normal_at().Z > .999), key=lambda face: face.area)
    interior = top_face.inner_wires()
    openings = [wire.edges()[0] for wire in interior
                if len(wire.edges()) == 1 and wire.edges()[0].geom_type.name == 'CIRCLE']
    bore_edge = max(openings, key=lambda edge: edge.radius, default=None)
    if bore_edge is not None and bore_edge.radius > 15:
        bore = bore_edge.radius
        bolts = [edge for edge in openings if edge != bore_edge]
    else:
        bore = None
        bolts = openings
    cylindrical = Counter(round(face.radius, 7) for face in solid.faces()
                          if face.geom_type.name == 'CYLINDER')
    radii = sorted(radius for radius, count in cylindrical.items() if count == len(centers))
    if len(radii) != 2:
        raise ValueError('Expected distinct tip and roller-pocket radii.')
    tip, pocket = radii
    rounds = [BRepAdaptor_Surface(face.wrapped).Torus().MinorRadius()
              for face in solid.faces() if face.geom_type.name == 'TORUS']
    thickness = box.size.Z

    fig = plt.figure(figsize=(11.7, 8.3), facecolor='white')
    title = path.stem.rsplit('-', 1)[0].title()
    fig.text(.055, .945, f'{title} {len(centers)}T chainring',
             fontsize=21, weight='bold', color=INK)
    fig.text(.055, .909, 'Prototype geometry  •  Dimensions in mm  •  Views not to scale',
             fontsize=10, color=DIM)
    front = fig.add_axes((.055, .14, .55, .70))
    detail = fig.add_axes((.64, .44, .31, .36))
    side = fig.add_axes((.07, .075, .50, .06))
    iso = fig.add_axes((.66, .095, .27, .29))
    for ax in [front, detail, side, iso]:
        ax.set_aspect('equal')
        ax.axis('off')

    front.add_collection(LineCollection(edges, colors=INK, linewidths=.75))
    front.plot(*np.vstack((centers, centers[0])).T, color=DIM, ls=(0, (4, 3)), lw=.5, alpha=.65)
    front.plot(0, 0, '+', color=DIM, ms=8, mew=.65)
    x0, y0, x1, y1 = box.min.X, box.min.Y, box.max.X, box.max.Y
    pad = max(box.size.X, box.size.Y) * .12
    dimension(front, (x0, y0), (x1, y0), f'{box.size.X:.2f} overall', (0, -pad * .55))
    dimension(front, (x0, y0), (x0, y1), f'{box.size.Y:.2f} overall', (-pad * .55, 0), vertical=True)
    if bore is not None:
        dimension(front, (-bore, 0), (bore, 0), f'Ø{2*bore:.2f} bore')
    else:
        front.text(0, 0, 'Scalloped opening', ha='center', va='center', fontsize=9, color=DIM)
    if bolts:
        bolt_center = np.array(tuple(bolts[0].arc_center)[:2])
        bolt_circle = np.linalg.norm(bolt_center)
        front.add_patch(plt.Circle((0, 0), bolt_circle, fill=False, color=DIM,
                                  linestyle=(0, (4, 3, 1, 3)), lw=.55))
        front.annotate(f'{len(bolts)} × Ø{2*bolts[0].radius:g} on Ø{2*bolt_circle:g} BCD',
                       xy=bolt_center, xytext=(.14, .96), textcoords='axes fraction',
                       fontsize=8, color=DIM, arrowprops={'arrowstyle': '->', 'lw': .65, 'color': DIM})
    else:
        front.text(.04, .95, 'Unmounted comparison profile', transform=front.transAxes,
                   fontsize=8, color=DIM)
    front.set(xlim=(x0-pad, x1+pad*.35), ylim=(y0-pad, y1+pad*.25))
    front.set_title('Top view', loc='left', fontsize=11, color=INK)

    detail.add_collection(LineCollection(local_edges, colors=INK, linewidths=1.05))
    detail.plot([-pitch/2, pitch/2], [0, 0], '+', color=DIM, ms=7, mew=.8)
    detail.plot([-pitch/2, pitch/2], [0, 0], ls='--', color=DIM, lw=.55)
    dimension(detail, (-pitch/2, 0), (pitch/2, 0), f'{pitch:.2f} roller pitch', (0, -6))
    cap_y = max(edge[:, 1].max() for edge in local_edges
                if np.all(np.abs(edge[:, 0]) < pitch/3) and np.all(edge[:, 1] > 0))
    for text, xy, target in [
        (f'R{tip:g} tip', (0, cap_y), (3.8, 6.0)),
        (f'R{pocket:g} roller seat', (-pitch/2, -pocket), (-11.5, 5.0)),
    ]:
        detail.annotate(text, xy=xy, xytext=target, fontsize=8, color=DIM,
                        arrowprops={'arrowstyle': '->', 'lw': .65, 'color': DIM})
    detail.set(xlim=(-12, 12), ylim=(-8, 8))
    detail.set_title('Tooth detail', loc='left', fontsize=11, color=INK)

    side.add_collection(LineCollection(section_lines, colors=INK, linewidths=.8))
    side.plot([-5, 4.4], [thickness/2, thickness/2], color=DIM, ls='--', lw=.45)
    dimension(side, (-4.5, 0), (-4.5, thickness), f'{thickness:.2f}', vertical=True)
    section_points = np.vstack(section_lines)
    tip_x = section_points[:, 0].max()
    tip_z = section_points[np.isclose(section_points[:, 0], tip_x, atol=1e-5, rtol=0), 1]
    tip_thickness = np.ptp(tip_z)
    if tip_thickness > .005:
        dimension(side, (tip_x, tip_z.min()), (tip_x, tip_z.max()),
                  f'{tip_thickness:.2f} tip', (1.05, 0), vertical=True)
    side.set(xlim=(-5.5, 5.8), ylim=(-.45, thickness+.55))
    side.set_title('Axial section through tooth center', loc='left', fontsize=10, color=INK)

    iso.add_collection(LineCollection(iso_edges, colors=INK, linewidths=.55))
    iso.autoscale()
    iso.margins(.08)
    iso.set_title('Isometric view', loc='left', fontsize=11, color=INK)
    notes = f'{len(centers)} roller seats  •  Curved flanks tangent to tip and roller seat'
    windows = len(interior) - len(openings)
    if windows and bore is not None:
        corner_radii = [edge.radius for wire in interior if len(wire.edges()) > 1
                        for edge in wire.edges() if edge.geom_type.name == 'CIRCLE']
        corner = f', R{min(corner_radii):g} corners' if corner_radii else ''
        notes += f'  •  {windows} through-windows{corner}'
    if rounds:
        notes += f'  •  R{rounds[0]:g} axial rim roundover'
    fig.text(.055, .035, notes, fontsize=9, color=DIM)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('models', nargs='+', type=Path)
    parser.add_argument('--output', type=Path, required=True, help='Multipage PDF output.')
    parser.add_argument('--png', type=Path, help='PNG preview of the first drawing.')
    args = parser.parse_args()
    with PdfPages(args.output) as pdf:
        for index, path in enumerate(args.models):
            fig = draw(path)
            pdf.savefig(fig)
            if index == 0 and args.png:
                fig.savefig(args.png, dpi=160)
            plt.close(fig)


if __name__ == '__main__':
    main()
