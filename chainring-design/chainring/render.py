"""Render a browser-friendly preview of Open CASCADE STEP solids."""
import argparse
from pathlib import Path

from build123d import import_step
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('models', nargs='+', type=Path)
    parser.add_argument('--same-scale', action='store_true', help='Use a common view scale for all models.')
    parser.add_argument('--output', type=Path, default=Path('chainrings.png'))
    args = parser.parse_args()
    fig, axes = plt.subplots(1, len(args.models), squeeze=False,
                             figsize=(5 * len(args.models), 5.6), layout='constrained')
    fig.suptitle('Chainring prototypes', fontsize=18, weight='bold')
    tilt = np.deg2rad(25)
    view = np.array([[1, 0, 0], [0, np.cos(tilt), -np.sin(tilt)],
                     [0, np.sin(tilt), np.cos(tilt)]])
    extents = []
    for path, ax in zip(args.models, axes[0]):
        part = import_step(path)
        if len(part.solids()) != 1 or not part.is_valid:
            raise RuntimeError(f'Invalid STEP solid: {path}')
        points, indices = part.tessellate(.15)
        transformed = np.array([tuple(p) for p in points]) @ view.T
        triangles = transformed[np.asarray(indices)]
        normal = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
        length = np.linalg.norm(normal, axis=1)
        active = (length > 1e-10) & (normal[:, 2] > 0)
        triangles = triangles[active]
        normal = normal[active] / length[active, None]
        light = .65 + .35 * np.clip(normal @ np.array([-.3, .45, .84]), 0, 1)
        depth = np.argsort(triangles[:, :, 2].mean(axis=1))
        color = np.array([.13, .55, .58])
        ax.add_collection(PolyCollection(
            triangles[depth, :, :2], facecolors=light[depth, None] * color,
            edgecolors='face', linewidths=.15,
        ))
        ax.set(title=path.stem.replace('-', ' ').title(), aspect='equal')
        ax.autoscale()
        ax.margins(.08)
        ax.axis('off')
        extents.append((ax.get_xlim(), ax.get_ylim()))
    if args.same_scale:
        all_extents = np.array(extents)
        lower = all_extents[:, :, 0].min(axis=0)
        upper = all_extents[:, :, 1].max(axis=0)
        for ax in axes[0]:
            ax.set(xlim=(lower[0], upper[0]), ylim=(lower[1], upper[1]))
    fig.savefig(args.output, dpi=160)


if __name__ == '__main__':
    main()
