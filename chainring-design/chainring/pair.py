"""Generate the matched 50T/34T prototype for a five-bolt 110 BCD spider."""
import argparse
from pathlib import Path

from build123d import export_step
import numpy as np

from .cad import build_ring
from .profiles import optimize_power


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('highw.avg'))
    parser.add_argument('--output', type=Path, default=Path('pair-output'))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    clock = 270.
    theta = np.deg2rad(clock + 72 * np.arange(5))
    bolts = 55 * np.column_stack((np.cos(theta), np.sin(theta)))
    for label, teeth, case, bore in [('outer',50,'tight',70.), ('inner',34,'inner',80.)]:
        inside = label == 'inner'
        result = optimize_power(args.data, case, teeth=teeth,
                                mount_centers=bolts if inside else None, mount_margin=12.)
        ring, centers, scale = build_ring(result.outline, teeth=teeth, bore=bore,
                                          bolt_clock=clock, scalloped=True, lightening=False,
                                          bore_rim_inset=10.5 if inside else 21.,
                                          minimum_bore_web=4.5 if inside else 8.)
        ring.label = f'{label.title()} {teeth}T'
        export_step(ring, args.output/f'{label}-{teeth}t.step')
        np.savetxt(args.output/f'{label}-roller-centers.csv', centers, delimiter=',',
                   header='x_mm,y_mm', comments='')
        print(f'{label} {teeth}T: support {result.lever.min():.2f}–{result.lever.max():.2f} mm; '
              f'ratio {result.lever.max()/result.lever.min():.4f}; pitch scale {scale:.7f}', flush=True)


if __name__ == '__main__':
    main()
