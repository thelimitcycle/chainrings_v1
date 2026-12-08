"""Load a STEP model into a running OCP CAD Viewer."""

import argparse
import os
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step_file", type=Path, help="Path to the STEP file to display")
    parser.add_argument("--port", type=int, default=3939)
    args = parser.parse_args()

    if not args.step_file.is_file():
        parser.error(f"STEP file not found: {args.step_file}")

    os.environ.setdefault("MPLCONFIGDIR", str(PROJECT_DIR / ".venv/var/matplotlib"))
    from build123d import import_step
    from ocp_viewer import set_port, show

    set_port(args.port)
    show(import_step(args.step_file), names=[args.step_file.stem])


if __name__ == "__main__":
    main()
