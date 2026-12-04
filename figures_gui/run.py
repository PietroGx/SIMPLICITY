"""Run a studio script against THIS checkout's simplicity/.

    python -I figures_gui/run.py figures_gui/compute.py [ARGS...]

-I keeps the script's directory and the cwd off sys.path, so `import
simplicity` finds the editable install, which points at whichever checkout ran
`pip install -e`. A script whose own code is hashed into a cache key
(compute.py, export_transmissions.py, fig1.py) cannot gain the fix itself
without moving that key, so its launchers start it through here. With one
checkout, as on the cluster, the same files are imported either way.
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__.split("\n\n")[1])
    script = os.path.abspath(sys.argv[1])
    if os.path.dirname(os.path.realpath(script)) != os.path.realpath(HERE):
        sys.exit(f"run.py: {sys.argv[1]} is not a script of this checkout ({HERE})")
    sys.argv = sys.argv[1:]
    sys.path[:0] = [HERE, ROOT]
    runpy.run_path(script, run_name="__main__")


if __name__ == "__main__":
    main()
