"""Launcher: ``lverage-gui <output-dir>``.

The folder is an Lverage output folder, or a parent folder of run folders.
"""

import argparse
import importlib.util
from pathlib import Path
import subprocess
import sys

from lverage.gui.theme import theme_flags


def main(argv=None):
    """Launch the Streamlit viewer for an output folder.

    Parameters
    ----------
    argv : sequence of str, optional
        Command-line arguments; defaults to ``sys.argv[1:]``.

    Returns
    -------
    int
        The exit code of the Streamlit process.

    Raises
    ------
    SystemExit
        With code 2 if the folder does not exist or streamlit is not installed.
    """
    parser = argparse.ArgumentParser(
        prog="lverage-gui", description="Browse an Lverage output folder, or a parent folder of "
                    "run folders (any subfolder holding results.csv, errors.csv or "
                    "metadata.json).")
    parser.add_argument(
        "output_dir",
        help="an Lverage output folder, or a parent folder holding run folders "
             "with any names (the newest is shown first)")
    parser.add_argument("--port", type=int, default=None)
    parser.add_argument(
        "--host", default="localhost",
        help="address to listen on; use 0.0.0.0 to allow other machines "
             "(exposes results on the network)")
    args = parser.parse_args(argv)
    args.output_dir = str(Path(args.output_dir).expanduser())
    if not Path(args.output_dir).is_dir():
        print(f"error: not a directory: {args.output_dir}", file=sys.stderr)
        raise SystemExit(2)
    if importlib.util.find_spec("streamlit") is None:
        print("Install the GUI extra: pip install 'lverage[gui]'", file=sys.stderr)
        raise SystemExit(2)
    app_path = Path(__file__).with_name("app.py")
    port_args = ["--server.port", str(args.port)] if args.port is not None else []
    completed = subprocess.run([sys.executable, "-m", "streamlit", "run", str(app_path),
                                "--server.address", args.host,
                                "--browser.gatherUsageStats", "false",
                                *theme_flags(),
                                *port_args, "--", args.output_dir])
    return completed.returncode


if __name__ == "__main__":
    sys.exit(main())
