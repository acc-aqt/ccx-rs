"""cgx 2.24 batch runs and GIF assembly for the benchmark media (bench/models.py).

cgx draws into an X window even in batch mode, so it needs a display (XQuartz, DISPLAY=:0).
A script must end with `quit`, otherwise the window stays open; `hcpy png <name>` writes
<name>.png of the window into the folder cgx runs in.
"""

import os
import subprocess

SCRIPT = "script.fbd"
CAPTION_ROWS = 56  # cgx prints the script name below the plot frame
GIF_WIDTH = 600  # px
GIF_COLOURS = 128


def display():
    """The X display cgx draws into: $DISPLAY, or :0 (XQuartz) when it is unset."""
    return os.environ.get("DISPLAY", ":0")


def fixed_range(maximum):
    """cgx lines locking the colour bar to 0..maximum for every frame and dataset."""
    representation = "i" if maximum >= 100 else "e"
    return (f"min 0 {representation} l", f"max {maximum:.6g} {representation} l")


def run_batch(cgx, script, workdir, timeout=300):
    """Runs the cgx batch script text in workdir; the frames it writes land there, with the
    script-name caption below the plot frame cropped off."""
    (workdir / SCRIPT).write_text(script)
    result = subprocess.run(
        [str(cgx), "-b", SCRIPT],
        cwd=workdir,
        env=dict(os.environ, DISPLAY=display()),
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"cgx failed in {workdir}:\n{result.stdout[-2000:]}{result.stderr[-2000:]}"
        )
    if frames := sorted(map(str, workdir.glob("*.png"))):
        subprocess.run(
            ["magick", "mogrify", "-gravity", "south", "-chop", f"0x{CAPTION_ROWS}", *frames],
            check=True,
            capture_output=True,
        )


def assemble_gif(frames, gif, seconds=2.0):
    """Writes the PNG frames as one looping GIF, GIF_WIDTH wide, of the given loop duration,
    with a shared palette of GIF_COLOURS and frame differencing to keep the file small."""
    delay = max(1, round(100 * seconds / len(frames)))  # in 1/100 s
    subprocess.run(
        ["magick", "-delay", str(delay), "-loop", "0", *map(str, frames)]
        + ["-resize", f"{GIF_WIDTH}x", "+dither", "-colors", str(GIF_COLOURS)]
        + ["-layers", "OptimizePlus", str(gif)],
        check=True,
        capture_output=True,
    )
