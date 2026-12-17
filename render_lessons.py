"""Run the reviewed plotting blocks locally. Never run embedded Python during publication."""
import argparse
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent


def draw(start: int, end: int) -> None:
    for n in range(start, end + 1):
        slug = {6: "flow", 8: "width"}.get(n, f"chapter-{n:02}")
        source = ROOT / "content" / f"{slug}.md"
        code, = re.findall(rf"<!--plot:{n:02}-->\s*~~~python\n(.*?)\n~~~", source.read_text(encoding="utf-8"), re.S)
        print(f"Chapter {n}", flush=True)
        with plt.rc_context():
            scope = {}
            exec(compile(code.removesuffix("plt.show()"), str(source), "exec"), scope)
            fig = scope["fig"]
            fig.savefig(ROOT / "docs" / "assets" / f"lesson-{n:02}.png", dpi=160)
            plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=1)
    parser.add_argument("--end", type=int, default=45)
    args = parser.parse_args()
    draw(args.start, args.end)
