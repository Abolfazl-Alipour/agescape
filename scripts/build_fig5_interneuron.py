"""Figure 5: interneuron replication (KEEP, do not rebuild).

Copies the existing figures-v2/fig4-interneuron.pdf to
figures-v3/fig5-interneuron.pdf unchanged (verified by md5), and renders
a PNG at 200 dpi for the Google Doc. The tex caption already exists
(final-plos-one.tex, line 374); renumbering happens at insertion, not here.
"""
import sys
import hashlib
import shutil
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "report" / "plos-one" / "figures-v3"
SRC = REPO / "report" / "plos-one" / "figures-v2" / "fig4-interneuron.pdf"


def md5(p):
    return hashlib.md5(p.read_bytes()).hexdigest()


def main():
    assert SRC.exists(), f"missing source figure {SRC}"
    OUT.mkdir(parents=True, exist_ok=True)
    dst = OUT / "fig5-interneuron.pdf"
    shutil.copy2(SRC, dst)
    assert md5(dst) == md5(SRC), "copy differs from source"
    print(f"copied {SRC} -> {dst}  {dst.stat().st_size} bytes  "
          f"md5 {md5(dst)}")
    # Render a 200 dpi PNG for the Doc (pdftoppm is the only tool used).
    png = OUT / "fig5-interneuron.png"
    try:
        subprocess.run(["pdftoppm", "-png", "-r", "200", "-singlefile",
                        str(dst), str(png.with_suffix(""))],
                       check=True, capture_output=True, text=True)
        print(f"wrote {png}  {png.stat().st_size} bytes")
    except (FileNotFoundError, subprocess.CalledProcessError) as e:
        print(f"WARNING: pdftoppm unavailable or failed ({e}); "
              f"PNG not rendered. The PDF is the deliverable; render the "
              f"PNG at insertion time.")


if __name__ == "__main__":
    main()
