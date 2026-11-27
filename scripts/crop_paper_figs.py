"""Crop the original Figs. 1-12 out of YOUR copy of the paper (needs pdftoppm + PIL).

The paper is (c) American Meteorological Society and is not distributed with this repository.
Download it from https://doi.org/10.1175/1520-0469(1986)043<1559:NROAVT>2.0.CO;2 , then

  python scripts/crop_paper_figs.py path/to/HackSchubert1986.pdf   ->  paper_figs/figNN.png

The crop boxes are for the AMS journals-archive PDF (15 pages, 200 dpi).
paper_figs/ is git-ignored; make_paperstyle_figures.py uses it for side-by-side comparisons.
"""
import os
import subprocess
import tempfile

from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "paper_figs")

# figure: list of (pdf page, (left, top, right, bottom)) at 200 dpi, stacked vertically
BOXES = {
    1: [(2, (800, 1490, 1600, 2010))],
    2: [(3, (50, 195, 810, 745))],
    3: [(6, (800, 180, 1600, 800))],
    4: [(7, (150, 170, 1600, 1450))],
    5: [(8, (150, 170, 1600, 1420))],
    6: [(9, (150, 190, 800, 1200))],
    7: [(10, (180, 110, 1148, 2030)), (11, (400, 1800, 1600, 1990))],
    8: [(11, (150, 170, 1600, 1460))],
    9: [(12, (110, 1360, 800, 1990))],
    10: [(13, (100, 180, 800, 1245))],
    11: [(13, (810, 1510, 1600, 1990))],
    12: [(15, (100, 180, 800, 845))],
}


def main(PDF):
    os.makedirs(OUT, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdftoppm", "-r", "200", "-png", PDF, os.path.join(tmp, "pg")], check=True)
        pages = sorted(f for f in os.listdir(tmp) if f.endswith(".png"))
        width = len(pages[0].split("-")[1].split(".")[0])
        for fig, parts in BOXES.items():
            ims = [Image.open(os.path.join(tmp, f"pg-{p:0{width}d}.png")).crop(box) for p, box in parts]
            w = max(im.width for im in ims)
            canvas = Image.new("RGB", (w, sum(im.height for im in ims)), "white")
            y = 0
            for im in ims:
                canvas.paste(im, ((w - im.width) // 2, y))
                y += im.height
            canvas.save(os.path.join(OUT, f"fig{fig:02d}.png"))
            print("wrote", f"fig{fig:02d}.png", canvas.size)


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
