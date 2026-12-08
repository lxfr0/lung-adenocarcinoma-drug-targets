"""Arrange the original vector workflow panels into the four stages of Figure 1.

Author: Alexander Rahman.
"""

import argparse
from collections import Counter
from math import hypot
from pathlib import Path

import fitz


HERE = Path(__file__).resolve().parent
DEFAULT_OUTPUT = HERE.parents[1] / "results" / "luad_external_validation_figures"
LINE = (0.32, 0.44, 0.53)
INK = (0.13, 0.22, 0.28)
PAGE = fitz.Rect(0, 0, 466, 324)
PANELS = [
    (fitz.Rect(30, 6.42, 216, 49.58), 137, 3, 192),
    (fitz.Rect(17, 60.47, 229, 186.53), 5, 59, 214),
    (fitz.Rect(10, 196.47, 236, 317.53), 247, 59, 214),
    (fitz.Rect(10, 327.47, 236, 438.53), 5, 210, 214),
    (fitz.Rect(10, 444.47, 236, 515.53), 247, 229, 214),
]


def words(page, clip=None):
    return Counter(row[4] for row in page.get_text("words", clip=clip))


def connector(page, points):
    """Draw a muted arrow between two panel boundaries."""
    shape = page.new_shape()
    vertices = [fitz.Point(*point) for point in points]
    shape.draw_polyline(vertices)
    shape.finish(color=LINE, width=.85, closePath=False, lineCap=1, lineJoin=1)
    shape.commit()
    base, end = vertices[-2:]
    dx, dy = end.x-base.x, end.y-base.y
    length = hypot(dx, dy)
    ux, uy = dx/length, dy/length
    tip_left = fitz.Point(end.x-5*ux-2.2*uy, end.y-5*uy+2.2*ux)
    tip_right = fitz.Point(end.x-5*ux+2.2*uy, end.y-5*uy-2.2*ux)
    shape = page.new_shape()
    shape.draw_polyline([end, tip_left, tip_right])
    shape.finish(color=LINE, fill=LINE, width=.4, closePath=True)
    shape.commit()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assets", type=Path, default=HERE / "assets")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT,
                        help="Directory containing workflow_journal.pdf from style_schematics.py")
    args = parser.parse_args()
    with fitz.open(args.assets / "lung_workflow.pdf") as original, fitz.open(
        args.output / "workflow_journal.pdf"
    ) as recolored:
        assert words(original[0]) == words(recolored[0])
        assert sum((words(recolored[0], panel[0]) for panel in PANELS), Counter()) == words(original[0])
        with fitz.open() as output:
            page = output.new_page(width=PAGE.width, height=PAGE.height)
            cards = []
            for source, x, y, width in PANELS:
                target = fitz.Rect(x, y, x+width, y+source.height*width/source.width)
                page.show_pdf_page(target, recolored, 0, clip=source)
                cards.append(target)
            title, first, second, third, fourth = cards
            connector(page, [(title.x0+title.width/2, title.y1+1),
                             (title.x0+title.width/2, 52.25),
                             (first.x0+first.width/2, 52.25),
                             (first.x0+first.width/2, first.y0-1.5)])
            connector(page, [(first.x1+3, 119), (second.x0-3, 119)])
            connector(page, [(second.tl.x+second.width/2, second.y1+2),
                             (second.tl.x+second.width/2, 194),
                             (third.tl.x+third.width/2, 194),
                             (third.tl.x+third.width/2, third.y0-3)])
            connector(page, [(third.x1+3, 264), (fourth.x0-3, 264)])
            for letter, card in zip("abcd", cards[1:]):
                page.insert_text((card.x0+7, card.y0+13), letter, fontsize=8.5,
                                 fontname="hebo", color=INK)
            visible_words = words(page)
            assert visible_words == words(original[0]) + Counter("abcd"), (
                words(original[0]) - visible_words, visible_words - words(original[0])
            )
            output.save(args.output / "workflow_connected.pdf", garbage=4, deflate=True)


if __name__ == "__main__":
    main()
