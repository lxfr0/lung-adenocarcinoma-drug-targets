"""Apply the publication palette to the Figure 1 and Figure 6 vector schematics.

Author: Alexander Rahman.
"""

import argparse
from pathlib import Path
import re

import fitz


HERE = Path(__file__).resolve().parent
DEFAULT_OUTPUT = HERE.parents[1] / "results" / "luad_external_validation_figures"
COLOR = re.compile(rb"(?<!\S)([.\d]+)\s+([.\d]+)\s+([.\d]+)\s+(rg|RG)(?=\s|$)")
WORKFLOW = {
    "11135F": "223747", "E71ED2": "527187", "FBF0FB": "F2F6F8",
    "08796E": "377568", "6F2FDB": "536A82", "F2ECFB": "EEF3F6", "E31B23": "A3423F",
}
MECHANISM = {
    "355A9A": "395975", "ADC4EA": "C5D4DF", "6F95C4": "7F9BAF", "567FB0": "5D7F98",
    "ABD8C3": "C6DCD2", "478F7C": "638A7E", "276E62": "3C6B60", "EAF4EF": "F1F6F3",
    "FBE9DF": "F7EDE7", "F5CAB9": "E9CABB", "F2BCAB": "E3BFAE", "C97764": "BA7F6E",
    "CE8974": "BE9180", "D7E5F1": "E3EBF1", "F3B552": "D9AA61", "B57218": "94682E",
    "774F8E": "6D5D80", "A4314A": "943F4B",
}


def recolor(origin, output, palette):
    with fitz.open(origin) as document:
        changes = 0
        for page in document:
            for stream_xref in page.get_contents():
                stream = document.xref_stream(stream_xref)

                def replace(match):
                    nonlocal changes
                    rgb = "".join(f"{round(float(value)*255):02X}" for value in match.groups()[:3])
                    if rgb not in palette:
                        return match[0]
                    changes += 1
                    result = palette[rgb]
                    components = [f"{int(result[i:i+2], 16)/255:.6f}" for i in (0, 2, 4)]
                    return " ".join(components).encode("ascii") + b" " + match[4]

                adjusted = COLOR.sub(replace, stream)
                if adjusted != stream:
                    document.update_stream(stream_xref, adjusted)
        if changes == 0:
            raise ValueError(f"No schematic colors updated in {origin}")
        document.save(output, garbage=3, deflate=True)
    with fitz.open(origin) as original, fitz.open(output) as styled:
        assert [page.get_text() for page in original] == [page.get_text() for page in styled]
        assert [page.rect for page in original] == [page.rect for page in styled]
    print(output.name, changes, "recolored vector commands")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assets", type=Path, default=HERE / "assets")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    recolor(args.assets / "lung_workflow.pdf", args.output / "workflow_journal.pdf", WORKFLOW)
    recolor(args.assets / "mechanism.pdf", args.output / "mechanism_journal.pdf", MECHANISM)


if __name__ == "__main__":
    main()
