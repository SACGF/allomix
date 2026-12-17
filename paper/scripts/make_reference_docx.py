#!/usr/bin/env python3
"""Write paper/reference.docx, the Word template pandoc styles the manuscript with.

The target journal (JMD, see paper/jmd_guide.md) sets no body font, so the font stays
vibepaper's default, Times New Roman 12 pt. Its guide asks for revisions in Word,
double-spaced, with line numbers, which this template adds. Starts from vibepaper's own
reference.docx, following the vibepaper README ("Journal formatting").

Usage (from the repo root):
    python paper/scripts/make_reference_docx.py
"""

import re
import zipfile
from pathlib import Path

from vibepaper.build import default_reference_doc

FONT, SIZE_PT, DOUBLE_SPACED, LINE_NUMBERS = "Times New Roman", 12, True, True

OUT = Path("paper/reference.docx")


def main() -> None:
    """Write OUT from vibepaper's default reference.docx with the settings above."""
    src = default_reference_doc(Path("build"))
    with zipfile.ZipFile(src) as zin, zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            xml = zin.read(item.filename).decode()
            if item.filename.startswith("word/theme/"):  # body and heading font
                xml = re.sub(
                    r'(<a:(?:major|minor)Font>\s*<a:latin typeface=")[^"]*"', rf'\g<1>{FONT}"', xml
                )
            if item.filename == "word/styles.xml":  # body size, in half-points
                xml = re.sub(
                    r'(<w:rPrDefault>.*?<w:sz w:val=")\d+(" />\s*<w:szCs w:val=")\d+',
                    rf"\g<1>{SIZE_PT * 2}\g<2>{SIZE_PT * 2}",
                    xml,
                    count=1,
                    flags=re.S,
                )
                if DOUBLE_SPACED:
                    xml = re.sub(
                        r"(<w:pPrDefault>\s*<w:pPr>\s*<w:spacing )",
                        r'\1w:line="480" w:lineRule="auto" ',
                        xml,
                        count=1,
                    )
            if item.filename == "word/document.xml" and LINE_NUMBERS:
                xml = xml.replace(
                    "<w:sectPr>",
                    '<w:sectPr><w:lnNumType w:countBy="1" w:restart="continuous" />',
                    1,
                )
            zout.writestr(item, xml)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
