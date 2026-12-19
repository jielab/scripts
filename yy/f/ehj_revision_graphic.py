"""Fill the native PowerPoint shapes in the two CAD graphical abstract layouts."""
import argparse
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.dom.minidom import parseString
from zipfile import ZipFile

import pandas as pd


def render(source, out, *, final=False):
    with pd.ExcelFile(source) as book:
        windows = book.parse("windows").set_index("window")
        scores = book.parse("score_density").drop_duplicates("history").set_index("history")
        odds = book.parse("first_year_effects").set_index("model").loc["Age, sex and lipid treatment"]
        if final:
            ldl = book.parse("bwas_priority").query(
                "trait == 'cvd_cad' and marker == 'bb_LDL' and layer == 'bbc' "
                "and model == 'basic' and contrast == 'C-A'"
            ).squeeze(axis=0)
        else:
            remote = book.parse("Target comparisons").set_index("contrast").loc["Both ≥5 y"]

    assets = Path(__file__).with_name("assets")
    template = assets / ("cad_graphic_layout.pptx" if final else "cad_history_layout.pptx")
    slide_path = "ppt/slides/slide1.xml"
    notes_path = "ppt/notesSlides/notesSlide1.xml"
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(template) as original, TemporaryDirectory(dir=out.parent) as tmp:
        slide = parseString(original.read(slide_path))
        shapes = defaultdict(list)
        for shape in slide.getElementsByTagName("p:spTree")[0].childNodes:
            if shape.nodeName in ("p:sp", "p:cxnSp"):
                name = shape.getElementsByTagName("p:cNvPr")[0].getAttribute("name")
                shapes[name].append(shape)

        def write(name, text, index=0, line=0):
            paragraph = shapes[name][index].getElementsByTagName("a:p")[line]
            paragraph.getElementsByTagName("a:t")[0].firstChild.data = text

        def position(name, index=0):
            transform = shapes[name][index].getElementsByTagName("a:xfrm")[0]
            return transform.getElementsByTagName("a:off")[0]

        def extent(name, index=0):
            transform = shapes[name][index].getElementsByTagName("a:xfrm")[0]
            return transform.getElementsByTagName("a:ext")[0]

        full = windows.loc["Full follow-up"]
        write("Discordant cases", f"{int(full.prior):,} of {int(full.N):,}")
        write("Discordant proportion", f"in linked records ({100 * full.fraction:.1f}%).", line=2)
        replacements = {}
        if final:
            write("Years apart", f"{ldl.HR_A:.2f} with hospital exclusions alone", line=1)
            write("Years apart", f"{ldl.HR_B:.2f} after also excluding self-reported CAD", line=2)
        else:
            write("Years apart", f"Remote histories: blood drawn {remote.median_years_REF_before:.1f} years")
            write("Years apart", f"after prior CAD and {remote.median_years_hospital_after:.1f} years before coding.", line=1)
            notes = parseString(original.read(notes_path))
            for node in notes.getElementsByTagName("a:t"):
                if node.firstChild:
                    node.firstChild.data = node.firstChild.data.format(
                        fraction=full.fraction, remote_count=int(remote.ref_prior_qualifying)
                    )
            replacements[notes_path] = notes.toxml(encoding="UTF-8")

        for i, window in enumerate(("First year", "First ten years")):
            row = windows.loc[window]
            write("Fraction with earlier CAD", f"{100 * row.fraction:.1f}%", i)
            write("Number with earlier evidence", f"{int(row.prior):,} of {int(row.N):,} hospital-defined incident cases", i)
            width = int(extent("All hospital cases", i).getAttribute("cx"))
            extent("Documented prior cases", i).setAttribute("cx", str(round(width * row.fraction)))

        axis_start = int(position("NMR axis").getAttribute("x"))
        axis_width = int(extent("NMR axis").getAttribute("cx"))
        for i, group in enumerate(("Prior CAD", "No prior evidence")):
            row = scores.loc[group]
            low, median, high = (round(axis_start + axis_width * row[q]) for q in ("q25", "median", "q75"))
            position("Score interquartile range", i).setAttribute("x", str(low))
            extent("Score interquartile range", i).setAttribute("cx", str(high - low))
            position("Quartile cap", 2 * i).setAttribute("x", str(low))
            position("Quartile cap", 2 * i + 1).setAttribute("x", str(high))
            for name in ("Score median", "Score median value"):
                width = int(extent(name, i).getAttribute("cx"))
                position(name, i).setAttribute("x", str(median - width // 2))
            write("Score median value", f"{row['median']:.2f}", i)
        write("Adjusted association", f"OR {odds.OR:.2f} (95% CI {odds.lower:.2f}–{odds.upper:.2f}) per 0.10 higher score")

        replacements[slide_path] = slide.toxml(encoding="UTF-8")
        staged = Path(tmp) / out.name
        with ZipFile(staged, "w") as deck:
            for part in original.infolist():
                content = replacements.get(part.filename)
                deck.writestr(part, original.read(part) if content is None else content)
        staged.replace(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    render(args.source, args.output)
