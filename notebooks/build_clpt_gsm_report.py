#!/usr/bin/env python3
"""Combine a notebook's exported CLPT/GSM results into a vector PDF report.

Requires reportlab and pypdf. Pass --font-dir with a DejaVu TTF directory if
DejaVu is not installed through matplotlib or in the standard system paths.
"""

from __future__ import annotations

import argparse
import csv
import html
import importlib.util
import json
import math
import re
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A3, A4, landscape
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import BaseDocTemplate, Flowable, Frame, KeepTogether, NextPageTemplate, PageBreak, PageTemplate, Paragraph, Table, TableStyle


MODELS = ("LCDM", "Symmetron", "SymmetronFull")
LABELS = {"LCDM": "ΛCDM", "Symmetron": "Symmetron", "SymmetronFull": "SymmetronFull"}
INK = colors.HexColor("#263645")
TEAL = colors.HexColor("#176B87")
MUTED = colors.HexColor("#596B79")
PALE = colors.HexColor("#EDF4F6")
RULE = colors.HexColor("#D5DFE4")
FIGURES = (
    ("clpt_correlations", "Real-space CLPT correlations",
     "Matter and tracer correlations weighted by r². Rows identify redshift; colors identify gravity model. "
     "Vertical scales are shared within each quantity, making the amplitude evolution visible."),
    ("clpt_relative_to_lcdm", "CLPT differences from LCDM",
     "Signed percentage differences from LCDM at the same redshift. Vertical scales are independent across epochs. "
     "Gaps mark masked LCDM denominators near zeros; read excursions with the signed amplitude curves."),
    ("gsm_multipoles", "GSM correlation multipoles",
     "Monopole, quadrupole and hexadecapole, weighted by s². These are configuration-space correlation multipoles. "
     "Vertical scales are shared within each multipole."),
    ("gsm_relative_to_lcdm", "GSM differences from LCDM",
     "Multipole percentage differences from LCDM at the same epoch. Vertical scales are independent across epochs. "
     "Large ratios near a zero can accompany a small absolute correlation change."),
    ("symmetron_full_over_fast", "Full versus fast Symmetron kernels",
     "SymmetronFull / Symmetron at each epoch; the dashed line marks equality. Vertical scales are independent. "
     "The fast-model denominator has its own zero mask. See the generated explanation for the linear-spectrum comparison."),
    ("pairwise_velocities", "CLPT pairwise velocity moments",
     "Mean radial velocity and parallel/transverse central variances. Negative mean velocity denotes infall. "
     "The transverse variance describes one component. Columns share their vertical scales."),
)


def register_fonts(requested: Path | None) -> None:
    candidates = [requested] if requested else []
    spec = importlib.util.find_spec("matplotlib")
    if spec and spec.origin:
        candidates.append(Path(spec.origin).parent / "mpl-data/fonts/ttf")
    candidates += [Path("/usr/share/fonts/truetype/dejavu"), Path("/Library/Fonts")]
    directory = next((p for p in candidates if p and (p / "DejaVuSans.ttf").is_file()), None)
    if directory is None:
        raise FileNotFoundError("Pass --font-dir with a directory containing the DejaVu Sans TTF fonts.")
    for name, filename in (("Report", "DejaVuSans.ttf"), ("Report-Bold", "DejaVuSans-Bold.ttf"),
                           ("Report-Italic", "DejaVuSans-Oblique.ttf"),
                           ("Report-BoldItalic", "DejaVuSans-BoldOblique.ttf"),
                           ("Report-Mono", "DejaVuSansMono.ttf")):
        pdfmetrics.registerFont(TTFont(name, str(directory / filename)))
    pdfmetrics.registerFontFamily("Report", normal="Report", bold="Report-Bold",
                                  italic="Report-Italic", boldItalic="Report-BoldItalic")


def normalize(text: str) -> str:
    return text.replace("–", "-").replace("—", "-").replace("‑", "-")


def math_markup(latex: str) -> str:
    text = normalize(latex).replace(r"\,", " ")
    text = re.sub(r"\\mathrm\{([^{}]*)\}", r"\1", text)
    text = re.sub(r"\\rm\s*", "", text)
    for command, symbol in ((r"\beta", "β"), (r"\xi", "ξ"), (r"\sigma", "σ"),
                            (r"\Lambda", "Λ"), (r"\parallel", "∥"), (r"\perp", "⊥")):
        text = text.replace(command, symbol)
    text = html.escape(text)
    text = re.sub(r"\^\{([^{}]*)\}", r"<super>\1</super>", text)
    text = re.sub(r"_\{([^{}]*)\}", r"<sub>\1</sub>", text)
    text = re.sub(r"_([A-Za-z0-9])", r"<sub>\1</sub>", text)
    text = re.sub(r"\^([0-9])", r"<super>\1</super>", text)
    if any(token in text for token in ("\\", "{", "}", "^", "_")):
        raise ValueError(f"Unsupported report math: {latex}")
    return text


def inline_markup(text: str) -> str:
    parts = re.split(r"(\$[^$]+\$)", normalize(text))
    text = "".join(math_markup(p[1:-1]) if p.startswith("$") else html.escape(p) for p in parts)
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    return re.sub(r"`([^`]+)`", r'<font name="Report-Mono">\1</font>', text)


def percent(value: str, valid: str) -> str:
    if valid != "1":
        return "masked"
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("A valid CSV percentage must be finite.")
    if abs(number) < 5e-12:
        return "0.00%"
    return f"{number:+.2f}%" if abs(number) >= 0.01 else f"{number:+.2g}%"


CONVERGENCE_QUANTITIES = (("clpt", "xi_matter"), ("clpt", "xi_tracer"),
                          ("gsm", "xi0"), ("gsm", "xi2"), ("gsm", "xi4"))


def convergence_data(metadata):
    """Read current summaries, retaining support for older per-curve exports."""
    summary = metadata.get("convergence_summary")
    if summary is None:
        coarse = metadata["plot_profile"]
        available = coarse != "fine" and "fine" in metadata["parameters"]
        summary = dict(available=available, coarse_profile=coarse, fine_profile="fine",
                       curve_comparisons=metadata.get("resolution_summary", []) if available else [],
                       gravity_difference_comparisons=[],
                       reason="A distinct coarse/fine comparison was not exported.")
    if not summary["available"]:
        return summary
    epochs = metadata["redshifts"]
    for name, models in (("curve_comparisons", MODELS), ("gravity_difference_comparisons", MODELS[1:])):
        records = summary.get(name, [])
        if name == "gravity_difference_comparisons" and not records and "convergence_summary" not in metadata:
            # Older exports contain only the first comparison.
            continue
        expected = {(z, model, table, column) for z in epochs for model in models
                    for table, column in CONVERGENCE_QUANTITIES}
        keys = {(row["z"], row["model"], row["table"], row["column"]) for row in records}
        if keys != expected or len(keys) != len(records):
            raise ValueError(f"Incomplete or duplicate {name}; rerun the notebook's convergence/export cells.")
        for row in records:
            value = row["peak_normalized_change_percent"]
            if value is not None and math.isfinite(value) and value < 0:
                raise ValueError("An absolute normalized convergence change cannot be negative.")
    return summary


def change_number(value):
    return f"{value:.3g}" if value is not None and math.isfinite(value) else "n/a"


def build_report(input_dir: Path, output: Path, scratch: Path, font_dir: Path | None = None) -> Path:
    """Paginate the current exports and preserve the original six vector figures."""
    register_fonts(font_dir)
    metadata = json.loads((input_dir / "parameters_and_columns.json").read_text())
    explanation = (input_dir / "explanation.md").read_text()
    with (input_dir / "percentage_differences.csv").open(newline="") as stream:
        percentages = list(csv.DictReader(stream))
    with (input_dir / "velocity_table.csv").open(newline="") as stream:
        velocities = list(csv.DictReader(stream))
    epochs = sorted(metadata["redshifts"], reverse=True)
    if not epochs or len(epochs) != len(set(epochs)):
        raise ValueError("The report needs at least one distinct computed redshift.")
    expected_percentages = {(z, table, quantity) for z in epochs for table, quantity in
                            (("clpt", "xi_tracer"), ("gsm", "xi0"), ("gsm", "xi4"))}
    percentage_entries = {(float(row["redshift"]), row["table"], row["quantity"]): row for row in percentages}
    velocity_entries = {(float(row["redshift"]), row["model"]): row for row in velocities}
    if set(percentage_entries) != expected_percentages or len(percentages) != len(percentage_entries):
        raise ValueError("Percentage rows do not match the exported redshifts and quantities.")
    if set(velocity_entries) != {(z, model) for z in epochs for model in MODELS} or len(velocities) != len(velocity_entries):
        raise ValueError("Velocity rows do not match the exported redshifts and models.")
    for stem, _, _ in FIGURES:
        if not (input_dir / f"{stem}.pdf").is_file():
            raise FileNotFoundError(input_dir / f"{stem}.pdf")
    summary = metadata["generated_summaries"]
    percent_separation = summary["percentage_separation_Mpc_h"]
    velocity_separation = summary["velocity_separation_Mpc_h"]
    profile = metadata["plot_profile"]
    parameters = next(iter(metadata["parameters"][profile].values()))["LCDM"]
    convergence = convergence_data(metadata)
    body = ParagraphStyle("Body", fontName="Report", fontSize=10.2, leading=14.2,
                          textColor=INK, spaceAfter=9, allowWidows=0, allowOrphans=0)
    small = ParagraphStyle("Small", parent=body, fontSize=9, leading=12.8, textColor=MUTED)
    heading = ParagraphStyle("Heading", parent=body, fontName="Report-Bold", fontSize=15,
                             leading=19, spaceBefore=9, spaceAfter=11, textColor=TEAL, keepWithNext=True)
    title_style = ParagraphStyle("Title", parent=body, fontName="Report-Bold", fontSize=27,
                                 leading=32, spaceAfter=15, keepWithNext=True)
    cell_style = ParagraphStyle("Cell", parent=body, fontSize=9, leading=12, spaceAfter=0)
    numeric_style = ParagraphStyle("Numeric", parent=cell_style, alignment=TA_CENTER)
    header_style = ParagraphStyle("HeaderCell", parent=cell_style, fontName="Report-Bold", textColor=colors.white)
    width = A4[0]-88
    placements, bookmarks = [], []
    scratch.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    base_path = scratch / "report_layout.pdf"

    class NumberedCanvas(canvas.Canvas):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.states = []

        def showPage(self):
            self.states.append(dict(self.__dict__))
            self._startPage()

        def save(self):
            states = list(self.states)
            for state in states:
                self.__dict__.update(state)
                page_width, _ = self._pagesize
                self.setStrokeColor(RULE)
                self.line(44, 42, page_width-44, 42)
                self.setFillColor(MUTED)
                self.setFont("Report", 8)
                footer = "z = " + ", ".join(f"{z:g}" for z in sorted(epochs)) + f"   |   {profile} profile"
                if pdfmetrics.stringWidth(footer, "Report", 8) > page_width-150:
                    footer = f"{len(epochs)} computed redshifts   |   {profile} profile"
                self.drawString(44, 26, footer)
                self.drawRightString(page_width-44, 26, f"{self._pageNumber} / {len(states)}")
                canvas.Canvas.showPage(self)
            canvas.Canvas.save(self)

    class ReportDocument(BaseDocTemplate):
        def afterFlowable(self, flowable):
            label = getattr(flowable, "report_label", None)
            if label:
                bookmarks.append((label, self.page-1))

    class VectorPlotSlot(Flowable):
        keepWithNext = True

        def __init__(self, path):
            super().__init__()
            self.path = path
            self.width, self.height = landscape(A3)[0]-88, 620

        def draw(self):
            x, y = self.canv.absolutePosition(0, 0)
            placements.append((self.canv.getPageNumber()-1, self.path, (x, y, self.width, self.height)))

    def page_header(c, doc):
        page_width, page_height = c._pagesize
        c.saveState()
        c.setFillColor(TEAL)
        c.rect(0, page_height-8, page_width, 8, fill=1, stroke=0)
        c.setFont("Report-Bold", 8.5)
        c.setFillColor(MUTED)
        c.drawString(44, page_height-34, "CLPT / GSM   |   LCDM AND SYMMETRON")
        c.setFont("Report", 8)
        c.drawRightString(page_width-44, page_height-34,
                         "Figures" if doc.pageTemplate.id == "plots" else "Results and interpretation")
        c.restoreState()

    def marked(text, label, style=heading):
        paragraph = Paragraph(text, style)
        paragraph.report_label = label
        return paragraph

    def table(data, widths, group_size):
        cells = [[Paragraph(str(value), header_style if row == 0 else
                            (cell_style if col < 2 else numeric_style))
                  for col, value in enumerate(values)] for row, values in enumerate(data)]
        item = Table(cells, colWidths=widths, repeatRows=1, hAlign="LEFT")
        commands = [("BACKGROUND", (0, 0), (-1, 0), TEAL), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 7), ("RIGHTPADDING", (0, 0), (-1, -1), 7),
                    ("TOPPADDING", (0, 0), (-1, -1), 8), ("BOTTOMPADDING", (0, 0), (-1, -1), 8),
                    ("LINEBELOW", (0, 0), (-1, 0), 0.6, TEAL)]
        for row in range(1, len(data)):
            if ((row-1)//group_size) % 2 == 0:
                commands.append(("BACKGROUND", (0, row), (-1, row), PALE))
            if row % group_size == 0:
                commands.append(("LINEBELOW", (0, row), (-1, row), 0.5, RULE))
        item.setStyle(TableStyle(commands))
        item.spaceAfter = 14
        return item

    story = [marked("CLPT correlations and<br/>GSM multipoles", "Overview and percentage differences", title_style),
             Paragraph("ΛCDM, Symmetron and SymmetronFull", heading),
             Paragraph("Redshifts: <b>" + ", ".join(f"{z:g}" for z in sorted(epochs)) + "</b>", body)]
    count = sum(len(runs) for runs in metadata["parameters"][profile].values())
    story += [Paragraph(f"{count} model runs at the <b>{html.escape(profile)}</b> profile; "
                        f"separations {parameters['rmin']:g}-{parameters['rmax']:g} h<super>-1</super> Mpc. "
                        "This report combines the freshly exported plots, generated interpretation and numerical tables from the notebook.", body),
              Paragraph(f"Percentage differences at r = s = {percent_separation:g} h<super>-1</super> Mpc", heading),
              Paragraph("Signed percentage = 100 × (model / ΛCDM - 1), evaluated at the same redshift and separation. "
                        "Small nonzero residuals retain extra precision; a masked denominator is labeled explicitly.", small)]
    data = [["Redshift", "Model", "CLPT tracer<br/>ξ<sub>tracer</sub>", "GSM monopole<br/>ξ<sub>0</sub>", "GSM hexadecapole<br/>ξ<sub>4</sub>"]]
    for z in epochs:
        for model in MODELS[1:]:
            values = [percent(percentage_entries[(z, t, q)][model+"_percent"], percentage_entries[(z, t, q)][model+"_valid"])
                      for t, q in (("clpt", "xi_tracer"), ("gsm", "xi0"), ("gsm", "xi4"))]
            data.append([f"{z:g}", LABELS[model], *values])
    story += [table(data, [65, 104, 107, 113, width-389], 2),
              Paragraph("These are differences at one selected separation. They are not maxima over the plotted range "
                        "or estimates of numerical uncertainty. The generated explanation uses a distinct whole-curve measure, defined in the following section.", small),
              PageBreak(), marked("Measured redshift evolution", "Generated redshift explanation")]
    measured, velocity_part = explanation.split("### Pairwise velocities", 1)
    for block in re.split(r"\n\s*\n", measured.strip()):
        if block.startswith("### "):
            continue
        for piece in re.split(r"\n(?=- )", block):
            bullet = piece.strip().startswith("- ")
            piece = piece.strip().removeprefix("- ")
            paragraph = Paragraph(inline_markup(piece.replace("\n", " ")), body)
            story.append(KeepTogether([paragraph]) if bullet else paragraph)
    story += [PageBreak(), marked(f"Pairwise velocities at r = {velocity_separation:g} h<super>-1</super> Mpc",
                                 "Pairwise velocities and numerical setup"),
              Paragraph("Values are interpolated on each run's native velocity grid. Negative mean radial velocity denotes infall; "
                        "positive values denote outflow. Both dispersions below are central variances; the transverse value describes one component.", body)]
    data = [["Redshift", "Model", "Mean v<sub>12</sub><br/>[h<super>-1</super> Mpc]",
             "Parallel variance<br/>[(h<super>-1</super> Mpc)²]", "Transverse variance<br/>[(h<super>-1</super> Mpc)²]"]]
    for z in epochs:
        for model in MODELS:
            row = velocity_entries[(z, model)]
            values = [f"{float(row[column]):.6g}" for column in ("v12_Mpc_h", "sigma_parallel2_Mpc_h2", "sigma_perp2_Mpc_h2")]
            data.append([f"{z:g}", LABELS[model], *values])
    story += [table(data, [65, 104, 99, 119, width-387], 3),
              Paragraph(inline_markup(velocity_part.strip().split("\n\n")[-1]), body),
              Paragraph("Numerical setup", heading)]
    settings = [["Profile", "Loop k nodes", "Loop quadrature", "Angular nodes", "LOS half-window<br/>[h<super>-1</super> Mpc]"]]
    for name, runs in metadata["parameters"].items():
        p = next(iter(runs.values()))["LCDM"]
        settings.append([html.escape(name), str(p["clpt_Nk"]), str(p["nquadSteps"]), str(p["ngausslegpoints"]), f"{p['gsm_width']:g}"])
    story.append(table(settings, [72, 88, 110, 104, width-374], 1))
    resolution_note = ("The fine-profile tables and resolution comparisons are included in the accompanying NPZ/JSON exports. "
                       if "fine" in metadata["parameters"] and profile != "fine" else "")
    story += [Paragraph("Figures and summaries use the plotted profile. " + resolution_note +
                        "A resolution profile is a computational setting, not a statement of achieved accuracy.", small),
              Paragraph("Small full/legacy GR differences can persist from finite-start integration. Ratio excursions near correlation zeros "
                        "should be interpreted together with the signed amplitude plots. Vertical scales in the ratio panels vary between epochs.", small),
              Paragraph("Sources: the executed notebook exports - explanation.md, percentage_differences.csv, "
                        "velocity_table.csv, parameters_and_columns.json and the six figure PDFs.", small)]

    coarse_name = html.escape(convergence["coarse_profile"])
    fine_name = html.escape(convergence["fine_profile"])
    story += [PageBreak(), marked(f"Numerical convergence: {coarse_name} vs {fine_name}",
                                 "Convergence: correlation curves")]
    if not convergence["available"]:
        story += [Paragraph(html.escape(convergence.get("reason", "No distinct coarse/fine results were exported.")), body),
                  Paragraph("For the standard/fine comparison, set PROFILE='standard' and RUN_CONVERGENCE=True, "
                            "rerun the notebook, then export with SAVE_RESULTS=True.", body)]
    else:
        def convergence_table(records, models):
            lookup = {(r["z"], r["model"], r["table"], r["column"]): r for r in records}
            rows = [["Redshift", "Model", "CLPT<br/>matter", "CLPT<br/>tracer",
                     "GSM<br/>ξ<sub>0</sub>", "GSM<br/>ξ<sub>2</sub>", "GSM<br/>ξ<sub>4</sub>"]]
            for z in epochs:
                for model in models:
                    values = [change_number(lookup[(z, model, t, q)]["peak_normalized_change_percent"])
                              for t, q in CONVERGENCE_QUANTITIES]
                    rows.append([f"{z:g}", LABELS[model], *values])
            return table(rows, [65, 104]+[(width-169)/5]*5, len(models))

        def largest_change(records, label):
            finite = [r for r in records if r["peak_normalized_change_percent"] is not None
                      and math.isfinite(r["peak_normalized_change_percent"])]
            if not finite:
                return Paragraph("All normalizations are undefined because the reference peaks vanish.", small)
            row = max(finite, key=lambda r: r["peak_normalized_change_percent"])
            observable = {("clpt", "xi_matter"): "CLPT matter", ("clpt", "xi_tracer"): "CLPT tracer",
                          ("gsm", "xi0"): "GSM monopole", ("gsm", "xi2"): "GSM quadrupole",
                          ("gsm", "xi4"): "GSM hexadecapole"}[(row["table"], row["column"])]
            return Paragraph(f"<b>{label}: {change_number(row['peak_normalized_change_percent'])}%</b> "
                             f"for {LABELS[row['model']]}, {observable}, at z={row['z']:g}.", body)

        curves = convergence["curve_comparisons"]
        story += [Paragraph("For each model and quantity, the measure is "
                            f"100 × max|X<sub>{coarse_name}</sub> - X<sub>{fine_name}</sub>| "
                            f"/ max|X<sub>{fine_name}</sub>|. It uses the unweighted correlation curve; "
                            "peak normalization remains well defined across individual zero crossings.", body)]
        ranges = {(r["separation_min_Mpc_h"], r["separation_max_Mpc_h"]) for r in curves
                  if "separation_min_Mpc_h" in r}
        if len(ranges) == 1:
            lower, upper = next(iter(ranges))
            story.append(Paragraph(f"All compared curves use {lower:g}-{upper:g} h<super>-1</super> Mpc.", body))
        story += [Paragraph("<b>All table entries are percentages.</b> Each comparison uses the overlap of its native grids, "
                            "with linear interpolation where needed. n/a denotes a zero reference peak.", small),
                  convergence_table(curves, MODELS), largest_change(curves, "Largest curve change"),
                  Paragraph("This is sensitivity to the selected changes in numerical resolution. It is not a pointwise "
                            "relative-error bound or proof of asymptotic convergence; no pass/fail threshold is imposed.", small)]
        differences = convergence.get("gravity_difference_comparisons", [])
        if differences:
            story += [PageBreak(), marked("Stability of the model-minus-LCDM differences",
                                          "Convergence: gravity differences"),
                      Paragraph("Let ΔX = X<sub>model</sub> - X<sub>ΛCDM</sub> at a fixed epoch and numerical profile. "
                                f"The measure here is 100 × max|ΔX<sub>{coarse_name}</sub> - ΔX<sub>{fine_name}</sub>| "
                                f"/ max|X<sub>ΛCDM, {fine_name}</sub>|.", body),
                      Paragraph("This comparison measures how the predicted departure from LCDM changes under refinement, "
                                "using the finer LCDM peak as a common normalization. It is distinct from a model's "
                                "percentage difference from LCDM at one separation.", body),
                      Paragraph("<b>All table entries are percentages.</b> n/a denotes a zero finer-LCDM reference peak.", small),
                      convergence_table(differences, MODELS[1:]),
                      largest_change(differences, "Largest change in a gravity difference"),
                      Paragraph("Both summaries include the combined changes between the two saved numerical profiles. "
                                "The JSON metadata records the definitions, absolute changes, reference peaks and overlap "
                                "ranges, alongside the exact profile settings.", small)]
        else:
            story.append(Paragraph("The model-minus-LCDM stability records are absent from this older export. "
                                   "Rerun the current notebook's convergence and export cells to include that comparison.", small))
    story += [NextPageTemplate("plots"), PageBreak()]
    for index, (stem, label, caption) in enumerate(FIGURES):
        story += [marked(f"Figure {index+1}. {label}", f"Figure {index+1}: {label}"),
                  VectorPlotSlot(input_dir/f"{stem}.pdf"), Paragraph(html.escape(caption), small)]
        if index != len(FIGURES)-1:
            story.append(PageBreak())
    document = ReportDocument(str(base_path), pagesize=A4)
    templates = []
    for name, size in (("portrait", A4), ("plots", landscape(A3))):
        content = Frame(44, 55, size[0]-88, size[1]-120,
                        leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
        templates.append(PageTemplate(id=name, frames=[content], pagesize=size, onPage=page_header))
    document.addPageTemplates(templates)
    document.build(story, canvasmaker=NumberedCanvas)
    base = PdfReader(str(base_path))
    if len(placements) != len(FIGURES):
        raise ValueError("Not all six figure slots were rendered.")
    for index, figure_path, box in placements:
        figure = PdfReader(str(figure_path))
        if len(figure.pages) != 1:
            raise ValueError(f"Expected one vector figure page: {figure_path}")
        page = figure.pages[0]
        x, y, available_width, available_height = box
        factor = min(available_width/float(page.mediabox.width), available_height/float(page.mediabox.height))
        tx = x+(available_width-factor*float(page.mediabox.width))/2
        ty = y+(available_height-factor*float(page.mediabox.height))/2
        base.pages[index].merge_transformed_page(page, Transformation().translate(-float(page.mediabox.left), -float(page.mediabox.bottom)).scale(factor).translate(tx, ty))
    writer = PdfWriter()
    for page in base.pages:
        writer.add_page(page)
    for title, index in bookmarks:
        writer.add_outline_item(title, index)
    writer.add_metadata({"/Title": "CLPT/GSM comparison: LCDM, Symmetron and SymmetronFull",
                         "/Subject": "Redshifts " + ", ".join(f"{z:g}" for z in sorted(epochs)),
                         "/Author": "hiclass_mgpt", "/Creator": "CLPT/GSM export report builder"})
    with output.open("wb") as stream:
        writer.write(stream)
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True, type=Path, help="Notebook SAVE_RESULTS export directory")
    parser.add_argument("--output", required=True, type=Path, help="Destination PDF")
    parser.add_argument("--intermediate-dir", type=Path, default=Path("tmp/pdfs/clpt_gsm_report"))
    parser.add_argument("--font-dir", type=Path, help="Directory containing DejaVu Sans TTF files")
    args = parser.parse_args()
    print(build_report(args.input_dir.resolve(), args.output.resolve(), args.intermediate_dir, args.font_dir))


if __name__ == "__main__":
    main()
