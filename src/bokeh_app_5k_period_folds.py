# Interactive Bokeh tool for reviewing the top 5,000 CNN-ranked TESS light curves.
# Displays period-folded light curves, saves classifications, and exports selected heartbeat candidates.
import sys
sys.dont_write_bytecode = True

import csv
import html
import os
import re
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from bokeh.io import curdoc
from bokeh.layouts import column, row
from bokeh.models import (
    Button, CheckboxGroup, ColumnDataSource, Div, HoverTool,
    Range1d, TextInput,
)
from bokeh.plotting import figure


PROJECT_ROOT = Path(__file__).resolve().parents[1]
INFERENCE_CSV = PROJECT_ROOT / "inference_results_2026_07_31_07_32_22.csv"
FOLDS_DIR = PROJECT_ROOT / "period_folds"

FOLD_FILENAME = "folded_observed_lightcurve.txt"
LABELS_CSV = FOLDS_DIR / "fold_review_labels.csv"
GOOD_HB_CSV = FOLDS_DIR / "good_fold_good_hb_tics.csv"

TOP_N_UNIQUE = 5000
TIC_REGEX = re.compile(r"phot_0*(\d+)-s(\d{4})", re.IGNORECASE)

GOOD_HB = "good_fold_good_hb"
GOOD_NON_HB = "good_fold_bad_hb"
BAD_FOLD = "bad_fold"
VALID_LABELS = {GOOD_HB, GOOD_NON_HB, BAD_FOLD}
CSV_FIELDS = [
    "unique_rank", "tic_id", "inference_sector",
    "cnn_confidence", "bls_period_days", "classification",
]


def load_top_unique_tics():
    candidates = []
    seen_tics = set()
    previous_score = float("inf")
    row_number = 0

    if not INFERENCE_CSV.is_file():
        raise FileNotFoundError(f"Ranked inference CSV not found: {INFERENCE_CSV}")

    for chunk in pd.read_csv(
        INFERENCE_CSV,
        usecols=["path", "confidence"],
        chunksize=20000,
    ):
        for file_path, confidence in chunk.itertuples(index=False, name=None):
            row_number += 1
            score = float(confidence)

            if not np.isfinite(score):
                raise ValueError(f"Invalid confidence at CSV data row {row_number}")
            if score > previous_score + 1e-10:
                raise ValueError(
                    "Inference CSV is not ordered highest-to-lowest confidence. "
                    f"First violation at data row {row_number}."
                )
            previous_score = score

            match = TIC_REGEX.search(str(file_path))
            if match is None:
                raise ValueError(
                    f"Cannot extract TIC/sector from CSV row {row_number}: {file_path}"
                )

            tic_id = int(match.group(1))
            sector = int(match.group(2))

            if tic_id in seen_tics:
                continue

            seen_tics.add(tic_id)
            candidates.append({
                "unique_rank": len(candidates) + 1,
                "tic_id": tic_id,
                "inference_sector": sector,
                "cnn_confidence": score,
                "inference_row_rank": row_number,
            })

            if len(candidates) == TOP_N_UNIQUE:
                return candidates

    raise ValueError(
        f"Only {len(candidates)} unique TICs found; "
        f"{TOP_N_UNIQUE} requested."
    )


def fold_path(tic_id):
    return FOLDS_DIR / f"tic_id_{tic_id}" / FOLD_FILENAME


def read_fold(tic_id):
    path = fold_path(tic_id)
    if not path.is_file():
        raise FileNotFoundError(str(path))

    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().split()
        if len(header) < 2:
            raise ValueError("Missing 'number_of_bins period' header")

        expected_bins = int(header[0])
        period = float(header[1])
        if not np.isfinite(period) or period <= 0:
            raise ValueError(f"Invalid period: {period}")

        data = np.loadtxt(handle, dtype=np.float64, ndmin=2)

    if data.size == 0 or data.shape[1] != 3:
        raise ValueError(
            f"Expected 3 columns (folded time, flux, error), got {data.shape}"
        )

    finite = np.all(np.isfinite(data), axis=1)
    data = data[finite]
    if len(data) == 0:
        raise ValueError("No finite binned observations")

    data = data[np.argsort(data[:, 0])]
    warning = ""
    if len(data) != expected_bins:
        warning = (
            f"Header specifies {expected_bins} bins, "
            f"but {len(data)} finite bins were read."
        )
    return period, data, warning


def read_labels():
    labels = {}
    if not LABELS_CSV.is_file():
        return labels
    with LABELS_CSV.open("r", newline="", encoding="utf-8") as file:
        for record in csv.DictReader(file):
            try:
                tic = int(record["tic_id"])
                label = record["classification"]
            except (ValueError, KeyError, TypeError):
                continue
            if label in VALID_LABELS:
                labels[tic] = {
                    "classification": label,
                    "bls_period_days": record.get("bls_period_days", ""),
                }
    return labels


def atomic_write_csv(destination, records):
    FOLDS_DIR.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(
        prefix=".fold_review_", suffix=".tmp", dir=str(FOLDS_DIR)
    )
    try:
        with os.fdopen(fd, "w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=CSV_FIELDS)
            writer.writeheader()
            writer.writerows(records)
        os.replace(temporary, destination)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def label_rows(candidates, labels):
    for candidate in candidates:
        tic = candidate["tic_id"]
        if tic not in labels:
            continue
        yield {
            "unique_rank": candidate["unique_rank"],
            "tic_id": tic,
            "inference_sector": candidate["inference_sector"],
            "cnn_confidence": f'{candidate["cnn_confidence"]:.10f}',
            "bls_period_days": labels[tic].get("bls_period_days", ""),
            "classification": labels[tic]["classification"],
        }


candidates = load_top_unique_tics()
candidate_by_tic = {c["tic_id"]: c for c in candidates}
labels = {
    tic: value
    for tic, value in read_labels().items()
    if tic in candidate_by_tic
}
position = 0
current_period = None
flash_message = ""

title = Div(text="<h2>Heartbeat binary — folded light-curve review</h2>")
counter = Div()
details = Div()
feedback = Div()
instructions = Div(text=(
    "<p><b>Classify each TIC:</b> "
    "<code>good_fold_good_hb</code> = convincing heartbeat, "
    "<code>good_fold_bad_hb</code> = coherent fold without HB morphology, "
    "<code>bad_fold</code> = unreliable/poor fold. "
    "Every click saves immediately and advances to the next TIC. "
    "Use Previous to correct a label.</p>"
))

source = ColumnDataSource(
    data={"time": [], "flux": [], "error": [], "low": [], "high": []}
)
baseline = ColumnDataSource(data={"x": [], "y": []})

plot = figure(
    width=1050, height=480,
    title="Folded light curve",
    x_axis_label="Folded time (days)",
    y_axis_label="Normalized flux",
    x_range=Range1d(0, 1),
    y_range=Range1d(0.95, 1.05),
    tools="pan,wheel_zoom,box_zoom,reset,save",
    active_scroll="wheel_zoom",
)
plot.line("x", "y", source=baseline, color="#777777",
          line_dash="dashed", line_alpha=0.65, line_width=1)
plot.line("time", "flux", source=source, color="#347FC4",
          line_width=1.2, line_alpha=0.65)
dots = plot.scatter(
    "time", "flux", source=source, size=5,
    color="#145F9C", alpha=0.8
)
plot.segment(
    "time", "low", "time", "high",
    source=source, color="#145F9C", alpha=0.3, line_width=1
)
plot.add_tools(HoverTool(
    renderers=[dots],
    tooltips=[
        ("Time (days)", "@time{0.00000}"),
        ("Normalized flux", "@flux{0.000000}"),
        ("Bin error", "@error{0.000000}"),
    ],
))

good_button = Button(label=GOOD_HB, button_type="success", width=210)
non_hb_button = Button(label=GOOD_NON_HB, button_type="warning", width=210)
bad_button = Button(label=BAD_FOLD, button_type="danger", width=145)
clear_button = Button(label="Clear label", button_type="default", width=115)

previous_button = Button(label="← Previous", width=125)
next_button = Button(label="Next →", width=125, button_type="primary")
unreviewed_button = Button(label="Next unreviewed →", width=175)

jump_input = TextInput(title="Go to unique CNN rank (1–5000)", value="1", width=175)
jump_button = Button(label="Go", width=65)

robust_checkbox = CheckboxGroup(
    labels=["Robust y-axis (1st–99th percentile)"], active=[0]
)
export_button = Button(
    label="Export good HB TICs to CSV",
    button_type="success", width=250
)


def set_plot_range(data):
    if len(data) == 0:
        return
    flux = data[:, 1]
    if 0 in robust_checkbox.active and len(flux) > 10:
        lower, upper = np.percentile(flux, [1, 99])
    else:
        lower, upper = float(np.min(flux)), float(np.max(flux))

    if not np.isfinite(lower) or not np.isfinite(upper):
        lower, upper = 0.95, 1.05

    span = max(upper - lower, 0.002)
    padding = 0.15 * span
    plot.y_range.start = lower - padding
    plot.y_range.end = upper + padding


def refresh():
    global current_period

    candidate = candidates[position]
    tic = candidate["tic_id"]
    classification = labels.get(tic, {}).get("classification", "NOT REVIEWED")

    counts = Counter(
        value["classification"] for value in labels.values()
    )
    n_reviewed = len(labels)

    counter.text = (
        f"<h3>Unique CNN rank {position + 1:,} / {len(candidates):,}"
        f" &nbsp; | &nbsp; Reviewed {n_reviewed:,} / {len(candidates):,}</h3>"
        f"<p>Good HB: <b>{counts[GOOD_HB]:,}</b>"
        f" &nbsp; | &nbsp; Good fold, non-HB: <b>{counts[GOOD_NON_HB]:,}</b>"
        f" &nbsp; | &nbsp; Bad fold: <b>{counts[BAD_FOLD]:,}</b>"
        f" &nbsp; | &nbsp; Unreviewed: "
        f"<b>{len(candidates)-n_reviewed:,}</b></p>"
    )

    path = fold_path(tic)
    details.text = (
        f"<p><b>TIC {tic}</b>"
        f" &nbsp; | &nbsp; CNN confidence "
        f"<b>{candidate['cnn_confidence']:.8f}</b>"
        f" &nbsp; | &nbsp; Inference sector "
        f"{candidate['inference_sector']}"
        f" &nbsp; | &nbsp; Original inference row rank "
        f"{candidate['inference_row_rank']}"
        f"<br><b>Classification:</b> "
        f"<code>{html.escape(classification)}</code>"
        f"<br><small>{html.escape(str(path))}</small></p>"
    )

    jump_input.value = str(position + 1)
    feedback.text = (
        f"<p style='color:#557799'>{html.escape(flash_message)}</p>"
        if flash_message else ""
    )

    try:
        period, data, warning = read_fold(tic)
        current_period = period

        flux = data[:, 1]
        error = np.abs(data[:, 2])
        source.data = {
            "time": data[:, 0].tolist(),
            "flux": flux.tolist(),
            "error": error.tolist(),
            "low": (flux - error).tolist(),
            "high": (flux + error).tolist(),
        }
        baseline.data = {
            "x": [0, period],
            "y": [1, 1],
        }
        plot.x_range.start = 0
        plot.x_range.end = period
        set_plot_range(data)
        plot.title.text = (
            f"TIC {tic} | BLS period = {period:.8f} days"
            f" | {len(data)} bins"
        )
        for button in (good_button, non_hb_button, bad_button):
            button.disabled = False
        if warning:
            feedback.text += (
                f"<p style='color:#B56A00'>{html.escape(warning)}</p>"
            )

    except (FileNotFoundError, OSError, ValueError) as exc:
        current_period = None
        source.data = {
            "time": [], "flux": [], "error": [], "low": [], "high": []
        }
        baseline.data = {"x": [], "y": []}
        plot.title.text = f"TIC {tic} — folded file unavailable"
        plot.x_range.start, plot.x_range.end = 0, 1
        plot.y_range.start, plot.y_range.end = 0.95, 1.05
        feedback.text += (
            "<p style='color:#B00020'><b>Cannot display fold:</b> "
            f"{html.escape(str(exc))}</p>"
        )
        for button in (good_button, non_hb_button, bad_button):
            button.disabled = True


def go_to(new_position):
    global position, flash_message
    position = max(0, min(len(candidates) - 1, new_position))
    flash_message = ""
    refresh()


def classify(classification):
    global flash_message, position
    candidate = candidates[position]
    tic = candidate["tic_id"]

    if current_period is None:
        flash_message = "Cannot label a missing or invalid folded file."
        refresh()
        return

    labels[tic] = {
        "classification": classification,
        "bls_period_days": f"{current_period:.10f}",
    }
    atomic_write_csv(LABELS_CSV, label_rows(candidates, labels))

    if position < len(candidates) - 1:
        position += 1
    flash_message = f"Saved TIC {tic}: {classification}"
    refresh()


def clear_label():
    global flash_message
    tic = candidates[position]["tic_id"]
    labels.pop(tic, None)
    atomic_write_csv(LABELS_CSV, label_rows(candidates, labels))
    flash_message = f"Cleared label for TIC {tic}"
    refresh()


def next_unreviewed():
    global flash_message
    n = len(candidates)
    for offset in range(1, n + 1):
        idx = (position + offset) % n
        tic = candidates[idx]["tic_id"]
        if tic not in labels and fold_path(tic).is_file():
            go_to(idx)
            return
    flash_message = "No unreviewed TIC with an existing fold was found."
    refresh()


def jump_to_rank():
    global flash_message
    try:
        target = int(jump_input.value)
        if not 1 <= target <= len(candidates):
            raise ValueError
    except ValueError:
        flash_message = f"Enter a whole-number rank from 1 to {len(candidates)}."
        refresh()
        return
    go_to(target - 1)


def export_good_hb():
    global flash_message
    accepted = [
        record for record in label_rows(candidates, labels)
        if record["classification"] == GOOD_HB
    ]
    atomic_write_csv(GOOD_HB_CSV, accepted)
    flash_message = (
        f"Exported {len(accepted)} good HB candidates to {GOOD_HB_CSV}"
    )
    refresh()


def change_axis(attr, old, new):
    candidate = candidates[position]
    try:
        _, data, _ = read_fold(candidate["tic_id"])
        set_plot_range(data)
    except (FileNotFoundError, OSError, ValueError):
        pass


good_button.on_click(lambda: classify(GOOD_HB))
non_hb_button.on_click(lambda: classify(GOOD_NON_HB))
bad_button.on_click(lambda: classify(BAD_FOLD))
clear_button.on_click(clear_label)
previous_button.on_click(lambda: go_to(position - 1))
next_button.on_click(lambda: go_to(position + 1))
unreviewed_button.on_click(next_unreviewed)
jump_button.on_click(jump_to_rank)
export_button.on_click(export_good_hb)
robust_checkbox.on_change("active", change_axis)

layout = column(
    title,
    instructions,
    counter,
    details,
    plot,
    row(good_button, non_hb_button, bad_button, clear_button),
    row(previous_button, next_button, unreviewed_button),
    row(jump_input, jump_button, robust_checkbox),
    row(export_button),
    feedback,
    sizing_mode="stretch_width",
)

curdoc().add_root(layout)
curdoc().title = "Heartbeat Fold Review"
refresh()
