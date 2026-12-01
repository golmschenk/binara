import csv
from pathlib import Path

import numpy as np
import pandas as pd
from astroquery.vizier import Vizier
from bokeh.io import output_file, save
from bokeh.models import (
    BasicTickFormatter,
    BoxAnnotation,
    ColumnDataSource,
    FixedTicker,
    HoverTool,
    Range1d,
)
from bokeh.plotting import figure
from lyla.figure import create_latex_figure_from_bokeh_figure


PROJECT_ROOT = Path(__file__).resolve().parents[1]
CLASSIFICATIONS_CSV = PROJECT_ROOT / "model_classifications.csv"
SIDDHANT_TABLE_CSV = PROJECT_ROOT / "siddhant_heartbeats.csv"
OVERLAP_TICS_CSV = PROJECT_ROOT / "siddhant_overlap_tics.csv"

LATEX_FIGURE_DIR = PROJECT_ROOT / "latex_figures"
LATEX_FIGURE_DIR.mkdir(parents=True, exist_ok=True)
OUT_HTML = PROJECT_ROOT / "period_vs_ecc_with_siddhant.html"
OUT_LATEX = LATEX_FIGURE_DIR / "period_vs_ecc_with_siddhant.png"

MIN_ECC = 0.2
SIDDHANT_CATALOG = "J/ApJS/276/17/table5"


def find_column(df, candidates):
    columns = {str(c).strip().lower(): c for c in df.columns}
    for candidate in candidates:
        if candidate.lower() in columns:
            return columns[candidate.lower()]
    raise KeyError(f"Could not find {candidates}. Available columns: {list(df.columns)}")


def get_my_heartbeats():
    if not CLASSIFICATIONS_CSV.is_file():
        raise FileNotFoundError(CLASSIFICATIONS_CSV)

    records = []
    seen_tics = set()

    with CLASSIFICATIONS_CSV.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {"tic_id", "sector", "model_label", "logPdays", "e"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing CSV columns: {missing}")

        for record in reader:
            if str(record["model_label"]).strip().lower() != "good":
                continue

            try:
                tic = int(float(record["tic_id"]))
                sector = int(float(record["sector"]))
                ecc = float(record["e"])
                period = 10.0 ** float(record["logPdays"])
            except (ValueError, TypeError, OverflowError):
                continue

            if tic in seen_tics:
                continue
            if not (np.isfinite(ecc) and ecc >= MIN_ECC):
                continue
            if not (np.isfinite(period) and period > 0):
                continue

            records.append({"tic": tic, "sector": sector, "period": period, "ecc": ecc})
            seen_tics.add(tic)

    df = pd.DataFrame(records)
    if df.empty:
        raise RuntimeError("No accepted heartbeat systems found.")

    print(f"Accepted heartbeat systems: {len(df)}")
    print(f"Period range: {df['period'].min():.3f} to {df['period'].max():.3f} days")
    return df


def get_siddhant_heartbeats():
    if SIDDHANT_TABLE_CSV.is_file():
        print(f"Loading saved Siddhant catalog: {SIDDHANT_TABLE_CSV}")
        source = pd.read_csv(SIDDHANT_TABLE_CSV)
    else:
        print("Downloading Siddhant catalog from VizieR...")
        Vizier.ROW_LIMIT = -1
        tables = Vizier.get_catalogs(SIDDHANT_CATALOG)
        if len(tables) == 0:
            raise RuntimeError("VizieR did not return Siddhant's table.")
        source = tables[0].to_pandas()

    tic_col = find_column(source, ["tic", "TIC"])
    period_col = find_column(source, ["period", "Period", "Per", "P"])
    ecc_col = find_column(source, ["ecc", "e", "Eccentricity"])

    df = pd.DataFrame({
        "tic": pd.to_numeric(source[tic_col], errors="coerce"),
        "period": pd.to_numeric(source[period_col], errors="coerce"),
        "ecc": pd.to_numeric(source[ecc_col], errors="coerce"),
    })
    df = df.dropna(subset=["tic", "period", "ecc"])
    df = df[(df["period"] > 0) & (df["ecc"] >= 0) & (df["ecc"] <= 1)].copy()
    df["tic"] = df["tic"].astype(int)
    df = df.drop_duplicates(subset="tic", keep="first").reset_index(drop=True)

    if df.empty:
        raise RuntimeError("Siddhant's catalog has no usable entries.")

    df.to_csv(SIDDHANT_TABLE_CSV, index=False)
    print(f"Siddhant systems: {len(df)}")
    return df


def e_const_J(period, cutoff):
    value = 1.0 - (period / cutoff) ** (-2.0 / 3.0)
    return np.sqrt(np.clip(value, 0.0, 1.0))


def e_const_rp(period, cutoff):
    value = 1.0 - (period / cutoff) ** (-2.0 / 3.0)
    return np.clip(value, 0.0, 1.0)


def main():
    mine = get_my_heartbeats()
    siddhant = get_siddhant_heartbeats()

    overlap = siddhant[siddhant["tic"].isin(set(mine["tic"]))].copy().reset_index(drop=True)
    overlap.to_csv(OVERLAP_TICS_CSV, index=False)
    print(f"Overlapping TICs: {len(overlap)}")

    mine_source = ColumnDataSource(mine)
    siddhant_source = ColumnDataSource(siddhant)
    overlap_source = ColumnDataSource(overlap)

    max_period = max(30.0, float(mine["period"].max()), float(siddhant["period"].max()))
    x_end = max_period * 1.08
    possible_ticks = [1, 2, 5, 10, 20, 30, 50, 100, 200, 500, 1000]
    major_ticks = [tick for tick in possible_ticks if 0.8 < tick < x_end]

    p = figure(
        width=1300,
        height=850,
        title="Orbital Period vs. Eccentricity",
        x_axis_type="log",
        x_range=Range1d(0.8, x_end),
        y_range=Range1d(0, 1),
        x_axis_label="Period (days)",
        y_axis_label="Eccentricity",
        min_border_left=90,
        min_border_right=25,
        min_border_top=15,
        min_border_bottom=65,
        tools="pan,wheel_zoom,box_zoom,reset,save",
        toolbar_location=None,
    )

    p.title.align = "center"
    p.title.text_font_size = "11pt"
    p.title.text_font_style = "normal"
    p.xaxis.axis_label_text_font_size = "10pt"
    p.yaxis.axis_label_text_font_size = "10pt"
    p.xaxis.major_label_text_font_size = "8pt"
    p.yaxis.major_label_text_font_size = "8pt"
    p.xaxis.ticker = FixedTicker(ticks=major_ticks)
    p.xaxis.formatter = BasicTickFormatter(precision=0, use_scientific=False)
    p.xaxis.minor_tick_line_color = None
    p.xgrid.minor_grid_line_color = None
    p.yaxis.ticker = FixedTicker(ticks=[0, 0.2, 0.4, 0.6, 0.8, 1.0])
    p.yaxis.formatter = BasicTickFormatter(precision=1)
    p.yaxis.minor_tick_line_color = None
    p.grid.grid_line_alpha = 0.15

    p.add_layout(BoxAnnotation(
        bottom=0,
        top=MIN_ECC,
        fill_color="gray",
        fill_alpha=0.18,
        level="underlay",
    ))

    my_points = p.scatter(
        "period", "ecc", source=mine_source, size=2.5, color="navy", alpha=0.35
    )
    siddhant_points = p.scatter(
        "period", "ecc", source=siddhant_source, size=3, color="firebrick", alpha=0.55
    )
    overlap_points = p.scatter(
        "period", "ecc", source=overlap_source, size=6,
        fill_alpha=0.0, line_alpha=0.8, line_color="black", line_width=1.0,
    )

    Pcut_J = 1.7
    P_J = np.geomspace(Pcut_J, x_end, 1000)
    p.line(P_J, e_const_J(P_J, Pcut_J), color="black", line_width=1.5)

    Pcut_rp = 1.3
    P_rp = np.geomspace(Pcut_rp, x_end, 1000)
    p.line(P_rp, e_const_rp(P_rp, Pcut_rp), color="black", line_width=1.5, line_dash="dashed")

    p.add_tools(
        HoverTool(
            renderers=[my_points],
            tooltips=[
                ("Sample", "Mine"),
                ("TIC", "@tic"),
                ("Sector", "@sector"),
                ("Period (days)", "@period{0.000}"),
                ("Eccentricity", "@ecc{0.000}"),
            ],
        ),
        HoverTool(
            renderers=[siddhant_points, overlap_points],
            tooltips=[
                ("Sample", "Siddhant"),
                ("TIC", "@tic"),
                ("Period (days)", "@period{0.000}"),
                ("Eccentricity", "@ecc{0.000}"),
            ],
        ),
    )

    output_file(str(OUT_HTML))
    save(p)
    print(f"Saved HTML: {OUT_HTML}")

    create_latex_figure_from_bokeh_figure(
        p,
        latex_figure_path=OUT_LATEX,
        latex_width=r"\linewidth",
        latex_height=r"0.65\linewidth",
    )
    print(f"Saved Lyla PNG: {OUT_LATEX}")
    print(f"Saved overlap CSV: {OVERLAP_TICS_CSV}")


if __name__ == "__main__":
    main()
