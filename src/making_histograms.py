from pathlib import Path
import numpy as np
import pandas as pd
from astroquery.mast import Catalogs
from bokeh.io import output_file, save
from bokeh.layouts import column, gridplot
from bokeh.models import ColumnDataSource, HoverTool
from bokeh.plotting import figure
from lyla.figure import create_latex_figure_from_bokeh_figure

MODEL_CSV = Path("model_classifications.csv")
TESS_INDEX_CSV = Path("tess_light_curve_index.csv")
OUTPUT_FILE = Path("high_ecc_period_and_model_param_histograms.html")

LATEX_FIGURE_DIR = Path("latex_figures")
LATEX_FIGURE_DIR.mkdir(parents=True, exist_ok=True)
OMEGA0_LATEX_FILE = LATEX_FIGURE_DIR / "omega0_histogram.png"
PERIOD_LATEX_FILE = LATEX_FIGURE_DIR / "period_histogram.png"
TEFF1_LATEX_FILE = LATEX_FIGURE_DIR / "teff1_histogram.png"
TEFF1_SPECTRAL_LATEX_FILE = LATEX_FIGURE_DIR / "teff1_spectral_type.png"
TEFF2_LATEX_FILE = LATEX_FIGURE_DIR / "teff2_histogram.png"
TEFF2_SPECTRAL_LATEX_FILE = LATEX_FIGURE_DIR / "teff2_spectral_type.png"
RADIUS1_LATEX_FILE = LATEX_FIGURE_DIR / "radius1_histogram.png"
RADIUS2_LATEX_FILE = LATEX_FIGURE_DIR / "radius2_histogram.png"

HEARTBEAT_CATALOG_CACHE = Path("heartbeat_tic_catalog_cache.csv")
RANDOM_TIC_CATALOG_CACHE = Path("random_tic_catalog_cache.csv")
RANDOM_TESS_SAMPLE_CACHE = Path("random_tess_sample_cache.csv")

ECC_MIN = 0.2
PERIOD_BIN_WIDTH = 1.0
MODEL_PARAM_BINS = 30
TEFF_BINS = 50
RADIUS_BINS = 50
TIC_PROPERTY_BINS = 30
PRIOR_SAMPLE_SIZE = 10000
RANDOM_TESS_SAMPLE_SIZE = 10000
RANDOM_TESS_SEED = 42
IMF_SAMPLE_SIZE = 10000
IMF_SEED = 43

RNG = np.random.default_rng(42)
BIG_NUM = 1e30
ENVELOPE_TEMP_VAL = 0.0224

PARAMETER_NAMES = [
    "logM1", "logM2", "logPdays", "e", "cos_inc",
    "omega0", "T0", "log_rr1", "log_rr2",
    "mu_1", "tau_1", "mu_2", "tau_2",
    "alpha_ref_1", "alpha_ref_2",
    "log_beam_1", "log_beam_2",
    "log_Teff_1", "log_Teff_2",
    "blending", "flux_tune", "noise_resc",
]

PARAMETER_INFO = {
    "logM1": {"status": "vary", "min": -1.5, "max": 2.0},
    "logM2": {"status": "vary", "min": -1.5, "max": 2.0},
    "logPdays": {"status": "fix", "min": -2.0, "max": 3.0},
    "e": {"status": "vary", "min": 0.0, "max": 1.0},
    "cos_inc": {"status": "vary", "min": 0.0, "max": 1.0},
    "omega0": {"status": "vary", "min": -np.pi, "max": np.pi},
    "T0": {"status": "vary", "min": 0.0, "max": 2.0 * np.pi},
    "log_rr1": {"status": "vary", "min": -5.0, "max": 5.0},
    "log_rr2": {"status": "vary", "min": -5.0, "max": 5.0},
    "mu_1": {"status": "vary", "min": 0.0, "max": 1.0},
    "tau_1": {"status": "vary", "min": 0.15, "max": 0.55},
    "mu_2": {"status": "vary", "min": 0.0, "max": 1.0},
    "tau_2": {"status": "vary", "min": 0.15, "max": 0.55},
    "alpha_ref_1": {"status": "vary", "min": 0.0, "max": 2.0},
    "alpha_ref_2": {"status": "vary", "min": 0.0, "max": 2.0},
    "log_beam_1": {"status": "vary", "min": -0.3, "max": 0.3},
    "log_beam_2": {"status": "vary", "min": -0.3, "max": 0.3},
    "log_Teff_1": {"status": "vary", "min": -5.0, "max": 5.0},
    "log_Teff_2": {"status": "vary", "min": -5.0, "max": 5.0},
    "blending": {"status": "vary", "min": 0.0, "max": 1.0},
    "flux_tune": {"status": "vary", "min": 0.99, "max": 1.01},
    "noise_resc": {"status": "fix", "min": 0.0, "max": 0.0},
}

GAUSS_PRIORS = {
    "logM1": [0.0, BIG_NUM],
    "logM2": [0.0, BIG_NUM],
    "logPdays": [0.0, BIG_NUM],
    "e": [0.0, BIG_NUM],
    "cos_inc": [0.0, BIG_NUM],
    "omega0": [0.0, BIG_NUM],
    "T0": [0.0, BIG_NUM],
    "log_rr1": [0.0, 1.0],
    "log_rr2": [0.0, 1.0],
    "mu_1": [0.2, 0.2],
    "tau_1": [0.4, 0.2],
    "mu_2": [0.2, 0.2],
    "tau_2": [0.4, 0.2],
    "alpha_ref_1": [1.0, 0.2],
    "alpha_ref_2": [1.0, 0.2],
    "log_beam_1": [0.0, 0.1],
    "log_beam_2": [0.0, 0.1],
    "log_Teff_1": [0.0, 1.0],
    "log_Teff_2": [0.0, 1.0],
    "blending": [0.0, BIG_NUM],
    "flux_tune": [0.0, BIG_NUM],
    "noise_resc": [0.0, 0.027522],
}

TEMP_M_NODES = np.array([
    0.1, 0.26, 0.47, 0.59, 0.69, 0.87, 0.98,
    1.085, 1.4, 1.65, 2.0, 2.5, 3.0, 4.4, 15.0, 40.0,
], dtype=float)

TEMP_T_NODES = np.array([
    3.491, 3.531, 3.547, 3.584, 3.644, 3.712,
    3.745, 3.774, 3.823, 3.863, 3.913, 3.991,
    4.057, 4.182, 4.477, 4.623,
], dtype=float)

RADIUS_M_NODES = np.array([
    0.07, 0.2, 0.356, 0.655, 0.784, 0.787,
    1.377, 4.4, 15.0, 40.0,
], dtype=float)

LOG_R_NODES = np.array([
    -0.953, -0.627, -0.423, -0.154, -0.082,
    -0.087, 0.295, 0.477, 0.792, 1.041,
], dtype=float)

def load_heartbeat_sample():
    if not MODEL_CSV.exists():
        raise FileNotFoundError(
            f"Could not find:\n{MODEL_CSV.resolve()}"
        )

    df = pd.read_csv(MODEL_CSV)

    required_columns = {
        "tic_id", "sector", "model_label", "e", "logPdays"
    }
    missing_columns = required_columns - set(df.columns)

    if missing_columns:
        raise KeyError(
            f"Missing required columns: {sorted(missing_columns)}\n\n"
            f"Available columns:\n{list(df.columns)}"
        )

    df["tic_id"] = pd.to_numeric(df["tic_id"], errors="coerce")
    df["sector"] = pd.to_numeric(df["sector"], errors="coerce")
    df["e"] = pd.to_numeric(df["e"], errors="coerce")
    df["logPdays"] = pd.to_numeric(df["logPdays"], errors="coerce")

    df["model_label"] = (
        df["model_label"].fillna("").astype(str).str.strip().str.lower()
    )

    total_good = int((df["model_label"] == "good").sum())

    high_ecc_df = df[
        (df["model_label"] == "good")
        & (df["e"] >= ECC_MIN)
        & np.isfinite(df["tic_id"])
        & np.isfinite(df["sector"])
        & np.isfinite(df["e"])
        & np.isfinite(df["logPdays"])
    ].copy()

    high_ecc_df["Period (days)"] = (
        10.0 ** high_ecc_df["logPdays"]
    )

    high_ecc_df = high_ecc_df[
        np.isfinite(high_ecc_df["Period (days)"])
        & (high_ecc_df["Period (days)"] > 0)
    ].copy()

    high_ecc_df["tic_id"] = high_ecc_df["tic_id"].astype(int)
    high_ecc_df["sector"] = high_ecc_df["sector"].astype(int)

    print()
    print("=" * 70)
    print("HEARTBEAT SAMPLE")
    print("=" * 70)
    print(f"Total rows in model_classifications.csv: {len(df)}")
    print(f"Total good models: {total_good}")
    print(f"Good models with median e >= {ECC_MIN}: {len(high_ecc_df)}")
    print("=" * 70)
    print()

    if len(high_ecc_df) == 0:
        raise RuntimeError(
            "No good high-eccentricity models were found."
        )

    return high_ecc_df

def get_catalog_number(row, column):
    try:
        value = row[column]
        if np.ma.is_masked(value):
            return np.nan
        return float(value)
    except Exception:
        return np.nan

def get_catalog_text(row, column):
    try:
        value = row[column]
        if np.ma.is_masked(value):
            return np.nan
        if value is None:
            return np.nan
        value = str(value).strip()
        if value == "":
            return np.nan
        return value
    except Exception:
        return np.nan

def query_tic_catalog(tic_ids, cache_file, batch_size=100):
    tic_ids = sorted(set(int(tic) for tic in tic_ids))
    cache_file = Path(cache_file)

    columns = [
        "TIC ID", "Teff", "e_Teff", "Tmag",
        "LumClass", "d", "RA", "Dec",
    ]

    if cache_file.exists():
        cache = pd.read_csv(cache_file)
    else:
        cache = pd.DataFrame(columns=columns)

    if len(cache) > 0:
        cache["TIC ID"] = pd.to_numeric(
            cache["TIC ID"], errors="coerce"
        )
        cached_ids = set(
            cache["TIC ID"].dropna().astype(int).tolist()
        )
    else:
        cached_ids = set()

    missing_ids = [
        tic for tic in tic_ids if tic not in cached_ids
    ]

    print(f"Catalog TICs requested: {len(tic_ids)}")
    print(f"Already cached: {len(tic_ids) - len(missing_ids)}")
    print(f"Need to query: {len(missing_ids)}")

    new_rows = []
    total_batches = (
        len(missing_ids) + batch_size - 1
    ) // batch_size

    for batch_number, start in enumerate(
        range(0, len(missing_ids), batch_size),
        start=1,
    ):
        batch = missing_ids[start:start + batch_size]

        print(
            f"MAST batch {batch_number}/{total_batches}",
            flush=True,
        )

        try:
            catalog_data = Catalogs.query_criteria(
                catalog="Tic",
                ID=batch,
            )

            for row in catalog_data:
                try:
                    tic = int(row["ID"])
                except Exception:
                    continue

                new_rows.append({
                    "TIC ID": tic,
                    "Teff": get_catalog_number(row, "Teff"),
                    "e_Teff": get_catalog_number(row, "e_Teff"),
                    "Tmag": get_catalog_number(row, "Tmag"),
                    "LumClass": get_catalog_text(row, "LumClass"),
                    "d": get_catalog_number(row, "d"),
                    "RA": get_catalog_number(row, "ra"),
                    "Dec": get_catalog_number(row, "dec"),
                })

        except Exception as batch_error:
            print(f"Batch failed: {batch_error}")
            print("Trying those TICs individually...")

            for tic in batch:
                try:
                    catalog_data = Catalogs.query_object(
                        f"TIC {tic}",
                        radius=0.0001,
                        catalog="TIC",
                    )

                    if len(catalog_data) == 0:
                        continue

                    row = catalog_data[0]

                    new_rows.append({
                        "TIC ID": tic,
                        "Teff": get_catalog_number(row, "Teff"),
                        "e_Teff": get_catalog_number(row, "e_Teff"),
                        "Tmag": get_catalog_number(row, "Tmag"),
                        "LumClass": get_catalog_text(row, "LumClass"),
                        "d": get_catalog_number(row, "d"),
                        "RA": get_catalog_number(row, "ra"),
                        "Dec": get_catalog_number(row, "dec"),
                    })

                except Exception as error:
                    print(f"TIC {tic} failed: {error}")

    if new_rows:
        cache = pd.concat(
            [cache, pd.DataFrame(new_rows)],
            ignore_index=True,
        )
        cache = cache.drop_duplicates(
            subset="TIC ID",
            keep="last",
        )
        cache.to_csv(cache_file, index=False)

    return cache[cache["TIC ID"].isin(tic_ids)].copy()

def get_random_tess_sample():
    if RANDOM_TESS_SAMPLE_CACHE.exists():
        print()
        print("Loading cached random TESS sample...")

        random_df = pd.read_csv(RANDOM_TESS_SAMPLE_CACHE)
        print(f"Random TESS rows loaded: {len(random_df)}")
        return random_df

    if not TESS_INDEX_CSV.exists():
        raise FileNotFoundError(
            f"Could not find:\n{TESS_INDEX_CSV.resolve()}"
        )

    print()
    print("=" * 70)
    print("RANDOM TESS SAMPLE")
    print("=" * 70)

    lc_index = pd.read_csv(
        TESS_INDEX_CSV,
        usecols=["TIC ID", "Sector", "File Path"],
    )

    lc_index["TIC ID"] = pd.to_numeric(
        lc_index["TIC ID"], errors="coerce"
    )
    lc_index["Sector"] = pd.to_numeric(
        lc_index["Sector"], errors="coerce"
    )

    lc_index = lc_index[
        np.isfinite(lc_index["TIC ID"])
        & np.isfinite(lc_index["Sector"])
    ].copy()

    lc_index["TIC ID"] = lc_index["TIC ID"].astype(int)
    lc_index["Sector"] = lc_index["Sector"].astype(int)

    lc_index = lc_index[
        (lc_index["Sector"] >= 27)
        & (lc_index["Sector"] <= 55)
    ].copy()

    print(
        f"Eligible sector-27-to-55 light curves: {len(lc_index)}"
    )

    if len(lc_index) < RANDOM_TESS_SAMPLE_SIZE:
        raise RuntimeError(
            f"Only {len(lc_index)} eligible light curves exist, "
            f"but {RANDOM_TESS_SAMPLE_SIZE} were requested."
        )

    random_lcs = lc_index.sample(
        n=RANDOM_TESS_SAMPLE_SIZE,
        replace=False,
        random_state=RANDOM_TESS_SEED,
    ).reset_index(drop=True)

    unique_tics = random_lcs["TIC ID"].unique().tolist()

    print(f"Random light curves selected: {len(random_lcs)}")
    print(f"Unique TICs in random sample: {len(unique_tics)}")

    random_catalog = query_tic_catalog(
        unique_tics,
        cache_file=RANDOM_TIC_CATALOG_CACHE,
    )

    random_df = random_lcs.merge(
        random_catalog,
        on="TIC ID",
        how="left",
    )

    random_df["Spectral Type"] = pd.to_numeric(
        random_df["Teff"], errors="coerce"
    ).apply(get_spectral_type)

    random_df.to_csv(
        RANDOM_TESS_SAMPLE_CACHE,
        index=False,
    )

    print(f"Saved random TESS cache: {RANDOM_TESS_SAMPLE_CACHE}")
    print("=" * 70)
    print()

    return random_df

def get_spectral_type(teff):
    if not np.isfinite(teff):
        return None
    if teff >= 30000:
        return "O"
    if teff >= 10000:
        return "B"
    if teff >= 7500:
        return "A"
    if teff >= 6000:
        return "F"
    if teff >= 5000:
        return "G"
    if teff >= 3500:
        return "K"
    return "M"

def split_random_teff_into_t1_t2(random_teff_values):
    random_teff_values = np.asarray(
        random_teff_values, dtype=float
    )
    random_teff_values = random_teff_values[
        np.isfinite(random_teff_values)
    ]

    if len(random_teff_values) < 2:
        return (
            np.array([], dtype=float),
            np.array([], dtype=float),
        )

    pair_rng = np.random.default_rng(RANDOM_TESS_SEED)
    random_teff_values = pair_rng.permutation(random_teff_values)

    if len(random_teff_values) % 2 != 0:
        random_teff_values = random_teff_values[:-1]

    pairs = random_teff_values.reshape(-1, 2)
    random_t1 = np.max(pairs, axis=1)
    random_t2 = np.min(pairs, axis=1)

    return random_t1, random_t2

def get_T(log_mass):
    mass = 10.0 ** log_mass
    return np.interp(
        mass,
        TEMP_M_NODES,
        TEMP_T_NODES,
        left=TEMP_T_NODES[0],
        right=TEMP_T_NODES[-1],
    )

def get_R(log_mass):
    mass = 10.0 ** log_mass
    return np.interp(
        mass,
        RADIUS_M_NODES,
        LOG_R_NODES,
        left=LOG_R_NODES[0],
        right=LOG_R_NODES[-1],
    )

def calculate_teff(log_mass, alpha_teff):
    return 10.0 ** (
        get_T(log_mass)
        + alpha_teff * ENVELOPE_TEMP_VAL
    )

def envelope_radius(log_mass):
    mass = 10.0 ** log_mass
    n = 4.22
    slope = 15.68
    floor = 0.01
    corner = 1.055
    ceiling = 0.17

    boundary = 1.0 / (
        1.0 / ceiling
        + 1.0 / (
            slope * (mass ** n + corner ** n) ** (1.0 / n)
            - (slope * corner - floor)
        )
    )

    return boundary

def calculate_radius(log_mass, rr):
    return 10.0 ** (
        get_R(log_mass)
        + rr * envelope_radius(log_mass)
    )

def sample_power_law(
    rng, size, minimum_mass, maximum_mass, alpha
):
    exponent = 1.0 - alpha
    u = rng.random(size)

    masses = (
        u * (
            maximum_mass ** exponent
            - minimum_mass ** exponent
        )
        + minimum_mass ** exponent
    ) ** (1.0 / exponent)

    return masses

def get_kroupa_secondary_teff_values(
    n_systems=IMF_SAMPLE_SIZE
):
    rng = np.random.default_rng(IMF_SEED)

    mass_0 = 0.08
    mass_1 = 0.08
    mass_2 = 0.5
    mass_max = 40.0

    alpha_0 = 0.3
    alpha_1 = 1.3
    alpha_2 = 2.3

    normalization_0 = 1.0
    normalization_1 = (
        normalization_0 * mass_1 ** (alpha_1 - alpha_0)
    )
    normalization_2 = (
        normalization_1 * mass_2 ** (alpha_2 - alpha_1)
    )

    weight_0 = (
        normalization_0
        * (mass_1 ** (1.0 - alpha_0)
           - mass_0 ** (1.0 - alpha_0))
        / (1.0 - alpha_0)
    )

    weight_1 = (
        normalization_1
        * (mass_2 ** (1.0 - alpha_1)
           - mass_1 ** (1.0 - alpha_1))
        / (1.0 - alpha_1)
    )

    weight_2 = (
        normalization_2
        * (mass_max ** (1.0 - alpha_2)
           - mass_2 ** (1.0 - alpha_2))
        / (1.0 - alpha_2)
    )

    probabilities = np.array(
        [weight_0, weight_1, weight_2],
        dtype=float,
    )
    probabilities = probabilities / probabilities.sum()

    number_of_stars = n_systems * 2
    branches = rng.choice(
        [0, 1, 2],
        size=number_of_stars,
        p=probabilities,
    )

    masses = np.empty(number_of_stars, dtype=float)

    branch_0 = branches == 0
    branch_1 = branches == 1
    branch_2 = branches == 2

    masses[branch_0] = sample_power_law(
        rng, branch_0.sum(),
        mass_0, mass_1, alpha_0,
    )
    masses[branch_1] = sample_power_law(
        rng, branch_1.sum(),
        mass_1, mass_2, alpha_1,
    )
    masses[branch_2] = sample_power_law(
        rng, branch_2.sum(),
        mass_2, mass_max, alpha_2,
    )

    binary_masses = masses.reshape(-1, 2)
    secondary_masses = np.min(binary_masses, axis=1)

    secondary_teff = np.array([
        10.0 ** get_T(np.log10(mass))
        for mass in secondary_masses
    ])

    return secondary_teff

def sample_prior(
    parameter_name,
    n_samples=PRIOR_SAMPLE_SIZE,
):
    info = PARAMETER_INFO[parameter_name]

    if info["status"] == "fix":
        return None

    lower = info["min"]
    upper = info["max"]
    mean, sigma = GAUSS_PRIORS[parameter_name]

    if sigma >= 1e20:
        return RNG.uniform(
            lower, upper, size=n_samples
        )

    accepted = []
    number_accepted = 0

    while number_accepted < n_samples:
        number_needed = n_samples - number_accepted

        draws = RNG.normal(
            loc=mean,
            scale=sigma,
            size=max(number_needed * 2, 1000),
        )

        valid = draws[
            (draws >= lower) & (draws <= upper)
        ]

        accepted.append(valid)
        number_accepted += len(valid)

    return np.concatenate(accepted)[:n_samples]

def make_histogram(
    values,
    x_label,
    bins,
    comparison_values=None,
    boundaries=None,
    width=575,
    height=375,
    comparison_label="Prior",
):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]

    if len(values) == 0:
        return None

    if comparison_values is not None:
        comparison_values = np.asarray(
            comparison_values, dtype=float
        )
        comparison_values = comparison_values[
            np.isfinite(comparison_values)
        ]

        if len(comparison_values) == 0:
            comparison_values = None

    if np.isscalar(bins):
        minimum = values.min()
        maximum = values.max()

        if comparison_values is not None:
            minimum = min(
                minimum, comparison_values.min()
            )
            maximum = max(
                maximum, comparison_values.max()
            )

        if boundaries is not None:
            minimum = min(minimum, boundaries[0])
            maximum = max(maximum, boundaries[1])

        if minimum == maximum:
            minimum -= 0.5
            maximum += 0.5

        edges = np.linspace(
            minimum, maximum, int(bins) + 1
        )
    else:
        edges = np.asarray(bins, dtype=float)

    density, edges = np.histogram(
        values, bins=edges, density=True
    )
    counts, _ = np.histogram(values, bins=edges)

    left = edges[:-1]
    right = edges[1:]
    centers = (left + right) / 2.0
    widths = right - left

    source = ColumnDataSource(data={
        "left": left,
        "right": right,
        "center": centers,
        "width": widths,
        "density": density,
        "count": counts,
    })

    plot = figure(
        width=width,
        height=height,
        x_axis_label=x_label,
        y_axis_label="Probability Density",
        tools="pan,wheel_zoom,box_zoom,reset,save",
    )

    bars = plot.vbar(
        x="center",
        top="density",
        width="width",
        source=source,
        fill_alpha=0.45,
        line_alpha=0.7,
        legend_label="Heartbeat sample",
    )

    plot.add_tools(
        HoverTool(
            renderers=[bars],
            tooltips=[
                ("Range", "@left{0.000} - @right{0.000}"),
                ("Density", "@density{0.0000}"),
                ("Count", "@count"),
            ],
        )
    )

    if comparison_values is not None:
        comparison_density, _ = np.histogram(
            comparison_values,
            bins=edges,
            density=True,
        )
        comparison_counts, _ = np.histogram(
            comparison_values, bins=edges
        )

        comparison_source = ColumnDataSource(data={
            "left": left,
            "right": right,
            "center": centers,
            "width": widths,
            "density": comparison_density,
            "count": comparison_counts,
        })

        comparison_bars = plot.vbar(
            x="center",
            top="density",
            width="width",
            source=comparison_source,
            fill_color="red",
            line_color="red",
            fill_alpha=0.2,
            line_alpha=0.35,
            legend_label=comparison_label,
        )

        plot.add_tools(
            HoverTool(
                renderers=[comparison_bars],
                tooltips=[
                    ("Range", "@left{0.000} - @right{0.000}"),
                    ("Density", "@density{0.0000}"),
                    ("Count", "@count"),
                ],
            )
        )

    if boundaries is not None:
        if boundaries[0] == boundaries[1]:
            plot.vspan(
                x=[boundaries[0]],
                line_width=2,
                line_dash="dashed",
                line_alpha=0.8,
            )
        else:
            plot.vspan(
                x=[boundaries[0], boundaries[1]],
                line_width=2,
                line_dash="dashed",
                line_alpha=0.8,
            )

    if len(plot.legend) > 0:
        plot.legend.visible = False

    return plot

def make_category_plot(
    categories,
    title,
    x_label,
    category_order=None,
):
    categories = pd.Series(
        categories
    ).dropna().astype(str)

    if len(categories) == 0:
        return None

    if category_order is None:
        counts = categories.value_counts().sort_index()
    else:
        counts = categories.value_counts().reindex(
            category_order,
            fill_value=0,
        )

    source = ColumnDataSource(data={
        "category": counts.index.tolist(),
        "count": counts.values,
    })

    plot = figure(
        x_range=counts.index.tolist(),
        title=title,
        width=575,
        height=375,
        x_axis_label=x_label,
        y_axis_label="Number of TICs",
        tools="pan,wheel_zoom,box_zoom,reset,save",
    )

    bars = plot.vbar(
        x="category",
        top="count",
        width=0.8,
        source=source,
        fill_alpha=0.55,
        line_alpha=0.7,
    )

    plot.add_tools(
        HoverTool(
            renderers=[bars],
            tooltips=[
                (x_label, "@category"),
                ("TICs", "@count"),
            ],
        )
    )

    return plot

def make_spectral_comparison_plot(
    derived_categories,
    random_categories,
    title,
    imf_categories=None,
):
    category_names = [
        "O", "B", "A", "F", "G", "K", "M"
    ]

    derived_categories = pd.Series(
        derived_categories
    ).dropna().astype(str)

    random_categories = pd.Series(
        random_categories
    ).dropna().astype(str)

    derived_counts = (
        derived_categories.value_counts()
        .reindex(category_names, fill_value=0)
    )
    random_counts = (
        random_categories.value_counts()
        .reindex(category_names, fill_value=0)
    )

    derived_fraction = (
        derived_counts / derived_counts.sum()
    )
    random_fraction = (
        random_counts / random_counts.sum()
    )

    derived_source = ColumnDataSource(data={
        "category": category_names,
        "fraction": derived_fraction.values,
        "count": derived_counts.values,
    })

    random_source = ColumnDataSource(data={
        "category": category_names,
        "fraction": random_fraction.values,
        "count": random_counts.values,
    })

    plot = figure(
        x_range=category_names,
        title=title,
        width=575,
        height=375,
        x_axis_label="Spectral Type",
        y_axis_label="Fraction of Sample",
        tools="pan,wheel_zoom,box_zoom,reset,save",
    )

    derived_bars = plot.vbar(
        x="category",
        top="fraction",
        width=0.8,
        source=derived_source,
        fill_alpha=0.45,
        line_alpha=0.7,
        legend_label="Derived heartbeat sample",
    )

    random_bars = plot.vbar(
        x="category",
        top="fraction",
        width=0.55,
        source=random_source,
        fill_color="red",
        line_color="red",
        fill_alpha=0.2,
        line_alpha=0.45,
        legend_label="Random TESS sample",
    )

    plot.add_tools(
        HoverTool(
            renderers=[derived_bars],
            tooltips=[
                ("Spectral Type", "@category"),
                ("Fraction", "@fraction{0.000}"),
                ("Heartbeat TICs", "@count"),
            ],
        )
    )

    plot.add_tools(
        HoverTool(
            renderers=[random_bars],
            tooltips=[
                ("Spectral Type", "@category"),
                ("Fraction", "@fraction{0.000}"),
                ("Random TESS", "@count"),
            ],
        )
    )

    if imf_categories is not None:
        imf_categories = pd.Series(
            imf_categories
        ).dropna().astype(str)

        imf_counts = (
            imf_categories.value_counts()
            .reindex(category_names, fill_value=0)
        )
        imf_fraction = imf_counts / imf_counts.sum()

        imf_source = ColumnDataSource(data={
            "category": category_names,
            "fraction": imf_fraction.values,
            "count": imf_counts.values,
        })

        imf_bars = plot.vbar(
            x="category",
            top="fraction",
            width=0.3,
            source=imf_source,
            fill_color="green",
            line_color="green",
            fill_alpha=0.35,
            line_alpha=0.65,
            legend_label="Kroupa IMF Secondaries",
        )

        plot.add_tools(
            HoverTool(
                renderers=[imf_bars],
                tooltips=[
                    ("Spectral Type", "@category"),
                    ("Fraction", "@fraction{0.000}"),
                    ("Kroupa IMF", "@count"),
                ],
            )
        )

    plot.legend.visible = False

    return plot

def main():
    high_ecc_df = load_heartbeat_sample()

    heartbeat_tics = (
        high_ecc_df["tic_id"].unique().tolist()
    )

    print()
    print("=" * 70)
    print("GETTING HEARTBEAT TIC CATALOG DATA")
    print("=" * 70)

    heartbeat_catalog = query_tic_catalog(
        heartbeat_tics,
        cache_file=HEARTBEAT_CATALOG_CACHE,
    )

    heartbeat_catalog = heartbeat_catalog.rename(
        columns={"TIC ID": "tic_id"}
    )

    high_ecc_df = high_ecc_df.merge(
        heartbeat_catalog,
        on="tic_id",
        how="left",
    )

    random_tess_df = get_random_tess_sample()

    random_teff_values = pd.to_numeric(
        random_tess_df["Teff"],
        errors="coerce",
    )
    random_teff_values = random_teff_values[
        np.isfinite(random_teff_values)
    ].to_numpy()

    (
        random_t1_teff_values,
        random_t2_teff_values,
    ) = split_random_teff_into_t1_t2(
        random_teff_values
    )

    random_t1_spectral_values = (
        pd.Series(random_t1_teff_values)
        .apply(get_spectral_type)
        .dropna()
    )

    random_t2_spectral_values = (
        pd.Series(random_t2_teff_values)
        .apply(get_spectral_type)
        .dropna()
    )

    catalog_plots = []

    heartbeat_teff = pd.to_numeric(
        high_ecc_df["Teff"],
        errors="coerce",
    )

    teff_catalog_plot = make_histogram(
        values=heartbeat_teff,
        x_label="TIC Effective Temperature (K)",
        bins=TEFF_BINS,
        comparison_values=random_teff_values,
        comparison_label="Random TESS sample",
    )

    if teff_catalog_plot is not None:
        catalog_plots.append(teff_catalog_plot)

    numeric_catalog_properties = [
        ("Tmag", "TESS Magnitude"),
        ("d", "Distance (pc)"),
        ("RA", "RA (degrees)"),
        ("Dec", "Dec (degrees)"),
    ]

    for column_name, x_label in numeric_catalog_properties:
        heartbeat_values = pd.to_numeric(
            high_ecc_df[column_name],
            errors="coerce",
        )
        random_values = pd.to_numeric(
            random_tess_df[column_name],
            errors="coerce",
        )

        property_plot = make_histogram(
            values=heartbeat_values,
            x_label=x_label,
            bins=TIC_PROPERTY_BINS,
            comparison_values=random_values,
            comparison_label="Random TESS sample",
        )

        if property_plot is not None:
            catalog_plots.append(property_plot)

    lumclass_plot = make_category_plot(
        categories=high_ecc_df["LumClass"],
        title="TIC Luminosity Class Distribution",
        x_label="LumClass",
    )

    if lumclass_plot is not None:
        catalog_plots.append(lumclass_plot)

    catalog_grid = gridplot(
        catalog_plots,
        ncols=2,
        merge_tools=False,
    )

    periods = pd.to_numeric(
        high_ecc_df["Period (days)"],
        errors="coerce",
    )

    period_bins = np.arange(
        1.0,
        30.0 + PERIOD_BIN_WIDTH,
        PERIOD_BIN_WIDTH,
    )

    period_plot = make_histogram(
        values=periods,
        x_label="Period (days)",
        bins=period_bins,
        comparison_values=None,
        width=1200,
        height=730,
    )

    if period_plot is not None and len(period_plot.legend) > 0:
        period_plot.legend.visible = False

    parameter_plots = []
    omega0_plot = None

    print()
    print("Creating model parameter histograms...")

    for parameter_name in PARAMETER_NAMES:
        if parameter_name == "noise_resc":
            continue

        if parameter_name not in high_ecc_df.columns:
            print(
                f"Skipping {parameter_name}: column not found."
            )
            continue

        values = pd.to_numeric(
            high_ecc_df[parameter_name],
            errors="coerce",
        )
        values = values[np.isfinite(values)]

        if len(values) == 0:
            continue

        info = PARAMETER_INFO[parameter_name]

        prior_samples = sample_prior(
            parameter_name,
            n_samples=PRIOR_SAMPLE_SIZE,
        )

        parameter_plot = make_histogram(
            values=values,
            x_label=parameter_name,
            bins=MODEL_PARAM_BINS,
            comparison_values=prior_samples,
            boundaries=(info["min"], info["max"]),
            comparison_label="Prior",
        )

        if parameter_plot is not None:
            parameter_plots.append(parameter_plot)
            if parameter_name == "omega0":
                omega0_plot = parameter_plot
                omega0_plot.xaxis.axis_label = r"$$\omega_0$$ (rad)"

    required_temperature_columns = [
        "logM1", "logM2", "log_Teff_1", "log_Teff_2"
    ]

    missing_temperature_columns = [
        column_name
        for column_name in required_temperature_columns
        if column_name not in high_ecc_df.columns
    ]

    if len(missing_temperature_columns) > 0:
        print(
            "Skipping derived temperatures because "
            f"columns are missing: {missing_temperature_columns}"
        )
    else:
        log_m1 = pd.to_numeric(
            high_ecc_df["logM1"], errors="coerce"
        ).to_numpy()
        log_m2 = pd.to_numeric(
            high_ecc_df["logM2"], errors="coerce"
        ).to_numpy()

        alpha_teff_1 = pd.to_numeric(
            high_ecc_df["log_Teff_1"], errors="coerce"
        ).to_numpy()
        alpha_teff_2 = pd.to_numeric(
            high_ecc_df["log_Teff_2"], errors="coerce"
        ).to_numpy()

        valid_teff_1 = (
            np.isfinite(log_m1)
            & np.isfinite(alpha_teff_1)
        )
        valid_teff_2 = (
            np.isfinite(log_m2)
            & np.isfinite(alpha_teff_2)
        )

        derived_teff_1 = np.array([
            calculate_teff(log_mass, alpha)
            for log_mass, alpha in zip(
                log_m1[valid_teff_1],
                alpha_teff_1[valid_teff_1],
            )
        ])

        derived_teff_2 = np.array([
            calculate_teff(log_mass, alpha)
            for log_mass, alpha in zip(
                log_m2[valid_teff_2],
                alpha_teff_2[valid_teff_2],
            )
        ])

        teff_upper = 12000
        teff_bin_count = 50

        if (
            len(derived_teff_1) > 0
            and len(random_t1_teff_values) > 0
        ):
            teff1_min = min(
                np.nanmin(derived_teff_1),
                np.nanmin(random_t1_teff_values),
            )

            teff1_bins = np.linspace(
                teff1_min,
                teff_upper,
                teff_bin_count + 1,
            )

            print(
                f"Derived Teff 1: {len(derived_teff_1)} systems"
            )
            print(
                f"Teff 1 median: {np.median(derived_teff_1):.1f} K"
            )

            teff_1_plot = make_histogram(
                values=derived_teff_1,
                x_label="Teff 1 (K)",
                bins=teff1_bins,
                comparison_values=random_t1_teff_values,
                comparison_label="Random TESS sample",
            )

            if teff_1_plot is not None:
                parameter_plots.append(teff_1_plot)

            derived_teff_1_spectral = (
                pd.Series(derived_teff_1)
                .apply(get_spectral_type)
                .dropna()
            )

            if (
                len(derived_teff_1_spectral) > 0
                and len(random_t1_spectral_values) > 0
            ):
                teff_1_spectral_plot = (
                    make_spectral_comparison_plot(
                        derived_categories=derived_teff_1_spectral,
                        random_categories=random_t1_spectral_values,
                        title=None,
                    )
                )
                parameter_plots.append(teff_1_spectral_plot)

        if (
            len(derived_teff_2) > 0
            and len(random_t2_teff_values) > 0
        ):
            teff2_min = min(
                np.nanmin(derived_teff_2),
                np.nanmin(random_t2_teff_values),
            )

            teff2_bins = np.linspace(
                teff2_min,
                teff_upper,
                teff_bin_count + 1,
            )

            print(
                f"Derived Teff 2: {len(derived_teff_2)} systems"
            )
            print(
                f"Teff 2 median: {np.median(derived_teff_2):.1f} K"
            )

            teff_2_plot = make_histogram(
                values=derived_teff_2,
                x_label="Teff 2 (K)",
                bins=teff2_bins,
                comparison_values=random_t2_teff_values,
                comparison_label="Random TESS sample",
            )

            if teff_2_plot is not None:
                parameter_plots.append(teff_2_plot)

            derived_teff_2_spectral = (
                pd.Series(derived_teff_2)
                .apply(get_spectral_type)
                .dropna()
            )

            if (
                len(derived_teff_2_spectral) > 0
                and len(random_t2_spectral_values) > 0
            ):
                kroupa_teff_2_values = (
                    get_kroupa_secondary_teff_values()
                )

                kroupa_spectral_2 = (
                    pd.Series(kroupa_teff_2_values)
                    .apply(get_spectral_type)
                    .dropna()
                )

                teff_2_spectral_plot = (
                    make_spectral_comparison_plot(
                        derived_categories=derived_teff_2_spectral,
                        random_categories=random_t2_spectral_values,
                        imf_categories=kroupa_spectral_2,
                        title=None,
                    )
                )

                teff_2_spectral_plot.legend.location = "top_left"
                parameter_plots.append(teff_2_spectral_plot)

    print()
    print("Creating derived radius histograms...")

    required_radius_columns = [
        "logM1", "logM2", "log_rr1", "log_rr2"
    ]

    missing_radius_columns = [
        column_name
        for column_name in required_radius_columns
        if column_name not in high_ecc_df.columns
    ]

    if len(missing_radius_columns) > 0:
        print(
            "Skipping derived radii because columns "
            f"are missing: {missing_radius_columns}"
        )
    else:
        log_m1_radius = pd.to_numeric(
            high_ecc_df["logM1"],
            errors="coerce",
        ).to_numpy()
        log_m2_radius = pd.to_numeric(
            high_ecc_df["logM2"],
            errors="coerce",
        ).to_numpy()

        rr1 = pd.to_numeric(
            high_ecc_df["log_rr1"], errors="coerce"
        ).to_numpy()
        rr2 = pd.to_numeric(
            high_ecc_df["log_rr2"], errors="coerce"
        ).to_numpy()

        valid_radius_1 = (
            np.isfinite(log_m1_radius)
            & np.isfinite(rr1)
        )
        valid_radius_2 = (
            np.isfinite(log_m2_radius)
            & np.isfinite(rr2)
        )

        derived_radius_1 = np.array([
            calculate_radius(log_mass, rr)
            for log_mass, rr in zip(
                log_m1_radius[valid_radius_1],
                rr1[valid_radius_1],
            )
        ])

        derived_radius_2 = np.array([
            calculate_radius(log_mass, rr)
            for log_mass, rr in zip(
                log_m2_radius[valid_radius_2],
                rr2[valid_radius_2],
            )
        ])

        print(
            f"Derived Radius 1: {len(derived_radius_1)} systems"
        )

        if len(derived_radius_1) > 0:
            radius_1_plot = make_histogram(
                values=derived_radius_1,
                x_label="Radius 1 (Rsun)",
                bins=RADIUS_BINS,
                comparison_values=None,
            )

            if radius_1_plot is not None:
                radius_1_plot.legend.visible = False
                parameter_plots.append(radius_1_plot)

        print(
            f"Derived Radius 2: {len(derived_radius_2)} systems"
        )

        if len(derived_radius_2) > 0:
            radius_2_plot = make_histogram(
                values=derived_radius_2,
                x_label="Radius 2 (Rsun)",
                bins=RADIUS_BINS,
                comparison_values=None,
            )

            if radius_2_plot is not None:
                radius_2_plot.legend.visible = False
                parameter_plots.append(radius_2_plot)

    parameter_grid = gridplot(
        parameter_plots,
        ncols=2,
        merge_tools=False,
    )

    layout = column(
        period_plot,
        catalog_grid,
        parameter_grid,
    )

    output_file(
        OUTPUT_FILE,
        title="High-Eccentricity Heartbeat Parameter Distributions",
    )

    save(layout)

    period_plot.yaxis.minor_tick_line_color = None

    lyla_figures = [
        (
            "period_plot",
            PERIOD_LATEX_FILE,
            r"0.55\linewidth",
        ),
        (
            "omega0_plot",
            OMEGA0_LATEX_FILE,
            r"0.55\linewidth",
        ),
        (
            "teff_1_plot",
            TEFF1_LATEX_FILE,
            r"0.55\linewidth",
        ),
        (
            "teff_1_spectral_plot",
            TEFF1_SPECTRAL_LATEX_FILE,
            r"0.55\linewidth",
        ),
        (
            "teff_2_plot",
            TEFF2_LATEX_FILE,
            r"0.55\linewidth",
        ),
        (
            "teff_2_spectral_plot",
            TEFF2_SPECTRAL_LATEX_FILE,
            r"0.55\linewidth",
        ),
        (
            "radius_1_plot",
            RADIUS1_LATEX_FILE,
            r"0.55\linewidth",
        ),
        (
            "radius_2_plot",
            RADIUS2_LATEX_FILE,
            r"0.55\linewidth",
        ),
    ]

    for plot_name, output_path, latex_height in lyla_figures:
        requested_plot = locals().get(plot_name)

        if requested_plot is None:
            print(f"Skipping Lyla PNG for {plot_name}")
            continue

        if len(requested_plot.legend) > 0:
            requested_plot.legend.visible = len(requested_plot.legend[0].items) > 1
            requested_plot.legend.location = "top_right"
            requested_plot.legend.label_text_font_size = "5.5pt"
            requested_plot.legend.glyph_width = 12
            requested_plot.legend.glyph_height = 12
            requested_plot.legend.padding = 4
            requested_plot.legend.spacing = 2
            requested_plot.legend.background_fill_alpha = 0.8

            if plot_name in ["teff_2_spectral_plot","omega0_plot","teff_1_spectral_plot"]:
                requested_plot.legend.location = "top_left"

        create_latex_figure_from_bokeh_figure(
            requested_plot,
            latex_figure_path=output_path,
            latex_width=r"0.9\linewidth",
            latex_height=latex_height,
        )

        print(f"Saved Lyla PNG: {output_path.resolve()}")

    print()
    print("=" * 70)
    print("DONE")
    print("=" * 70)

    print(f"Heartbeat systems used: {len(high_ecc_df)}")
    print(f"Random TESS light curves: {len(random_tess_df)}")

    print()
    print("Saved Bokeh HTML to:")
    print(OUTPUT_FILE.resolve())
    print("=" * 70)

if __name__ == "__main__":
    main()
