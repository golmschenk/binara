from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


INPUT_CSV = Path("model_classifications.csv")
SESSIONS_ROOT = Path("sessions")
CURVE_FILENAME = "folded_observed_and_model_light_curves.txt"
OUTPUT_CSV = Path("robust_coherent_mismatch_results.csv")
OUTPUT_PLOT = Path("robust_coherent_mismatch_vs_classification.png")

RANDOM_SEED = 42
WINDOW_FRACTION = 0.02
LOCAL_MISMATCH_PERCENTILE = 99
AMPLITUDE_LOW_PERCENTILE = 1
AMPLITUDE_HIGH_PERCENTILE = 99
PLOT_X_MAX = 1.5
REFERENCE_CUTOFF = 0.16


def calculate_robust_coherent_mismatch(phase, observed, model):
    residual = observed - model
    observed_p1 = np.percentile(observed, AMPLITUDE_LOW_PERCENTILE)
    observed_p99 = np.percentile(observed, AMPLITUDE_HIGH_PERCENTILE)
    observed_amplitude = observed_p99 - observed_p1

    if not np.isfinite(observed_amplitude) or observed_amplitude <= 0:
        raise ValueError("Observed amplitude is zero or invalid.")

    n_points = len(residual)
    window_size = int(round(WINDOW_FRACTION * n_points))
    window_size = max(3, window_size)
    window_size = min(window_size, n_points)

    circular_residual = np.concatenate([residual, residual])
    cumulative_sum = np.concatenate([[0.0], np.cumsum(circular_residual)])
    starts = np.arange(n_points)
    ends = starts + window_size
    window_sums = cumulative_sum[ends] - cumulative_sum[starts]
    window_means = window_sums / window_size

    absolute_window_means = np.abs(window_means)
    local_mismatch_p99 = np.percentile(absolute_window_means, LOCAL_MISMATCH_PERCENTILE)
    robust_coherent_mismatch = local_mismatch_p99 / observed_amplitude

    max_index = int(np.argmax(absolute_window_means))
    max_local_mean_residual = window_means[max_index]
    max_window_start_phase = phase[max_index]

    return {
        "observed_p1": observed_p1,
        "observed_p99": observed_p99,
        "observed_amplitude_p99_p1": observed_amplitude,
        "window_fraction": WINDOW_FRACTION,
        "window_points": window_size,
        "local_mismatch_p99": local_mismatch_p99,
        "robust_coherent_mismatch": robust_coherent_mismatch,
        "max_local_mean_residual": max_local_mean_residual,
        "max_window_start_phase": max_window_start_phase,
    }


def empty_result(curve_file, status):
    return {
        "curve_file": curve_file,
        "observed_p1": np.nan,
        "observed_p99": np.nan,
        "observed_amplitude_p99_p1": np.nan,
        "window_fraction": np.nan,
        "window_points": np.nan,
        "local_mismatch_p99": np.nan,
        "robust_coherent_mismatch": np.nan,
        "max_local_mean_residual": np.nan,
        "max_window_start_phase": np.nan,
        "status": status,
    }


df = pd.read_csv(INPUT_CSV)
results = []

for count, (_, row) in enumerate(df.iterrows(), start=1):
    tic_id = int(float(row["tic_id"]))
    found_file = None

    for folder in SESSIONS_ROOT.iterdir():
        if not folder.is_dir():
            continue
        if str(tic_id) not in folder.name:
            continue

        curve_file = folder / CURVE_FILENAME
        if curve_file.is_file():
            found_file = curve_file
            break

    if found_file is None:
        print(f"TIC {tic_id}: file not found")
        results.append(empty_result(np.nan, "NOT FOUND"))
        continue

    try:
        data = np.loadtxt(found_file)
        if data.size == 0:
            raise ValueError("File is empty.")

        data = np.atleast_2d(data)
        if data.shape[1] < 3:
            raise ValueError("File has fewer than 3 columns.")

        phase = data[:, 0]
        observed = data[:, 1]
        model = data[:, 2]

        valid = np.isfinite(phase) & np.isfinite(observed) & np.isfinite(model)
        phase = phase[valid]
        observed = observed[valid]
        model = model[valid]

        if len(observed) < 5:
            raise ValueError("Too few valid points.")

        order = np.argsort(phase)
        phase = phase[order]
        observed = observed[order]
        model = model[order]

        metrics = calculate_robust_coherent_mismatch(phase, observed, model)
        metrics["curve_file"] = str(found_file)
        metrics["status"] = "OK"
        results.append(metrics)

        if count == 1 or count % 50 == 0:
            print(f"[{count}/{len(df)}] TIC {tic_id}: {metrics['robust_coherent_mismatch']:.4f}")

    except Exception as exc:
        print(f"TIC {tic_id}: {exc}")
        results.append(empty_result(str(found_file), f"FAILED: {exc}"))

results_df = pd.DataFrame(results)
for column in results_df.columns:
    df[column] = results_df[column].values

df.to_csv(OUTPUT_CSV, index=False)

df["model_label_clean"] = df["model_label"].astype(str).str.strip().str.lower()
plot_df = df[df["robust_coherent_mismatch"].notna()].copy()
good = plot_df[plot_df["model_label_clean"] == "good"].copy()
bad = plot_df[plot_df["model_label_clean"] == "bad"].copy()

rng = np.random.default_rng(RANDOM_SEED)
good_y = rng.normal(loc=0.0, scale=0.055, size=len(good))
bad_y = rng.normal(loc=1.0, scale=0.055, size=len(bad))

fig, ax = plt.subplots(figsize=(12, 6))
ax.scatter(good["robust_coherent_mismatch"], good_y, s=20, alpha=0.65,
           color="tab:blue", label="Visually good")
ax.scatter(bad["robust_coherent_mismatch"], bad_y, s=20, alpha=0.65,
           color="tab:orange", label="Visually bad")
ax.set_yticks([0, 1])
ax.set_yticklabels(["Visually good", "Visually bad"])
ax.set_xlabel("Robust Coherent Mismatch\nP99(|2% local mean residual|) / (P99(observed) - P1(observed))")
ax.set_ylabel("Visual label")
ax.set_title("Robust Coherent Mismatch vs Visual Model-Quality Labels")
ax.grid(alpha=0.2)
ax.set_xlim(0, PLOT_X_MAX)
ax.axvline(REFERENCE_CUTOFF, color="black", linestyle="--", linewidth=1.5,
           label=f"Reference = {REFERENCE_CUTOFF}")
ax.legend()
fig.tight_layout()
fig.savefig(OUTPUT_PLOT, dpi=250)
plt.close(fig)

top_scores = df[df["robust_coherent_mismatch"].notna()].nlargest(15, "robust_coherent_mismatch")
print("\nLargest mismatch scores:")
print(top_scores[["tic_id", "model_label", "robust_coherent_mismatch",
                  "local_mismatch_p99", "observed_amplitude_p99_p1",
                  "window_points", "curve_file"]].to_string(index=False))

good_below = (good["robust_coherent_mismatch"] < REFERENCE_CUTOFF).sum()
good_above = (good["robust_coherent_mismatch"] >= REFERENCE_CUTOFF).sum()
bad_below = (bad["robust_coherent_mismatch"] < REFERENCE_CUTOFF).sum()
bad_above = (bad["robust_coherent_mismatch"] >= REFERENCE_CUTOFF).sum()

print(f"\nGood below/above {REFERENCE_CUTOFF}: {good_below}/{good_above}")
print(f"Bad below/above {REFERENCE_CUTOFF}: {bad_below}/{bad_above}")
print(df["status"].value_counts(dropna=False).to_string())
print(f"Saved: {OUTPUT_CSV}, {OUTPUT_PLOT}")
