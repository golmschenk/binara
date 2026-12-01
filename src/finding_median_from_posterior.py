from pathlib import Path
import shutil

import numpy as np
import pandas as pd


CLASSIFICATIONS_FILE = Path("model_classifications.csv")
SESSIONS_DIR = Path("sessions")
BURN_IN_ITERATION = 500_000
BACKUP_FILE = Path("model_classifications_backup_before_medians.csv")
FAILED_FILE = Path("posterior_median_failures.csv")

PARAMETER_NAMES = [
    "logM1", "logM2", "logPdays", "e", "cos_inc", "omega0", "T0",
    "log_rr1", "log_rr2", "mu_1", "tau_1", "mu_2", "tau_2",
    "alpha_ref_1", "alpha_ref_2", "log_beam_1", "log_beam_2",
    "log_Teff_1", "log_Teff_2", "blending", "flux_tune", "noise_resc",
]

METADATA_COLUMNS = [
    "posterior_samples",
    "first_posterior_iteration",
    "last_posterior_iteration",
]


def load_posterior_samples(states_path):
    data = np.atleast_2d(np.loadtxt(states_path))
    if data.shape[1] < 24:
        raise ValueError(f"{states_path} has only {data.shape[1]} columns; expected at least 24.")

    iterations = data[:, 0]
    samples = data[:, 2:24]
    burn_in_mask = iterations >= BURN_IN_ITERATION
    posterior_iterations = iterations[burn_in_mask]
    samples = samples[burn_in_mask]

    if len(samples) == 0:
        raise ValueError(f"No samples exist at or after iteration {BURN_IN_ITERATION:,}")

    finite_mask = np.all(np.isfinite(samples), axis=1)
    samples = samples[finite_mask]
    posterior_iterations = posterior_iterations[finite_mask]

    if len(samples) == 0:
        raise ValueError("No finite posterior samples remain after burn-in.")

    return posterior_iterations, samples


def calculate_medians(tic_id, sector):
    session_dir = SESSIONS_DIR / f"tic_id_{tic_id}_sector_{sector}"
    if not session_dir.is_dir():
        raise FileNotFoundError(f"Session directory not found: {session_dir}")

    states_path = session_dir / "states.txt"
    if not states_path.exists():
        raise FileNotFoundError(f"states.txt not found in {session_dir}")
    if states_path.stat().st_size == 0:
        raise ValueError(f"states.txt is empty in {session_dir}")

    iterations, samples = load_posterior_samples(states_path)
    medians = np.median(samples, axis=0)
    if len(medians) != len(PARAMETER_NAMES):
        raise ValueError(
            f"Expected {len(PARAMETER_NAMES)} parameter medians but got {len(medians)}"
        )

    result = dict(zip(PARAMETER_NAMES, medians))
    result["posterior_samples"] = len(samples)
    result["first_posterior_iteration"] = int(iterations[0])
    result["last_posterior_iteration"] = int(iterations[-1])
    return result


def main():
    if not CLASSIFICATIONS_FILE.exists():
        raise FileNotFoundError(f"Could not find {CLASSIFICATIONS_FILE.resolve()}")
    if not SESSIONS_DIR.exists():
        raise FileNotFoundError(f"Could not find {SESSIONS_DIR.resolve()}")

    if not BACKUP_FILE.exists():
        shutil.copy2(CLASSIFICATIONS_FILE, BACKUP_FILE)

    df = pd.read_csv(CLASSIFICATIONS_FILE)
    required_columns = {"tic_id", "sector", "model_label"}
    missing = required_columns - set(df.columns)
    if missing:
        raise KeyError(f"Missing required columns: {sorted(missing)}")

    df["tic_id"] = pd.to_numeric(df["tic_id"], errors="coerce")
    df["sector"] = pd.to_numeric(df["sector"], errors="coerce")
    df["model_label"] = df["model_label"].fillna("").astype(str).str.strip().str.lower()

    duplicates = df[df.duplicated(subset=["tic_id", "sector"], keep=False)]
    if len(duplicates) > 0:
        raise ValueError("Duplicate TIC/sector rows exist in model_classifications.csv")

    for column in PARAMETER_NAMES + METADATA_COLUMNS:
        if column not in df.columns:
            df[column] = np.nan

    classified_indices = df.index[df["model_label"].isin(["good", "bad"])]
    print(f"Processing {len(classified_indices)} classified models")

    successes = 0
    failures = []
    for index in classified_indices:
        row = df.loc[index]
        tic_id = int(row["tic_id"])
        sector = int(row["sector"])
        label = row["model_label"]

        try:
            result = calculate_medians(tic_id, sector)
            for column, value in result.items():
                df.at[index, column] = value
            successes += 1
        except Exception as error:
            print(f"Failed TIC {tic_id}, sector {sector}: {error}")
            failures.append({
                "tic_id": tic_id,
                "sector": sector,
                "model_label": label,
                "error": str(error),
            })

    df.to_csv(CLASSIFICATIONS_FILE, index=False)

    if failures:
        pd.DataFrame(failures).to_csv(FAILED_FILE, index=False)
    elif FAILED_FILE.exists():
        FAILED_FILE.unlink()

    processed = df[df["model_label"].isin(["good", "bad"])]
    complete_mask = processed[PARAMETER_NAMES].notna().all(axis=1)

    print(f"Calculated medians: {successes}")
    print(f"Failures: {len(failures)}")
    print(f"Models with all 22 medians: {complete_mask.sum()}/{len(processed)}")
    print(f"Updated: {CLASSIFICATIONS_FILE}")
    if failures:
        print(f"Failure details: {FAILED_FILE}")


if __name__ == "__main__":
    main()
