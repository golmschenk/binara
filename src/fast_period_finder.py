import sys
sys.dont_write_bytecode = True

import re
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares

PROJECT_ROOT = Path(__file__).resolve().parents[2]
INFERENCE_CSV = PROJECT_ROOT / 'inference_results_2026_07_31_07_32_22.csv'
FITS_ROOT = PROJECT_ROOT.parent / 'qusi_heart_beat' / 'data' / 'tess_light_curves'
OUTPUT_ROOT = PROJECT_ROOT / 'period_folds_p95_20pct'
OUTPUT_FILENAME = 'folded_observed_lightcurve.txt'
TOP_N_UNIQUE_TICS = 5000
SECTOR_MIN = 27
SECTOR_MAX = 55
BLS_PERIODS = np.linspace(1.0, 30.0, 10000)
BLS_DURATION = 0.1
P95_RATIO_REQUIRED = 1.2
FITS_PATTERN = re.compile('phot_0*(\\d+)-s(\\d{4})', re.IGNORECASE)


def select_top_unique_tics():
    selected = []
    seen = set()
    previous_confidence = float('inf')
    inspected_rows = 0
    for chunk in pd.read_csv(
        INFERENCE_CSV, usecols=['path', 'confidence'], chunksize=10000
    ):
        for path, confidence in chunk[['path', 'confidence']].itertuples(index=False, name=None):
            inspected_rows += 1
            score = float(confidence)
            if not np.isfinite(score):
                raise ValueError(f'Invalid confidence in CSV row {inspected_rows}')
            if score > previous_confidence + 1e-12:
                raise ValueError(
                    'Inference CSV is not ranked by descending confidence. '
                    f'Problem at data row {inspected_rows}.'
                )
            previous_confidence = score
            match = FITS_PATTERN.search(str(path))
            if match is None:
                raise ValueError(f'Cannot extract TIC/sector from CSV row {inspected_rows}: {path}')
            tic_id = int(match.group(1))
            inference_sector = int(match.group(2))
            if tic_id in seen:
                continue
            seen.add(tic_id)
            selected.append((tic_id, inference_sector, score))
            if len(selected) == TOP_N_UNIQUE_TICS:
                return selected
    raise ValueError(f'Found only {len(selected):,} unique TICs.')


def tic_sector_directory(tic_id, sector):
    padded_tic = f'{int(tic_id):016d}'
    groups = [padded_tic[i:i + 4] for i in range(0, 16, 4)]
    return FITS_ROOT / f's{sector:04d}' / 'target' / Path(*groups)


def local_fits_path(tic_id, sector):
    directory = tic_sector_directory(tic_id, sector)
    padded_tic = f'{int(tic_id):016d}'
    if not directory.is_dir():
        return None
    matches = sorted(directory.glob(f'*phot_{padded_tic}-s{sector:04d}*_lc.fits'))
    if not matches:
        return None
    return matches[0]


def find_local_fits_for_tic(tic_id, inference_sector):
    sector_files = {}
    for sector in range(SECTOR_MIN, SECTOR_MAX + 1):
        path = local_fits_path(tic_id, sector)
        if path is not None:
            sector_files[sector] = path
    if not sector_files:
        print(f'  NO LOCAL FITS for TIC {tic_id}', flush=True)
    elif SECTOR_MIN <= inference_sector <= SECTOR_MAX and inference_sector not in sector_files:
        print(
            f'  WARNING: inference sector {inference_sector} not found locally; '
            'using other available sectors.'
        )
    return sector_files


def load_one_sector(fits_path):
    with fits.open(fits_path, mode='readonly') as hdul:
        data = hdul[1].data
        t = np.asarray(data['TIME'], dtype=float)
        flux = np.asarray(data['PDCSAP_FLUX'], dtype=float)
        flux_error = np.asarray(data['PDCSAP_FLUX_ERR'], dtype=float)
    valid = np.isfinite(t) & np.isfinite(flux) & np.isfinite(flux_error) & (flux_error > 0)
    t = t[valid]
    flux = flux[valid]
    flux_error = flux_error[valid]
    if len(t) == 0:
        return None
    median_flux = np.median(flux)
    if not np.isfinite(median_flux) or median_flux == 0:
        return None
    flux = flux / median_flux
    flux_error = flux_error / abs(median_flux)
    return np.column_stack((t, flux, flux_error))


def combine_local_sectors(tic_id, sector_files):
    arrays = []
    sectors_used = []
    for sector, fits_path in sorted(sector_files.items()):
        try:
            arr = load_one_sector(fits_path)
            if arr is None:
                continue
            arrays.append(arr)
            sectors_used.append(sector)
        except Exception as exc:
            print(f'  CANNOT READ TIC {tic_id} sector {sector}: {exc}')
    if not arrays:
        raise ValueError('No usable local FITS observations')
    combined = np.vstack(arrays)
    combined = combined[np.argsort(combined[:, 0])]
    return combined, sectors_used


def find_bls_period(arr, invert=False):
    t = arr[:, 0]
    y = arr[:, 1]
    yerr = arr[:, 2]
    if invert:
        search_y = -y
    else:
        search_y = y
    bls = BoxLeastSquares(t, search_y, dy=yerr)
    result = bls.power(BLS_PERIODS, BLS_DURATION)
    best_index = int(np.nanargmax(result.power))
    return float(result.period[best_index])


def bin_error_from_linear_residuals(x, y):
    if len(x) < 3:
        return np.nan
    slope, intercept = np.polyfit(x, y, 1)
    residuals = y - (slope * x + intercept)
    return float(np.std(residuals, ddof=1))


def calculate_folded_rows(combined_arr, period, nbins):
    time_values = combined_arr[:, 0]
    flux = combined_arr[:, 1]
    t0 = time_values.min()
    phase = (time_values - t0) / period % 1.0
    bin_edges = np.linspace(0, 1, nbins + 1)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    binned_time_days = bin_centers * period
    rows = []
    for i in range(nbins):
        in_bin = (phase >= bin_edges[i]) & (phase < bin_edges[i + 1])
        indices = np.where(in_bin)[0]
        if len(indices) < 3:
            continue
        flux_bin = flux[indices]
        phase_bin = phase[indices]
        mean_flux = float(np.mean(flux_bin))
        bin_error = bin_error_from_linear_residuals(phase_bin, flux_bin)
        if np.isfinite(mean_flux) and np.isfinite(bin_error):
            rows.append((float(binned_time_days[i]), mean_flux, bin_error))
    return rows


def get_p95_from_rows(rows):
    if not rows:
        return np.nan
    errors = np.asarray([row[2] for row in rows], dtype=float)
    errors = errors[np.isfinite(errors)]
    if len(errors) == 0:
        return np.nan
    return float(np.percentile(errors, 95))


def find_best_period(combined_arr, nbins):
    y_period = find_bls_period(combined_arr, invert=False)
    neg_y_period = find_bls_period(combined_arr, invert=True)
    y_rows = calculate_folded_rows(combined_arr, y_period, nbins)
    neg_y_rows = calculate_folded_rows(combined_arr, neg_y_period, nbins)
    y_p95 = get_p95_from_rows(y_rows)
    neg_y_p95 = get_p95_from_rows(neg_y_rows)
    if (
        np.isfinite(y_p95)
        and np.isfinite(neg_y_p95)
        and y_p95 >= P95_RATIO_REQUIRED * neg_y_p95
    ):
        chosen_period = neg_y_period
        chosen_rows = neg_y_rows
        chosen_branch = '-y'
    else:
        chosen_period = y_period
        chosen_rows = y_rows
        chosen_branch = 'y'
    return (
        chosen_period, chosen_rows, chosen_branch, y_period,
        neg_y_period, y_p95, neg_y_p95
    )


def save_folded_light_curve(output_path, rows, period):
    if not rows:
        raise ValueError('No valid folded bins')
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open('x', encoding='utf-8') as f:
        f.write(f'{len(rows)} {period:.10f}\n')
        for bin_time, mean_flux, bin_error in rows:
            f.write(f'{bin_time:.10f} {mean_flux:.10f} {bin_error:.10f}\n')


def main():
    if not INFERENCE_CSV.is_file():
        raise FileNotFoundError(f'Inference CSV not found: {INFERENCE_CSV}')
    if not FITS_ROOT.is_dir():
        raise FileNotFoundError(f'FITS archive not found: {FITS_ROOT}')

    selected_tics = select_top_unique_tics()
    counts = {
        'success': 0, 'missing': 0, 'failed': 0,
        'skipped': 0, 'chosen_y': 0, 'chosen_neg_y': 0
    }

    for rank, (tic_id, inference_sector, confidence) in enumerate(selected_tics, start=1):
        output_path = OUTPUT_ROOT / f'tic_id_{tic_id}' / OUTPUT_FILENAME

        if output_path.exists():
            counts['skipped'] += 1
            continue

        sector_files = find_local_fits_for_tic(tic_id, inference_sector)
        if not sector_files:
            counts['missing'] += 1
            continue

        try:
            combined_arr, sectors_used = combine_local_sectors(tic_id, sector_files)
            nbins = 300 if len(sectors_used) > 1 else 150
            (
                best_period, rows, chosen_branch, y_period,
                neg_y_period, y_p95, neg_y_p95
            ) = find_best_period(combined_arr, nbins)

            save_folded_light_curve(output_path, rows, best_period)
            counts['success'] += 1
            if chosen_branch == '-y':
                counts['chosen_neg_y'] += 1
            else:
                counts['chosen_y'] += 1

            print(
                f'[{rank}/{len(selected_tics)}] TIC {tic_id} | '
                f'y={y_period:.6f} (P95={y_p95:.6g}) | '
                f'-y={neg_y_period:.6f} (P95={neg_y_p95:.6g}) | '
                f'chosen={chosen_branch}: {best_period:.6f} d'
            )

        except FileExistsError:
            counts['skipped'] += 1
        except Exception as exc:
            counts['failed'] += 1
            print(f'[{rank}/{len(selected_tics)}] TIC {tic_id} FAILED: {exc}')

    print(f'Selected: {len(selected_tics)}')
    print(f'Saved: {counts["success"]}')
    print(f'Chosen y: {counts["chosen_y"]}')
    print(f'Chosen -y: {counts["chosen_neg_y"]}')
    print(f'Missing FITS: {counts["missing"]}')
    print(f'Failed: {counts["failed"]}')
    print(f'Skipped existing: {counts["skipped"]}')
    print(f'Output: {OUTPUT_ROOT}')


if __name__ == '__main__':
    main()
