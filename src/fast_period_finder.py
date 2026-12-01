from pathlib import Path
from time import perf_counter

import matplotlib
matplotlib.use('Agg')

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares


LOCAL_FITS_ROOT = Path(
    '/scratch/zt1/project/golmsche-prj/user/gkalapot/'
    'qusi_heart_beat/data/tess_light_curves'
)
MORPHOLOGY_FILE = Path('morphology_metric_results.csv')
RESULTS_CSV = Path('bin_error_1099_p95_20pct_results.csv')
SWITCHED_CSV = Path('bin_error_1099_p95_20pct_switched.csv')
PLOT_DIR = Path('bin_error_1099_p95_20pct_plots')
SECTOR_MIN = 27
SECTOR_MAX = 55
CHECKPOINT_EVERY = 10
RESUME = True
P95_RATIO_REQUIRED = 1.2
MIN_PERIOD = 1.0
MAX_PERIOD = 30.0
BLS_PERIODS = np.linspace(MIN_PERIOD, MAX_PERIOD, 10000)
BLS_DURATION = 0.1
master_df = pd.read_csv(MORPHOLOGY_FILE)
master_df['TIC ID'] = pd.to_numeric(master_df['TIC ID'], errors='coerce')
master_df['Analysis Label'] = pd.to_numeric(master_df['Analysis Label'], errors='coerce')
master_df = master_df.dropna(subset=['TIC ID', 'Analysis Label']).copy()
master_df['TIC ID'] = master_df['TIC ID'].astype(int)
master_df['Analysis Label'] = master_df['Analysis Label'].astype(int)
master_df = (
    master_df[['TIC ID', 'Analysis Label']]
    .drop_duplicates(subset='TIC ID')
    .reset_index(drop=True)
)
all_tics = master_df['TIC ID'].tolist()
label_lookup = dict(zip(master_df['TIC ID'], master_df['Analysis Label']))
sample_tics = all_tics
N_SAMPLE = len(sample_tics)
print('Using all TICs:', N_SAMPLE)


def load_one_sector(tic, sector):
    tic_string = f'{int(tic):016d}'
    sector_string = f'{int(sector):04d}'
    parts = [tic_string[0:4], tic_string[4:8], tic_string[8:12], tic_string[12:16]]
    target_dir = (LOCAL_FITS_ROOT / f's{sector_string}' / 'target'
                  / parts[0] / parts[1] / parts[2] / parts[3])
    if not target_dir.is_dir():
        return None
    matches = sorted(target_dir.glob(f'*phot_{tic_string}-s{sector_string}*_lc.fits'))
    if not matches:
        return None
    fits_path = matches[0]
    with fits.open(fits_path, mode='readonly') as hdul:
        data = hdul[1].data
        t = np.asarray(data['TIME'], dtype=float)
        y = np.asarray(data['PDCSAP_FLUX'], dtype=float)
        yerr = np.asarray(data['PDCSAP_FLUX_ERR'], dtype=float)
    good = np.isfinite(t) & np.isfinite(y) & np.isfinite(yerr) & (yerr > 0)
    t = t[good]
    y = y[good]
    yerr = yerr[good]
    if len(t) == 0:
        return None
    median_flux = np.nanmedian(y)
    if not np.isfinite(median_flux) or median_flux == 0:
        return None
    y = y / median_flux
    yerr = yerr / abs(median_flux)
    return np.column_stack([t, y, yerr])


def load_combined_data(tic):
    arrays = []
    sectors_used = []
    for sector in range(SECTOR_MIN, SECTOR_MAX + 1):
        arr = load_one_sector(tic, sector)
        if arr is None:
            continue
        arrays.append(arr)
        sectors_used.append(sector)
    if not arrays:
        return None, []
    combined = np.vstack(arrays)
    combined = combined[np.argsort(combined[:, 0])]
    return combined, sectors_used


def find_bls_period(t, y, yerr, invert=False):
    if invert:
        search_y = -y
    else:
        search_y = y
    bls = BoxLeastSquares(t, search_y, dy=yerr)
    result = bls.power(BLS_PERIODS, BLS_DURATION)
    best_index = int(np.nanargmax(result.power))
    best_period = float(result.period[best_index])
    best_power = float(result.power[best_index])
    return best_period, best_power


def bin_error_from_linear_residuals(x, y):
    if len(x) < 3:
        return np.nan
    a, b = np.polyfit(x, y, 1)
    residuals = y - (a * x + b)
    return float(np.std(residuals, ddof=1))


def fold_bin_and_errors(t, y, period, nbins):
    t0 = np.min(t)
    phase = (t - t0) / period % 1.0
    bin_edges = np.linspace(0.0, 1.0, nbins + 1)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    binned_flux = np.full(nbins, np.nan)
    binned_error = np.full(nbins, np.nan)
    for i in range(nbins):
        in_bin = (phase >= bin_edges[i]) & (phase < bin_edges[i + 1])
        idx = np.where(in_bin)[0]
        n = len(idx)
        if n < 3:
            continue
        fl_bin = y[idx]
        ph_bin = phase[idx]
        binned_flux[i] = np.mean(fl_bin)
        binned_error[i] = bin_error_from_linear_residuals(ph_bin, fl_bin)
    return {
        'phase': phase,
        'bin_phase': bin_centers,
        'bin_flux': binned_flux,
        'bin_error': binned_error,
    }


def get_p95(errors):
    errors = np.asarray(errors, dtype=float)
    valid = errors[np.isfinite(errors)]
    if len(valid) == 0:
        return np.nan
    return float(np.percentile(valid, 95))


def automatic_period_finder(t, y, yerr, nbins):
    y_period, y_power = find_bls_period(t, y, yerr, invert=False)
    neg_y_period, neg_y_power = find_bls_period(t, y, yerr, invert=True)
    y_fold = fold_bin_and_errors(t, y, y_period, nbins)
    y_p95 = get_p95(y_fold['bin_error'])
    neg_y_fold = fold_bin_and_errors(t, y, neg_y_period, nbins)
    neg_y_p95 = get_p95(neg_y_fold['bin_error'])
    if (np.isfinite(y_p95) and np.isfinite(neg_y_p95)
            and y_p95 >= P95_RATIO_REQUIRED * neg_y_p95):
        chosen_period = neg_y_period
        chosen_branch = '-y'
    else:
        chosen_period = y_period
        chosen_branch = 'y'
    if np.isfinite(y_p95) and np.isfinite(neg_y_p95) and neg_y_p95 > 0:
        p95_ratio = y_p95 / neg_y_p95
        y_p95_bigger_percent = (p95_ratio - 1.0) * 100.0
    else:
        p95_ratio = np.nan
        y_p95_bigger_percent = np.nan
    return {
        'y_period': y_period,
        'neg_y_period': neg_y_period,
        'chosen_period': chosen_period,
        'chosen_branch': chosen_branch,
        'y_power': y_power,
        'neg_y_power': neg_y_power,
        'y_p95': y_p95,
        'neg_y_p95': neg_y_p95,
        'p95_ratio_y_over_neg_y': p95_ratio,
        'y_p95_bigger_percent': y_p95_bigger_percent,
        'y_fold': y_fold,
        'neg_y_fold': neg_y_fold,
    }


results = []
completed_tics = set()
if RESUME and RESULTS_CSV.exists():
    previous = pd.read_csv(RESULTS_CSV)
    if 'tic' in previous.columns:
        previous['tic'] = pd.to_numeric(previous['tic'], errors='coerce')
        previous = previous.dropna(subset=['tic'])
        previous['tic'] = previous['tic'].astype(int)
        results = previous.to_dict(orient='records')
        completed_tics = set(previous['tic'].tolist())
        print('Resuming.')
        print('Already completed:', len(completed_tics))
        print()
run_start = perf_counter()

for number, tic in enumerate(sample_tics, start=1):
    if tic in completed_tics:
        continue
    tic_start = perf_counter()
    arr, sectors = load_combined_data(tic)
    if arr is None:
        print(f'[{number}/{len(sample_tics)}] TIC {tic} | NO DATA')
        results.append({
            'tic': tic,
            'analysis_label': label_lookup.get(tic, np.nan),
            'status': 'NO LOCAL DATA',
        })
        continue
    t = arr[:, 0]
    y = arr[:, 1]
    yerr = arr[:, 2]
    if len(sectors) > 1:
        nbins = 300
    else:
        nbins = 150
    finder_start = perf_counter()
    try:
        finder = automatic_period_finder(t, y, yerr, nbins)
    except Exception as exc:
        print(f'[{number}/{len(sample_tics)}] TIC {tic} | FAILED: {repr(exc)}')
        results.append({
            'tic': tic,
            'analysis_label': label_lookup.get(tic, np.nan),
            'status': 'FAILED',
            'error': repr(exc),
        })
        continue
    finder_seconds = perf_counter() - finder_start
    y_period = finder['y_period']
    neg_y_period = finder['neg_y_period']
    chosen_period = finder['chosen_period']
    period_difference = abs(neg_y_period / y_period - 1.0) * 100.0
    total_seconds = perf_counter() - tic_start
    results.append({
        'tic': tic,
        'analysis_label': label_lookup.get(tic, np.nan),
        'original_y_period': y_period,
        'inverted_neg_y_period': neg_y_period,
        'chosen_period': chosen_period,
        'chosen_branch': finder['chosen_branch'],
        'y_error_p95': finder['y_p95'],
        'neg_y_error_p95': finder['neg_y_p95'],
        'p95_ratio_y_over_neg_y': finder['p95_ratio_y_over_neg_y'],
        'y_p95_bigger_percent': finder['y_p95_bigger_percent'],
        'percent_period_difference': period_difference,
        'y_bls_power': finder['y_power'],
        'neg_y_bls_power': finder['neg_y_power'],
        'n_points': len(t),
        'n_sectors': len(sectors),
        'sectors': ','.join((str(s) for s in sectors)),
        'nbins': nbins,
        'finder_seconds': finder_seconds,
        'total_seconds': total_seconds,
        'status': 'OK',
    })
    print(
        f'[{number}/{len(sample_tics)}] TIC {tic} | '
        f'y={y_period:.6f} | -y={neg_y_period:.6f} | '
        f"y_P95={finder['y_p95']:.6g} | -y_P95={finder['neg_y_p95']:.6g} | "
        f"y is {finder['y_p95_bigger_percent']:.1f}% bigger | "
        f"chosen={finder['chosen_branch']} | {finder_seconds:.2f}s"
    )
    if len(results) % CHECKPOINT_EVERY == 0:
        checkpoint_df = pd.DataFrame(results).drop_duplicates(subset='tic', keep='last')
        checkpoint_df.to_csv(RESULTS_CSV, index=False)
        print('Checkpoint saved:', len(checkpoint_df))

results_df = pd.DataFrame(results).drop_duplicates(subset='tic', keep='last').reset_index(drop=True)
results_df.to_csv(RESULTS_CSV, index=False)

switched_df = results_df[
    (results_df['status'] == 'OK') & (results_df['chosen_branch'] == '-y')
].copy()
switched_df = (switched_df.sort_values('y_p95_bigger_percent', ascending=False)
               .reset_index(drop=True))
switched_df.to_csv(SWITCHED_CSV, index=False)


def draw_fold(ax, t, y, period, nbins, title):
    folded = fold_bin_and_errors(t, y, period, nbins)
    phase = folded['phase']
    order = np.argsort(phase)
    ax.scatter(phase[order], y[order], s=2, alpha=0.15, rasterized=True)
    valid = np.isfinite(folded['bin_flux']) & np.isfinite(folded['bin_error'])
    ax.errorbar(
        folded['bin_phase'][valid], folded['bin_flux'][valid],
        yerr=folded['bin_error'][valid], fmt='o', markersize=2.2,
        linewidth=0.7, capsize=0, alpha=0.75
    )
    ax.plot(folded['bin_phase'][valid], folded['bin_flux'][valid], linewidth=1.3)
    p95 = get_p95(folded['bin_error'])
    ax.set_title(f'{title}\n{period:.8f} d | P95={p95:.6g}')
    ax.set_xlim(0, 1)
    ax.set_xlabel('Phase')
    ax.set_ylabel('Normalized flux')
    ax.grid(alpha=0.2)


PLOT_DIR.mkdir(parents=True, exist_ok=True)
plot_count = 0
print()
print('=' * 100)
print('CREATING -y SWITCH PLOTS')
print('=' * 100)
print('Number chosen -y:', len(switched_df))
print()
for index, row in switched_df.iterrows():
    tic = int(row['tic'])
    y_period = float(row['original_y_period'])
    neg_y_period = float(row['inverted_neg_y_period'])
    nbins = int(row['nbins'])
    arr, sectors = load_combined_data(tic)
    if arr is None:
        continue
    t = arr[:, 0]
    y = arr[:, 1]
    y_low = float(np.percentile(y, 0.5))
    y_high = float(np.percentile(y, 99.5))
    y_range = y_high - y_low
    if not np.isfinite(y_range) or y_range <= 0:
        y_range = 0.01
    padding = 0.1 * y_range
    fig, axes = plt.subplots(1, 2, figsize=(15, 5.8), sharey=True)
    draw_fold(axes[0], t, y, y_period, nbins, 'ORIGINAL BLS (y)')
    draw_fold(axes[1], t, y, neg_y_period, nbins, 'CHOSEN BLS (-y)')
    for ax in axes:
        ax.set_ylim(y_low - padding, y_high + padding)
    bigger_percent = float(row['y_p95_bigger_percent'])
    fig.suptitle(
        f'TIC {tic} | y={y_period:.6f} d | -y={neg_y_period:.6f} d | '
        f'y P95 is {bigger_percent:.1f}% bigger',
        fontsize=13
    )
    fig.text(
        0.5, 0.92,
        f"y P95={row['y_error_p95']:.6g} | "
        f"-y P95={row['neg_y_error_p95']:.6g} | switch threshold=20%",
        ha='center', fontsize=9
    )
    plt.tight_layout(rect=[0, 0, 1, 0.88])
    output_path = PLOT_DIR / (
        f'tic_{tic}_y_{y_period:.5f}_negy_{neg_y_period:.5f}_'
        f'yp95_{bigger_percent:.1f}pct_bigger.png'
    )
    plt.savefig(output_path, dpi=180, bbox_inches='tight')
    plt.close(fig)
    plot_count += 1
    print(f'[{plot_count}/{len(switched_df)}] TIC {tic} | '
          f'y P95 is {bigger_percent:.1f}% bigger | SAVED')


successful = results_df[results_df['status'] == 'OK'].copy()
n_y = int(np.sum(successful['chosen_branch'] == 'y'))
n_neg_y = int(np.sum(successful['chosen_branch'] == '-y'))
total_runtime = perf_counter() - run_start
print()
print('=' * 100)
print('FINAL SUMMARY')
print('=' * 100)
print('Requested:', N_SAMPLE)
print('Successful:', len(successful))
print('Chosen y:', n_y)
print('Chosen -y:', n_neg_y)
print('Plots created:', plot_count)
print()
print('RULE:')
print('Choose -y only when y_P95 >= 1.20 * neg_y_P95')
print()
print('Total runtime:', f'{total_runtime / 60.0:.2f} minutes')
print()
print('All results:', RESULTS_CSV)
print('Chosen -y results:', SWITCHED_CSV)
print('Plots:', PLOT_DIR)
print('=' * 100)
