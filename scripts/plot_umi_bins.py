#!/usr/bin/env python3
"""
plot_umi_bins.py — Generate UMI bin analysis plots from L3Rseq step 04 output.

Reads the TSV files produced by longread-umi binning and (optionally) the
step 10 CSV to compute per-bin-size quality metrics.

Usage:
    # Single sample — bin size histogram only (step 04 data)
    conda run -n analysis python3 scripts/plot_umi_bins.py runs/E230426_barcode48 \
        --sample barcode48/barcode48_RPI_3

    # Single sample — full analysis with quality (needs step 10 CSV)
    conda run -n analysis python3 scripts/plot_umi_bins.py runs/E230426_barcode48 \
        --sample barcode48/barcode48_RPI_3 --quality

    # All samples in a run directory
    conda run -n analysis python3 scripts/plot_umi_bins.py runs/E230426_barcode48 --quality

    # Compare two runs (e.g., longread-umi vs UMIC-seq)
    conda run -n analysis python3 scripts/plot_umi_bins.py runs/E230426_barcode48 \
        --compare runs/E230426_barcode48_UMICseq \
        --sample barcode48/barcode48_RPI_3 --quality

Output: PNG saved to {run_dir}/figures/ by default, or in --outdir.
"""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

# Consistent color scheme for nucleotide conversions (Tableau-inspired, colorblind-friendly)
CONVERSION_COLORS = {
    'CA': '#4E79A7',  # steel blue
    'CG': '#59A14F',  # green
    'CT': '#E15759',  # coral red
    'AC': '#F28E2B',  # orange
    'AG': '#B07AA1',  # purple
    'AT': '#BAB0AC',  # warm grey
    'GA': '#9C755F',  # brown
    'GC': '#EDC948',  # gold
    'GT': '#86BCB6',  # sage
    'TA': '#FF9DA7',  # pink
    'TC': '#76B7B2',  # teal
    'TG': '#FABFD2',  # light pink
}

def require_matplotlib():
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.gridspec as gridspec
        import matplotlib.pyplot as plt
        import numpy as np
        return plt, gridspec, np
    except ImportError:
        print("ERROR: matplotlib and numpy are required.", file=sys.stderr)
        print("       pip install matplotlib numpy", file=sys.stderr)
        sys.exit(1)


def _is_umic_seq(run_dir, sample):
    """Detect if sample was processed with UMIC-seq (has UMIclusterfull.log)."""
    return (Path(run_dir) / "04_umi" / sample / "UMIclusterfull.log").exists()


def find_samples(run_dir):
    """Find all barcode/RPI sample directories under 04_umi/."""
    samples = []
    umi_dir = Path(run_dir) / "04_umi"
    if not umi_dir.exists():
        return samples
    for bc_dir in sorted(umi_dir.iterdir()):
        if not bc_dir.is_dir():
            continue
        for rpi_dir in sorted(bc_dir.iterdir()):
            if not rpi_dir.is_dir():
                continue
            # Accept either longread-umi (read_binning/) or UMIC-seq (UMIclusterfull.log)
            has_lr = (rpi_dir / "read_binning" / "umi_cluster_stats.tsv").exists()
            has_um = (rpi_dir / "UMIclusterfull.log").exists()
            if has_lr or has_um:
                samples.append(f"{bc_dir.name}/{rpi_dir.name}")
    return samples


def _parse_umic_log(run_dir, sample):
    """Parse UMIclusterfull.log to extract cluster sizes."""
    path = Path(run_dir) / "04_umi" / sample / "UMIclusterfull.log"
    sizes = []
    if not path.exists():
        return sizes
    with open(path) as f:
        for line in f:
            m = re.findall(r'Cluster \d+: (\d+) entries', line)
            sizes.extend(int(x) for x in m)
    return sizes


def load_cluster_stats(run_dir, sample):
    """Load cluster stats — longread-umi TSV or UMIC-seq log."""
    # Try longread-umi format first
    path = Path(run_dir) / "04_umi" / sample / "read_binning" / "umi_cluster_stats.tsv"
    if path.exists():
        stats = {}
        with open(path) as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                stats[f"{row['stage']}_{row['metric']}"] = row['value']
        return stats

    # Fall back to UMIC-seq: build stats from cluster log
    sizes = _parse_umic_log(run_dir, sample)
    if not sizes:
        return {}
    min_bin = 3
    kept = [s for s in sizes if s >= min_bin]
    small = [s for s in sizes if s < min_bin]
    return {
        'bins_total_bins': str(len(sizes)),
        'bins_kept_bins': str(len(kept)),
        'bins_small_bins': str(len(small)),
        'bins_reads_in_kept_bins': str(sum(kept)),
        'bins_reads_assigned': str(sum(sizes)),
        'bins_min_bin_size': str(min_bin),
        'dedup_max_cluster_size': str(max(sizes)) if sizes else '0',
        'dedup_mean_cluster_size': f'{sum(sizes)/len(sizes):.1f}' if sizes else '0',
    }


def load_cluster_size_dist(run_dir, sample):
    """Load bin size distribution — final read counts per bin.

    For longread-umi: prefers umi_binning_stats.txt (post-BWA assignment)
    over umi_cluster_size_dist.tsv (pre-assignment UMI cluster sizes).
    The BWA step reassigns reads from removed singletons to nearby bins,
    so the final bin sizes can be larger than the initial cluster sizes.

    For UMIC-seq: parses UMIclusterfull.log (no remapping step).
    """
    # longread-umi: prefer final bin sizes from umi_binning_stats.txt
    stats_path = Path(run_dir) / "04_umi" / sample / "read_binning" / "umi_binning_stats.txt"
    if stats_path.exists():
        dist = defaultdict(int)
        with open(stats_path) as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                dist[int(row['read_count'])] += 1
        return dict(dist)

    # longread-umi fallback: umi_cluster_size_dist.tsv (older pipeline versions)
    tsv_path = Path(run_dir) / "04_umi" / sample / "read_binning" / "umi_cluster_size_dist.tsv"
    if tsv_path.exists():
        dist = {}
        with open(tsv_path) as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                dist[int(row['cluster_size'])] = int(row['count'])
        return dist

    # UMIC-seq: parse cluster sizes from log
    sizes = _parse_umic_log(run_dir, sample)
    if not sizes:
        return {}
    dist = defaultdict(int)
    for s in sizes:
        dist[s] += 1
    return dict(dist)


def load_bin_size_dist(run_dir, sample):
    """Load umi_bin_size_dist.tsv → list of (bin_name, reads, status)."""
    path = Path(run_dir) / "04_umi" / sample / "read_binning" / "umi_bin_size_dist.tsv"
    bins = []
    if not path.exists():
        return bins
    with open(path) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            bins.append((row['bin_name'], int(row['reads']), row['status']))
    return bins


def parse_vr(vr_string):
    """Parse VR tag value into conversion type counts.

    Input: 'VR:Z:11CT;84CT;262AG;' or '11CT;84CT;262AG;'
    Returns: {'CT': 2, 'AG': 1}
    """
    s = re.sub(r'^VR:Z:', '', str(vr_string))
    counts = defaultdict(int)
    for m in re.finditer(r'\d+([ACGT]{2})', s):
        counts[m.group(1)] += 1
    return dict(counts)


def load_csv_quality(run_dir, sample):
    """Load step 10 CSV, return per-read (bin_size, editing_count, noise_count, matched_length)."""
    # Find CSV — naming: barcode_rpi.csv at 10_csv/
    bc, rpi = sample.split('/')
    csv_dir = Path(run_dir) / "10_csv"
    candidates = list(csv_dir.glob(f"*{rpi}*.csv")) if csv_dir.exists() else []
    if not candidates:
        # Try subdirectory pattern
        csv_dir2 = Path(run_dir) / "10_csv" / bc / rpi
        candidates = list(csv_dir2.glob("*.csv")) if csv_dir2.exists() else []
    if not candidates:
        return None

    csv_path = candidates[0]

    # Build bin_name → bin_size lookup from umi_binning_stats.txt
    stats_path = Path(run_dir) / "04_umi" / sample / "read_binning" / "umi_binning_stats.txt"
    bin_sizes = {}
    if stats_path.exists():
        with open(stats_path) as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                name = row['umi_name'].split(';')[0]  # "umi286" from "umi286;size=11"
                bin_sizes[name] = int(row['read_count'])

    records = []
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            qname = row['QNAME']
            # QNAME format: "umi642bins;ubs=6"
            bin_name_match = re.match(r'(umi\d+)bins', qname)
            ubs_match = re.search(r'ubs=(\d+)', qname)
            if not bin_name_match:
                continue

            bin_name = bin_name_match.group(1)
            bin_size = int(ubs_match.group(1)) if ubs_match else bin_sizes.get(bin_name, 0)

            ec_raw = row.get('editing_count', '0')
            nc_raw = row.get('noise_count', '0')
            ml_raw = row.get('matched_length', '0')

            # Strip SAM tag prefix if present
            ec = int(re.sub(r'.*:', '', str(ec_raw)) or 0)
            nc = int(re.sub(r'.*:', '', str(nc_raw)) or 0)
            ml = int(re.sub(r'.*:', '', str(ml_raw)) or 0)

            records.append((bin_size, ec, nc, ml))

    return records


def load_csv_variants(run_dir, sample):
    """Load step 10 CSV variant data, return per-read conversion info.

    Returns: [(bin_size, conversions_dict, matched_length), ...] or None.
    """
    bc, rpi = sample.split('/')
    csv_dir = Path(run_dir) / "10_csv"
    candidates = list(csv_dir.glob(f"*{rpi}*.csv")) if csv_dir.exists() else []
    if not candidates:
        csv_dir2 = Path(run_dir) / "10_csv" / bc / rpi
        candidates = list(csv_dir2.glob("*.csv")) if csv_dir2.exists() else []
    if not candidates:
        return None

    csv_path = candidates[0]

    stats_path = Path(run_dir) / "04_umi" / sample / "read_binning" / "umi_binning_stats.txt"
    bin_sizes = {}
    if stats_path.exists():
        with open(stats_path) as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                name = row['umi_name'].split(';')[0]
                bin_sizes[name] = int(row['read_count'])

    records = []
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            qname = row['QNAME']
            bin_name_match = re.match(r'(umi\d+)bins', qname)
            ubs_match = re.search(r'ubs=(\d+)', qname)
            if not bin_name_match:
                continue
            bin_name = bin_name_match.group(1)
            bin_size = int(ubs_match.group(1)) if ubs_match else bin_sizes.get(bin_name, 0)

            ml_raw = row.get('matched_length', '0')
            ml = int(re.sub(r'.*:', '', str(ml_raw)) or 0)

            vr = row.get('All_mismatches', '')
            conversions = parse_vr(vr)
            records.append((bin_size, conversions, ml))

    return records if records else None


def compute_conversion_by_binsize(variant_records, editing_patterns):
    """Aggregate conversion rates by bin size, split into editing vs noise.

    Returns: {size: {'editing': {conv: rate_per_1k}, 'noise': {conv: rate_per_1k},
              'editing_counts': {conv: count}, 'noise_counts': {conv: count},
              'reads': n, 'total_ml': ml}}
    """
    editing_set = set(editing_patterns)
    by_size = defaultdict(lambda: {'editing_counts': defaultdict(int),
                                   'noise_counts': defaultdict(int),
                                   'total_ml': 0, 'reads': 0})

    for bs, convs, ml in variant_records:
        if bs <= 0:
            continue
        entry = by_size[bs]
        entry['reads'] += 1
        entry['total_ml'] += ml
        for conv, count in convs.items():
            if conv in editing_set:
                entry['editing_counts'][conv] += count
            else:
                entry['noise_counts'][conv] += count

    result = {}
    for size in sorted(by_size):
        entry = by_size[size]
        ml = entry['total_ml']
        result[size] = {
            'editing': {c: v / ml * 1000 if ml > 0 else 0
                        for c, v in entry['editing_counts'].items()},
            'noise': {c: v / ml * 1000 if ml > 0 else 0
                      for c, v in entry['noise_counts'].items()},
            'editing_counts': dict(entry['editing_counts']),
            'noise_counts': dict(entry['noise_counts']),
            'reads': entry['reads'],
            'total_ml': ml,
        }
    return result


def compute_quality_by_binsize(records):
    """Group records by bin_size, return per-size metrics."""
    by_size = defaultdict(list)
    for bs, ec, nc, ml in records:
        if bs > 0:
            by_size[bs].append((ec, nc, ml))

    result = {}
    for size in sorted(by_size):
        entries = by_size[size]
        n = len(entries)
        error_free = sum(1 for _, nc, _ in entries if nc == 0)
        total_noise = sum(nc for _, nc, _ in entries)
        total_ml = sum(ml for _, _, ml in entries)
        noise_per_1k = (total_noise / total_ml * 1000) if total_ml > 0 else 0
        result[size] = {
            'reads': n,
            'error_free_pct': error_free / n * 100 if n > 0 else 0,
            'noise_per_1k': noise_per_1k,
        }
    return result


def compute_threshold_table(records, min_bin=1, cluster_dist=None):
    """Compute quality at each bin size threshold, starting from min_bin.

    Thresholds below min_bin are omitted because those bins were already
    excluded at step 04 and never entered the pipeline.

    If cluster_dist is provided (dict of {size: count} from step 04),
    each row also includes the number of bins that entered the pipeline
    and the survival rate to step 10.
    """
    rows = []
    for thresh in range(min_bin, min_bin + 5):
        subset = [(ec, nc, ml) for bs, ec, nc, ml in records if bs >= thresh]
        n = len(subset)
        if n == 0:
            continue
        error_free = sum(1 for _, nc, _ in subset if nc == 0)
        total_noise = sum(nc for _, nc, _ in subset)
        total_ml = sum(ml for _, _, ml in subset)
        noise_per_1k = (total_noise / total_ml * 1000) if total_ml > 0 else 0
        row = {
            'threshold': f'n >= {thresh}',
            'reads': n,
            'error_free_pct': error_free / n * 100,
            'noise_per_1k': noise_per_1k,
        }
        if cluster_dist is not None:
            bins = sum(c for s, c in cluster_dist.items() if s >= thresh)
            row['bins'] = bins
            row['survival_pct'] = n / bins * 100 if bins > 0 else 0
        rows.append(row)
    return rows


def plot_single(run_dir, sample, quality_records, outpath, method_label="longread-umi",
                variant_records=None, editing_patterns=None):
    """Generate a bin analysis plot for a single sample."""
    plt, gridspec, np = require_matplotlib()

    stats = load_cluster_stats(run_dir, sample)
    cluster_dist = load_cluster_size_dist(run_dir, sample)

    if not cluster_dist:
        print(f"  WARNING: No cluster distribution data for {sample}", file=sys.stderr)
        return

    has_quality = quality_records is not None and len(quality_records) > 0
    has_variants = has_quality and variant_records is not None and len(variant_records) > 0
    if editing_patterns is None:
        editing_patterns = ['CT']

    # Layout: 6 panels when variant data available, 4 for quality-only, 1 for basic
    if has_variants:
        nrows = 6
        height_ratios = [3, 3, 3, 3, 2, 3]
        fig_h = 32
    elif has_quality:
        nrows = 4
        height_ratios = [3, 3, 3, 2]
        fig_h = 20
    else:
        nrows = 1
        fig_h = 6

    fig = plt.figure(figsize=(10, fig_h))
    fig.patch.set_facecolor('white')

    min_bin = int(stats.get('bins_min_bin_size', 3))
    total_bins = int(stats.get('bins_total_bins', 0))
    kept_bins = int(stats.get('bins_kept_bins', 0))
    small_bins = int(stats.get('bins_small_bins', 0))
    reads_kept = int(stats.get('bins_reads_in_kept_bins', 0))

    sample_label = sample.replace('/', ' / ')
    fig.suptitle(f'{sample_label} ({method_label}): UMI Bin Analysis',
                 fontsize=16, fontweight='bold', y=0.99 if has_variants else 0.98)

    # ── Parameter header ─────────────────────────────────────────────────────
    if has_variants:
        editing_set = set(editing_patterns)
        pattern_counts = defaultdict(int)
        total_nc_hdr = 0
        for _, convs, _ in variant_records:
            for conv, count in convs.items():
                if conv in editing_set:
                    pattern_counts[conv] += count
                else:
                    total_nc_hdr += count
        total_ec_hdr = sum(pattern_counts.values())

        pattern_str = ', '.join(f'{p[0]}\u2192{p[1]}' for p in editing_patterns)
        ec_detail = ', '.join(f'{p[0]}\u2192{p[1]}: {pattern_counts.get(p, 0)}'
                              for p in editing_patterns)
        header = (f'Pattern: {pattern_str}  \u2502  Reads: {len(variant_records)}  \u2502  '
                  f'Editing: {total_ec_hdr} ({ec_detail})  \u2502  Noise: {total_nc_hdr}')
        fig.text(0.5, 0.975, header, ha='center', va='top', fontsize=10,
                 fontfamily='monospace',
                 bbox=dict(boxstyle='round,pad=0.5', facecolor='#ECF0F1',
                           edgecolor='#BDC3C7', alpha=0.95))

    # ── GridSpec ─────────────────────────────────────────────────────────────
    if has_variants:
        gs = gridspec.GridSpec(nrows, 1, figure=fig, height_ratios=height_ratios,
                               hspace=0.35, left=0.10, right=0.92, top=0.95, bottom=0.03)
    elif has_quality:
        gs = gridspec.GridSpec(nrows, 1, figure=fig, height_ratios=height_ratios,
                               hspace=0.40, left=0.10, right=0.92, top=0.93, bottom=0.05)
    else:
        gs = gridspec.GridSpec(1, 1, figure=fig,
                               left=0.10, right=0.92, top=0.88, bottom=0.12)

    panel = 0

    # ── Panel: Bin size histogram ────────────────────────────────────────────

    ax1 = fig.add_subplot(gs[panel])
    panel += 1

    sizes = sorted(cluster_dist.keys())
    max_size = max(sizes)
    x_range = range(1, max_size + 1)

    survived = []
    filtered = []
    for s in x_range:
        count = cluster_dist.get(s, 0)
        if s >= min_bin:
            survived.append(count)
            filtered.append(0)
        else:
            survived.append(0)
            filtered.append(count)

    ax1.bar(list(x_range), survived, color='#55A868', edgecolor='black', linewidth=0.3,
            label=f'Survived ({kept_bins:,})', alpha=0.85)
    ax1.bar(list(x_range), filtered, color='#C44E52', edgecolor='black', linewidth=0.3,
            label=f'Filtered ({small_bins:,})', alpha=0.85)
    ax1.axvline(x=min_bin - 0.5, color='navy', linestyle='--', linewidth=1.5,
                label=f'min_bin = {min_bin}')

    for s in x_range:
        count = cluster_dist.get(s, 0)
        if count > 0:
            ax1.text(s, count, str(count), ha='center', va='bottom',
                     fontsize=7, color='grey')

    ax1.set_yscale('log')
    ax1.set_xlabel('Bin size (reads per UMI)', fontsize=12)
    ax1.set_ylabel('Number of bins (log)', fontsize=12)
    ax1.set_title('Bin Size Distribution (Step 04: UMI clustering)', fontsize=14, fontweight='bold')
    ax1.legend(fontsize=10, loc='upper right')

    ann = (f"Total bins: {total_bins:,}\n"
           f"Below n<{min_bin}: {small_bins:,} ({small_bins/total_bins*100:.0f}%)\n"
           f"Kept: {kept_bins:,}\n"
           f"Reads in kept bins: {reads_kept:,}")
    ax1.text(0.98, 0.55, ann, transform=ax1.transAxes, fontsize=9,
             verticalalignment='top', horizontalalignment='right',
             bbox=dict(boxstyle='round,pad=0.5', facecolor='lightyellow', alpha=0.9))

    if not has_quality:
        fig.savefig(outpath, dpi=150, bbox_inches='tight', facecolor='white')
        plt.close()
        return

    # Compute aggregate quality metrics (needed for error-free + threshold)
    qbs = compute_quality_by_binsize(quality_records)

    if has_variants:
        conv_data = compute_conversion_by_binsize(variant_records, editing_patterns)
        q_sizes = sorted(s for s in conv_data if s >= min_bin)

        # ── Panel: Editing rate by conversion ────────────────────────────
        ax_edit = fig.add_subplot(gs[panel])
        panel += 1

        all_edit_convs = sorted({c for s in q_sizes for c in conv_data[s]['editing']})
        bottom = np.zeros(len(q_sizes))
        for conv in all_edit_convs:
            vals = np.array([conv_data[s]['editing'].get(conv, 0) for s in q_sizes])
            ax_edit.bar(q_sizes, vals, bottom=bottom,
                        color=CONVERSION_COLORS.get(conv, '#333333'),
                        edgecolor='black', linewidth=0.3,
                        label=f'{conv[0]}\u2192{conv[1]}')
            bottom += vals
        for i, s in enumerate(q_sizes):
            if bottom[i] > 0:
                ax_edit.text(s, bottom[i], str(conv_data[s]['reads']),
                             ha='center', va='bottom', fontsize=7, color='grey')
        ax_edit.set_xlabel('Bin size', fontsize=12)
        ax_edit.set_ylabel('Editing rate (per 1,000 bp)', fontsize=12)
        ax_edit.set_title('Editing Rate by Bin Size (Step 10: final reads)',
                          fontsize=14, fontweight='bold')
        ax_edit.set_xticks(q_sizes)
        if all_edit_convs:
            ax_edit.legend(fontsize=9, loc='upper right', title='Editing')

        # ── Panel: Noise rate by conversion ──────────────────────────────
        ax_noise = fig.add_subplot(gs[panel])
        panel += 1

        all_noise_convs = sorted({c for s in q_sizes for c in conv_data[s]['noise']})
        bottom = np.zeros(len(q_sizes))
        for conv in all_noise_convs:
            vals = np.array([conv_data[s]['noise'].get(conv, 0) for s in q_sizes])
            ax_noise.bar(q_sizes, vals, bottom=bottom,
                         color=CONVERSION_COLORS.get(conv, '#333333'),
                         edgecolor='black', linewidth=0.3,
                         label=f'{conv[0]}\u2192{conv[1]}')
            bottom += vals
        for i, s in enumerate(q_sizes):
            if bottom[i] > 0:
                ax_noise.text(s, bottom[i], str(conv_data[s]['reads']),
                              ha='center', va='bottom', fontsize=7, color='grey')
        ax_noise.set_xlabel('Bin size', fontsize=12)
        ax_noise.set_ylabel('Noise rate (per 1,000 bp)', fontsize=12)
        ax_noise.set_title('Noise Rate by Bin Size (Step 10: final reads)',
                           fontsize=14, fontweight='bold')
        ax_noise.set_xticks(q_sizes)
        if all_noise_convs:
            ax_noise.legend(fontsize=9, loc='upper right', title='Noise')

    else:
        # Fallback: aggregate noise panel (no VR data)
        q_sizes = sorted(s for s in qbs if s >= min_bin)
        ax2 = fig.add_subplot(gs[panel])
        panel += 1
        noise_vals = [qbs[s]['noise_per_1k'] for s in q_sizes]
        colors_noise = ['#DD8452' if s >= min_bin else '#AAAAAA' for s in q_sizes]
        ax2.bar(q_sizes, noise_vals, color=colors_noise, edgecolor='black', linewidth=0.3)
        for s, nv in zip(q_sizes, noise_vals, strict=True):
            ax2.text(s, nv, str(qbs[s]['reads']), ha='center', va='bottom',
                     fontsize=7, color='grey')
        ax2.set_xlabel('Bin size', fontsize=12)
        ax2.set_ylabel('Noise rate (per 1,000 bp)', fontsize=12)
        ax2.set_title('Noise Rate by Bin Size (Step 10: final reads)',
                      fontsize=14, fontweight='bold')
        ax2.set_xticks(q_sizes)

    # ── Panel: Error-free rate ───────────────────────────────────────────────

    q_sizes_ef = sorted(s for s in qbs if s >= min_bin)
    ax3 = fig.add_subplot(gs[panel])
    panel += 1
    ef_vals = [qbs[s]['error_free_pct'] for s in q_sizes_ef]
    colors_ef = ['#4C72B0' if s >= min_bin else '#AAAAAA' for s in q_sizes_ef]
    ax3.bar(q_sizes_ef, ef_vals, color=colors_ef, edgecolor='black', linewidth=0.3)
    for s, ev in zip(q_sizes_ef, ef_vals, strict=True):
        ax3.text(s, ev, str(qbs[s]['reads']), ha='center', va='bottom',
                 fontsize=7, color='grey')
    ax3.set_xlabel('Bin size', fontsize=12)
    ax3.set_ylabel('Error-free reads (%)', fontsize=12)
    ax3.set_title('Error-Free Rate (NC=0) by Bin Size (Step 10: final reads)',
                  fontsize=14, fontweight='bold')
    ax3.set_xticks(q_sizes_ef)
    ax3.set_ylim(0, 105)
    ax3.axhline(y=90, color='green', linestyle=':', alpha=0.4, linewidth=1)

    # ── Panel: Threshold table ───────────────────────────────────────────────

    thresh_rows = compute_threshold_table(quality_records, min_bin, cluster_dist)
    if thresh_rows:
        ax_tbl = fig.add_subplot(gs[panel])
        panel += 1
        ax_tbl.axis('off')
        ax_tbl.set_title(f'Quality at Each Threshold (green = current setting n>={min_bin})',
                         fontsize=13, fontweight='bold')

        has_bins = 'bins' in thresh_rows[0]
        cell_text = []
        cell_colors = []
        for r in thresh_rows:
            is_current = r['threshold'] == f'n >= {min_bin}'
            row = [r['threshold']]
            if has_bins:
                row.append(f"{r['bins']:,}")
            row.extend([f"{r['reads']:,}",
                        f"{r['error_free_pct']:.1f}%",
                        f"{r['noise_per_1k']:.3f}"])
            if has_bins:
                row.append(f"{r['survival_pct']:.0f}%")
            cell_text.append(row)
            bg = '#d5f5e3' if is_current else '#ffffff'
            cell_colors.append([bg] * len(row))

        col_labels = ['Threshold']
        col_widths = [0.15]
        if has_bins:
            col_labels.append('04_umi bins')
            col_widths.append(0.13)
        col_labels.extend(['10_csv reads', 'Error-free', 'Noise (/1kbp)'])
        col_widths.extend([0.13, 0.13, 0.17])
        if has_bins:
            col_labels.append('Survival')
            col_widths.append(0.13)

        tbl = ax_tbl.table(
            cellText=cell_text,
            colLabels=col_labels,
            cellColours=cell_colors,
            cellLoc='center', loc='center',
            colWidths=col_widths,
        )
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(10)
        tbl.scale(1.0, 1.8)
        for j in range(len(col_labels)):
            cell = tbl[0, j]
            cell.set_facecolor('#2C3E50')
            cell.set_text_props(color='white', fontweight='bold')

        if has_bins:
            lost_sizes = []
            for r in thresh_rows:
                lost = r['bins'] - r['reads']
                if lost > 0 and r['threshold'] == f'n >= {min_bin}':
                    for sz in sorted(cluster_dist):
                        if sz >= min_bin:
                            bins_at_sz = cluster_dist.get(sz, 0)
                            from collections import Counter
                            reads_at_sz = Counter(bs for bs, _, _, _ in quality_records)
                            surviving = reads_at_sz.get(sz, 0)
                            if bins_at_sz > 0 and surviving == 0:
                                lost_sizes.append(sz)
            if lost_sizes:
                sizes_str = ', '.join(str(s) for s in lost_sizes)
                ax_tbl.text(0.5, -0.05,
                            f'Bins with size {sizes_str} produced 0 reads at Step 10'
                            f' (consensus requires multiple reads for error correction).',
                            transform=ax_tbl.transAxes, fontsize=9, color='#666666',
                            ha='center', va='top', style='italic')

    # ── Panel: Noise pattern breakdown table ─────────────────────────────────
    if has_variants:
        import matplotlib.colors as mcolors
        ax_ntbl = fig.add_subplot(gs[panel])
        panel += 1
        ax_ntbl.axis('off')
        ax_ntbl.set_title('Noise Pattern Breakdown (aggregate)',
                          fontsize=13, fontweight='bold')

        total_noise_counts = defaultdict(int)
        total_ml_all = 0
        editing_set_tbl = set(editing_patterns)
        for _, convs, ml in variant_records:
            total_ml_all += ml
            for conv, count in convs.items():
                if conv not in editing_set_tbl:
                    total_noise_counts[conv] += count

        sorted_noise = sorted(total_noise_counts.items(), key=lambda x: -x[1])
        total_nc_all = sum(v for v in total_noise_counts.values())

        if sorted_noise:
            cell_text = []
            cell_colors = []
            for conv, count in sorted_noise:
                rate = count / total_ml_all * 1000 if total_ml_all > 0 else 0
                pct = count / total_nc_all * 100 if total_nc_all > 0 else 0
                cell_text.append([f'{conv[0]}\u2192{conv[1]}', str(count),
                                  f'{rate:.4f}', f'{pct:.1f}%'])
                rgb = mcolors.to_rgb(CONVERSION_COLORS.get(conv, '#333333'))
                tint = tuple(0.82 + 0.18 * c for c in rgb)
                cell_colors.append([tint] * 4)

            ntbl = ax_ntbl.table(
                cellText=cell_text,
                colLabels=['Conversion', 'Count', 'Rate (/1kbp)', '% of noise'],
                cellColours=cell_colors,
                cellLoc='center', loc='center',
                colWidths=[0.15, 0.12, 0.15, 0.12],
            )
            ntbl.auto_set_font_size(False)
            ntbl.set_fontsize(10)
            ntbl.scale(1.0, 1.5)
            for j in range(4):
                cell = ntbl[0, j]
                cell.set_facecolor('#2C3E50')
                cell.set_text_props(color='white', fontweight='bold')

    fig.savefig(outpath, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()


def plot_compare(run_dir1, run_dir2, sample, qrecs1, qrecs2, outpath,
                 label1="longread-umi", label2="UMIC-seq"):
    """Generate a side-by-side comparison plot for two methods."""
    plt, gridspec, np = require_matplotlib()

    stats1 = load_cluster_stats(run_dir1, sample)
    stats2 = load_cluster_stats(run_dir2, sample)
    dist1 = load_cluster_size_dist(run_dir1, sample)
    dist2 = load_cluster_size_dist(run_dir2, sample)

    if not dist1 and not dist2:
        print(f"  WARNING: No data for {sample} in either run", file=sys.stderr)
        return

    has_quality = (qrecs1 is not None and len(qrecs1) > 0 and
                   qrecs2 is not None and len(qrecs2) > 0)
    nrows = 4 if has_quality else 1
    fig_h = 24 if has_quality else 6

    fig = plt.figure(figsize=(16, fig_h))
    fig.patch.set_facecolor('white')

    sample_label = sample.replace('/', ' / ')
    fig.suptitle(f'{sample_label}: UMI Bin Analysis — {label1} vs {label2}',
                 fontsize=16, fontweight='bold', y=0.98)

    gs = gridspec.GridSpec(nrows, 2, figure=fig,
                           height_ratios=[3, 3, 3, 2] if has_quality else [1],
                           hspace=0.40, wspace=0.25,
                           left=0.07, right=0.95, top=0.93,
                           bottom=0.05 if has_quality else 0.12)

    for col, (_run_dir, stats, dist, label, qrecs) in enumerate([
        (run_dir1, stats1, dist1, label1, qrecs1),
        (run_dir2, stats2, dist2, label2, qrecs2),
    ]):
        if not dist:
            continue

        min_bin = int(stats.get('bins_min_bin_size', 3))
        total_bins = int(stats.get('bins_total_bins', 0))
        kept_bins = int(stats.get('bins_kept_bins', 0))
        small_bins = int(stats.get('bins_small_bins', 0))
        reads_kept = int(stats.get('bins_reads_in_kept_bins', 0))

        sizes = sorted(dist.keys())
        max_size = max(sizes)
        x_range = range(1, max_size + 1)

        survived = []
        filtered = []
        for s in x_range:
            count = dist.get(s, 0)
            if s >= min_bin:
                survived.append(count)
                filtered.append(0)
            else:
                survived.append(0)
                filtered.append(count)

        # ── Histogram ────────────────────────────────────────────────────

        ax = fig.add_subplot(gs[0, col])
        ax.bar(list(x_range), survived, color='#55A868', edgecolor='black',
               linewidth=0.3, label=f'Survived ({kept_bins:,})', alpha=0.85)
        ax.bar(list(x_range), filtered, color='#C44E52', edgecolor='black',
               linewidth=0.3, label=f'Filtered ({small_bins:,})', alpha=0.85)
        ax.axvline(x=min_bin - 0.5, color='navy', linestyle='--', linewidth=1.5,
                   label=f'min_bin = {min_bin}')
        ax.set_yscale('log')
        ax.set_xlabel('Bin size (reads per UMI)', fontsize=11)
        ax.set_ylabel('Number of bins (log)', fontsize=11)
        # Grey count labels above each bar
        for s in x_range:
            count = dist.get(s, 0)
            if count > 0:
                ax.text(s, count, str(count), ha='center', va='bottom',
                        fontsize=6, color='grey')
        ax.set_title(f'{label} — Bin Size Distribution (Step 04)', fontsize=13, fontweight='bold')
        ax.legend(fontsize=9, loc='upper right')

        ann = (f"Total bins: {total_bins:,}\n"
               f"Below n<{min_bin}: {small_bins:,} ({small_bins/total_bins*100:.0f}%)\n"
               f"Kept: {kept_bins:,}\n"
               f"Reads in kept: {reads_kept:,}")
        ax.text(0.98, 0.50, ann, transform=ax.transAxes, fontsize=8,
                verticalalignment='top', horizontalalignment='right',
                bbox=dict(boxstyle='round,pad=0.4', facecolor='lightyellow', alpha=0.9))

        if not has_quality or qrecs is None:
            continue

        qbs = compute_quality_by_binsize(qrecs)
        q_sizes = sorted(s for s in qbs if s >= min_bin)
        if not q_sizes:
            continue

        # ── Noise rate ───────────────────────────────────────────────────

        ax2 = fig.add_subplot(gs[1, col])
        noise_vals = [qbs[s]['noise_per_1k'] for s in q_sizes]
        ax2.bar(q_sizes, noise_vals, color='#DD8452', edgecolor='black', linewidth=0.3)
        for s, nv in zip(q_sizes, noise_vals, strict=True):
            ax2.text(s, nv, str(qbs[s]['reads']), ha='center', va='bottom',
                     fontsize=6, color='grey')
        ax2.set_xlabel('Bin size', fontsize=11)
        ax2.set_ylabel('Noise rate (per 1,000 bp)', fontsize=11)
        ax2.set_title(f'{label} — Noise Rate (Step 10)', fontsize=13, fontweight='bold')
        ax2.set_xticks(q_sizes)

        # ── Error-free rate ──────────────────────────────────────────────

        ax3 = fig.add_subplot(gs[2, col])
        ef_vals = [qbs[s]['error_free_pct'] for s in q_sizes]
        ax3.bar(q_sizes, ef_vals, color='#4C72B0', edgecolor='black', linewidth=0.3)
        for s, ev in zip(q_sizes, ef_vals, strict=True):
            ax3.text(s, ev, str(qbs[s]['reads']), ha='center', va='bottom',
                     fontsize=6, color='grey')
        ax3.set_xlabel('Bin size', fontsize=11)
        ax3.set_ylabel('Error-free reads (%)', fontsize=11)
        ax3.set_title(f'{label} — Error-Free Rate (Step 10)',
                      fontsize=13, fontweight='bold')
        ax3.set_xticks(q_sizes)
        ax3.set_ylim(0, 105)
        ax3.axhline(y=90, color='green', linestyle=':', alpha=0.4, linewidth=1)

    # ── Row 4: Threshold comparison table ────────────────────────────────

    if has_quality and qrecs1 and qrecs2:
        min_bin1 = int(stats1.get('bins_min_bin_size', 3))
        min_bin2 = int(stats2.get('bins_min_bin_size', 3))
        t1 = compute_threshold_table(qrecs1, min_bin1, dist1)
        t2 = compute_threshold_table(qrecs2, min_bin2, dist2)

        ax_tbl = fig.add_subplot(gs[3, :])
        ax_tbl.axis('off')
        ax_tbl.set_title(f'Quality at Each Threshold (green = current setting n>={min_bin1})',
                         fontsize=13, fontweight='bold')

        has_bins = 'bins' in t1[0] if t1 else False
        cell_text = []
        cell_colors = []
        # the two runs may have threshold tables of different length
        for r1, r2 in zip(t1, t2, strict=False):
            is_current = r1['threshold'] == f'n >= {min_bin1}'
            bg = '#d5f5e3' if is_current else '#ffffff'
            row1 = [r1['threshold'], label1]
            row2 = ['', label2]
            if has_bins:
                row1.append(f"{r1['bins']:,}")
                row2.append(f"{r2.get('bins', 0):,}")
            row1.extend([f"{r1['reads']:,}",
                         f"{r1['error_free_pct']:.1f}%", f"{r1['noise_per_1k']:.3f}"])
            row2.extend([f"{r2['reads']:,}",
                         f"{r2['error_free_pct']:.1f}%", f"{r2['noise_per_1k']:.3f}"])
            if has_bins:
                row1.append(f"{r1['survival_pct']:.0f}%")
                row2.append(f"{r2.get('survival_pct', 0):.0f}%")
            cell_text.append(row1)
            cell_colors.append([bg] * len(row1))
            cell_text.append(row2)
            cell_colors.append([bg] * len(row2))

        col_labels = ['Threshold', 'Method']
        col_widths = [0.12, 0.14]
        if has_bins:
            col_labels.append('04_umi bins')
            col_widths.append(0.10)
        col_labels.extend(['10_csv reads', 'Error-free', 'Noise (/1kbp)'])
        col_widths.extend([0.10, 0.10, 0.14])
        if has_bins:
            col_labels.append('Survival')
            col_widths.append(0.10)

        tbl = ax_tbl.table(
            cellText=cell_text,
            colLabels=col_labels,
            cellColours=cell_colors,
            cellLoc='center', loc='center',
            colWidths=col_widths,
        )
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(9)
        tbl.scale(1.0, 1.6)
        for j in range(len(col_labels)):
            cell = tbl[0, j]
            cell.set_facecolor('#2C3E50')
            cell.set_text_props(color='white', fontweight='bold')

    fig.savefig(outpath, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()


def main():
    parser = argparse.ArgumentParser(
        description='Generate UMI bin analysis plots from L3Rseq step 04 output.')
    parser.add_argument('run_dir', help='L3Rseq output directory (e.g., runs/E230426_barcode48)')
    parser.add_argument('--sample',
                        help='Specific sample to plot (e.g., barcode48/barcode48_RPI_3). '
                        'If omitted, plots all samples found.')
    parser.add_argument('--compare', metavar='RUN_DIR2',
                        help='Second run directory for side-by-side comparison')
    parser.add_argument('--label1', default='longread-umi',
                        help='Label for first run (default: longread-umi)')
    parser.add_argument('--label2', default='UMIC-seq',
                        help='Label for second run (default: UMIC-seq)')
    parser.add_argument('--quality', action='store_true',
                        help='Include noise/error-free plots (requires step 10 CSV)')
    parser.add_argument('--pattern', default='CT',
                        help='Editing pattern(s) to highlight, comma-separated (default: CT). '
                             'E.g., CT or CT,AG')
    parser.add_argument('--outdir', help='Output directory for PNGs (default: {run_dir}/figures/)')
    args = parser.parse_args()

    if args.sample:
        samples = [args.sample]
    else:
        samples = find_samples(args.run_dir)
        if not samples:
            print(f"ERROR: No samples found in {args.run_dir}/04_umi/", file=sys.stderr)
            sys.exit(1)
        print(f"Found {len(samples)} sample(s): {', '.join(samples)}")

    editing_patterns = [p.strip().upper() for p in args.pattern.split(',')]

    for sample in samples:
        print(f"  Plotting {sample} ...")

        if args.outdir:
            out_base = args.outdir
        else:
            out_base = str(Path(args.run_dir) / "figures")
        os.makedirs(out_base, exist_ok=True)

        safe_name = sample.replace('/', '_')

        if args.compare:
            qrecs1 = load_csv_quality(args.run_dir, sample) if args.quality else None
            qrecs2 = load_csv_quality(args.compare, sample) if args.quality else None
            outpath = os.path.join(out_base, f"bin_analysis_{safe_name}_compare.png")
            plot_compare(args.run_dir, args.compare, sample, qrecs1, qrecs2,
                        outpath, args.label1, args.label2)
        else:
            qrecs = load_csv_quality(args.run_dir, sample) if args.quality else None
            vrecs = load_csv_variants(args.run_dir, sample) if args.quality else None
            outpath = os.path.join(out_base, f"bin_analysis_{safe_name}.png")
            plot_single(args.run_dir, sample, qrecs, outpath, args.label1,
                        variant_records=vrecs, editing_patterns=editing_patterns)

        print(f"    Saved: {outpath}")


if __name__ == '__main__':
    main()
