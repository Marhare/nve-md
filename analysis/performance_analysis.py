"""
performance_analysis.py
-----------------------
Summarize OpenMP/SIMD Lennard-Jones kernel scaling, production integration
throughput, and Python (Numba/FFT) trajectory analysis timings from
data/benchmark_results.json and data/rendimiento.dat, generating
figures/fig1_performance.png.
"""

import argparse
import json
import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_DATA_DIR = os.path.join(REPO_ROOT, "data")
DEFAULT_FIG_DIR = os.path.join(REPO_ROOT, "figures")


def generate_summary_and_figure(data_dir, out_dir, bench_json):
    os.makedirs(out_dir, exist_ok=True)
    with open(bench_json, "r", encoding="utf-8") as f:
        bench = json.load(f)

    rend = np.loadtxt(os.path.join(data_dir, "rendimiento.dat"), ndmin=2)
    steps_rend, sps_rend, t_tot_rend = rend[:, 0], rend[:, 2], rend[:, 3]

    lj = bench["lj"]
    tr = bench["trajectories"]
    o = lj["original"]
    threads = [1, 2, 4, 6, 8]

    lines = []
    lines.append("=" * 78)
    lines.append("PERFORMANCE BENCHMARK & NUMERICAL EQUIVALENCE")
    lines.append("=" * 78)
    lines.append(f"Compiler: {lj['compiler']}")
    lines.append(f"Flags:    {lj['flags']}")
    lines.append(
        f"Equivalence (max over threads): |dE_pot|<={lj['equivalence']['d_epot']:.2e}, "
        f"|dD1|<={lj['equivalence']['d_dfiv']:.2e}, |dD2|<={lj['equivalence']['d_d2fiv']:.2e}, "
        f"max|da|<={lj['equivalence']['max_da']:.2e}"
    )
    lines.append("\n--- LENNARD-JONES KERNEL (50,000 evaluations, 3 repeats, N=500) ---")
    lines.append(f"{'Version / Threads':<22} {'Time (s)':>16} {'eval/s':>10} {'vs orig':>10} {'vs 1t opt':>10}")
    lines.append(f"{'Original (1 thread)':<22} {o['mean_s']:7.2f} +/- {o['std_s']:4.2f} {o['evals_per_s']:10.0f} {'1.00x':>10} {'--':>10}")
    for th in threads:
        it = lj["optimized"][str(th)]
        label = f"Optimized ({th} thread{'s' if th > 1 else ''})"
        lines.append(
            f"{label:<22} {it['mean_s']:7.2f} +/- {it['std_s']:4.2f} {it['evals_per_s']:10.0f} "
            f"{it['speedup_vs_orig']:9.2f}x {it['speedup_vs_opt_1t']:9.2f}x"
        )
    lines.append(f"\nProduction run: {int(steps_rend[-1]):,} steps in {t_tot_rend[-1]:.2f} s ({t_tot_rend[-1]/60:.2f} min)")
    lines.append(f"Mean throughput: {np.mean(sps_rend):.0f} steps/s | Median: {np.median(sps_rend):.0f} steps/s")
    lines.append(
        f"Python trajectory analysis (M={tr['M_full']}): RDF Numba 1t={tr['rdf_1thread_s']:.2f} s vs "
        f"8t={tr['rdf_8threads_s']:.2f} s ({tr['rdf_speedup_8vs1']:.2f}x); "
        f"MSD FFT={tr['msd_fft_full_s']:.2f} s; VACF FFT={tr['vacf_fft_full_s']:.2f} s"
    )
    print("\n".join(lines))

    plt.rcParams.update({
        "font.size": 10.5, "axes.titlesize": 11.5, "axes.labelsize": 10.5,
        "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "legend.fontsize": 8.8,
        "figure.dpi": 200, "savefig.dpi": 200, "axes.grid": True,
        "grid.alpha": 0.25, "grid.linestyle": "--",
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    sps_opt = [lj["optimized"][str(th)]["evals_per_s"] for th in threads]
    sps_err = [
        lj["optimized"][str(th)]["evals_per_s"]
        * (lj["optimized"][str(th)]["std_s"] / lj["optimized"][str(th)]["mean_s"])
        for th in threads
    ]
    speedups = [lj["optimized"][str(th)]["speedup_vs_orig"] for th in threads]
    sps_orig = o["evals_per_s"]

    ax1.axhline(
        sps_orig, color="#555555", linestyle="--", linewidth=1.3,
        label=f"Original serial ({sps_orig:,.0f} eval/s)",
    )
    ax1.errorbar(
        threads, sps_opt, yerr=sps_err, marker="o", capsize=4,
        linewidth=1.8, color="#1f77b4", label="OpenMP + SIMD kernel",
    )
    for th, y, sp in zip(threads, sps_opt, speedups):
        dy = -14 if th == 1 else 8
        ax1.annotate(
            f"{sp:.2f}x", (th, y), textcoords="offset points",
            xytext=(0, dy), ha="center", fontsize=8.5, color="#1f77b4",
        )
    ax1.set_xticks(threads)
    ax1.set_xlabel("OpenMP threads")
    ax1.set_ylabel("Force evaluations per second (eval/s)")
    ax1.set_title("(a) Lennard-Jones kernel scaling ($N=500$)")
    ax1.set_ylim(0, max(sps_opt) * 1.18)
    ax1.legend(loc="lower right")

    ax2.plot(
        steps_rend / 1e6, sps_rend / 1e3, color="#2ca02c", linewidth=1.0, alpha=0.85,
        label="Instantaneous rate (every $10^4$ steps)",
    )
    mean_sps = float(np.mean(sps_rend))
    ax2.axhline(
        mean_sps / 1e3, color="#d62728", linestyle="--", linewidth=1.4,
        label=f"Mean: {mean_sps:,.0f} steps/s ({t_tot_rend[-1]:.1f} s total)",
    )
    ax2.set_xlabel(r"Production step ($\times 10^6$)")
    ax2.set_ylabel(r"Integration rate ($\times 10^3$ steps/s)")
    ax2.set_title(r"(b) Production throughput ($5\times 10^6$ steps, 6 threads)")
    ax2.legend(loc="lower right")

    plt.tight_layout()
    fig_path = os.path.join(out_dir, "fig1_performance.png")
    plt.savefig(fig_path, bbox_inches="tight")
    plt.close()
    print(f"\nSaved figure: {fig_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Performance summary and scaling figure")
    parser.add_argument("--data-dir", default=DEFAULT_DATA_DIR, help="Directory with rendimiento.dat and benchmark_results.json")
    parser.add_argument("--out-dir", default=DEFAULT_FIG_DIR, help="Directory for generated figure")
    parser.add_argument("--benchmark-json", default=None, help="Path to benchmark_results.json")
    args = parser.parse_args()
    bench_json = args.benchmark_json or os.path.join(args.data_dir, "benchmark_results.json")
    generate_summary_and_figure(args.data_dir, args.out_dir, bench_json)
