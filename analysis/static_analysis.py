"""
static_analysis.py
------------------
Microcanonical (NVE) static thermodynamics and statistical error analysis
using the Pearson-Halicioglu-Tiller (PHT) formalism and the Lebowitz-Percus-Verlet
(LPV) cross-check. Compares global estimators with leave-one-out jackknife errors
against 10-block averages and generates fig2_static_blocks.png.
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


def standard_error(x):
    """Standard error of the mean for block samples."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 2:
        return np.nan
    return float(np.std(x, ddof=1) / np.sqrt(n))


def jackknife_error(function, *observables):
    """Leave-one-out jackknife uncertainty for a nonlinear function of block means."""
    obs = [np.asarray(v, dtype=float) for v in observables]
    n = len(obs[0])
    if n < 2:
        return np.nan

    replicas = np.empty(n, dtype=float)
    for i in range(n):
        means = [np.mean(np.delete(v, i)) for v in obs]
        replicas[i] = function(*means)

    mean_j = np.mean(replicas)
    return float(np.sqrt((n - 1.0) / n * np.sum((replicas - mean_j) ** 2)))


def read_parameters(data_dir):
    """Read parametros.dat from data_dir or repository root if present."""
    params = {}
    for candidate in (
        os.path.join(data_dir, "parametros.dat"),
        os.path.join(REPO_ROOT, "parametros.dat"),
    ):
        if os.path.exists(candidate):
            with open(candidate, "r", encoding="utf-8") as f:
                for line in f:
                    if "=" in line:
                        k, v = line.split("=")
                        params[k.strip()] = float(v.strip())
            break
    return params


def compute_thermodynamics(K, K_inv, d1, d1_Kinv, d12_Kinv, d2, N, rho, f_deg):
    """Evaluate microcanonical NVE static observables from global or block averages."""
    V = N / rho
    T = 2.0 * K / f_deg
    P = rho * T - d1

    alpha_f = 1.0 - 2.0 / f_deg
    Cv = 1.0 / (1.0 - alpha_f * K * K_inv)
    cv = Cv / N

    alpha_E = 1.0 / (V * (alpha_f * K * d1_Kinv - d1))
    Gamma = N / Cv + V * (f_deg / 2.0 - 1.0) * (d1 * K_inv - d1_Kinv)

    ks_inv = (
        N * T / V
        - N / (alpha_E * V)
        + V * d2
        - V * (f_deg / 2.0 - 1.0) * (d12_Kinv - d1 * d1_Kinv)
        + P * Gamma
    )
    kappa_S = 1.0 / ks_inv

    sub_kt = T * rho * cv * (Gamma ** 2)
    kt_inv = ks_inv - sub_kt
    kappa_T = 1.0 / kt_inv

    alpha_P = rho * cv * Gamma * kappa_T
    cp = cv * kappa_T * ks_inv

    return {
        "T": T,
        "P": P,
        "Cv": Cv,
        "cv": cv,
        "alpha_E": alpha_E,
        "Gamma": Gamma,
        "ks_inv": ks_inv,
        "kappa_S": kappa_S,
        "sub_kt": sub_kt,
        "kt_inv": kt_inv,
        "kappa_T": kappa_T,
        "alpha_P": alpha_P,
        "cp": cp,
    }


def run_analysis(data_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    params = read_parameters(data_dir)

    N = int(params.get("n", 500))
    rho = params.get("rho", 0.5)
    Etot_obj = params.get("Etot", -585.0)
    dt = params.get("dt", 0.0001)
    nsteps = int(params.get("nsteps", 500000))
    V = N / rho
    L = V ** (1.0 / 3.0)
    f_deg = 3 * (N - 1)

    order = [
        "T", "P", "Cv", "cv", "alpha_E", "Gamma",
        "ks_inv", "kappa_S", "kt_inv", "kappa_T", "alpha_P", "cp",
    ]
    prom_path = os.path.join(data_dir, "promedios.dat")
    summary_path = os.path.join(data_dir, "analysis_summary.json")

    if os.path.exists(prom_path):
        data = np.loadtxt(prom_path, ndmin=2)
        m = len(data)

        cols = {
            "K": data[:, 2],
            "1/K": data[:, 3],
            "E_pot": data[:, 4],
            "E_pot^2": data[:, 5],
            "D1": data[:, 6],
            "D1/K": data[:, 7],
            "E_pot*D1": data[:, 8],
            "D1^2": data[:, 9],
            "D1^2/K": data[:, 10],
            "D2": data[:, 11],
        }

        obs_res = {k: (float(np.mean(v)), standard_error(v)) for k, v in cols.items()}

        K, Ki = cols["K"], cols["1/K"]
        Ep, Ep2 = cols["E_pot"], cols["E_pot^2"]
        d1, d1Ki = cols["D1"], cols["D1/K"]
        Epd1, d12Ki, d2 = cols["E_pot*D1"], cols["D1^2/K"], cols["D2"]

        etot_blk = K + Ep
        etot_mean = float(np.mean(etot_blk))
        etot_se = standard_error(etot_blk)
        etot_std = float(np.std(etot_blk, ddof=1))

        en_eq_path = os.path.join(data_dir, "energias.dat")
        if os.path.exists(en_eq_path):
            en_eq = np.loadtxt(en_eq_path)
            etot_eq = en_eq[:, 1] + en_eq[:, 2]
            eq_last_mean = float(np.mean(etot_eq[-1000:]))
            eq_last_std = float(np.std(etot_eq[-1000:], ddof=1))
        else:
            eq_last_mean, eq_last_std = np.nan, np.nan

        var_Ep = float(np.mean(Ep2) - np.mean(Ep) ** 2)
        cov_Ep_d1 = float(np.mean(Epd1) - np.mean(Ep) * np.mean(d1))

        blk = compute_thermodynamics(K, Ki, d1, d1Ki, d12Ki, d2, N, rho, f_deg)
        glob = compute_thermodynamics(
            np.mean(K), np.mean(Ki), np.mean(d1),
            np.mean(d1Ki), np.mean(d12Ki), np.mean(d2),
            N, rho, f_deg,
        )

        comparison = {}
        for key in order:
            jk_err = jackknife_error(
                lambda k_, ki_, d1_, d1ki_, d12ki_, d2_, _key=key:
                    compute_thermodynamics(k_, ki_, d1_, d1ki_, d12ki_, d2_, N, rho, f_deg)[_key],
                K, Ki, d1, d1Ki, d12Ki, d2,
            )
            comparison[key] = (
                float(glob[key]),
                jk_err,
                float(np.mean(blk[key])),
                standard_error(blk[key]),
            )

        Cv_LPV = (f_deg / 2.0) / (1.0 - (f_deg / 2.0) * var_Ep / (np.mean(K) ** 2))
        cv_LPV = Cv_LPV / N
        Z = glob["P"] / (rho * glob["T"])
        corr_K_Ki = float(np.corrcoef(K, Ki)[0, 1])
        corr_ks_sub = float(np.corrcoef(blk["ks_inv"], blk["sub_kt"])[0, 1])

        alpha_f = 1.0 - 2.0 / f_deg
        denom_cv = 1.0 - alpha_f * np.mean(K) * np.mean(Ki)
        err_KKi_naive = np.sqrt(
            (np.mean(Ki) * standard_error(K)) ** 2
            + (np.mean(K) * standard_error(Ki)) ** 2
        )
        cv_err_naive = float((alpha_f * err_KKi_naive / (denom_cv ** 2)) / N)

        sub_jk_err = jackknife_error(
            lambda k_, ki_, d1_, d1ki_, d12ki_, d2_:
                compute_thermodynamics(k_, ki_, d1_, d1ki_, d12ki_, d2_, N, rho, f_deg)["sub_kt"],
            K, Ki, d1, d1Ki, d12Ki, d2,
        )
        kt_inv_err_naive = float(np.sqrt(comparison["ks_inv"][1] ** 2 + sub_jk_err ** 2))
    elif os.path.exists(summary_path):
        with open(summary_path, "r", encoding="utf-8") as f:
            summary = json.load(f)
        obs = summary["observables_10_blocks"]
        thermo = summary["thermodynamics"]
        checks = summary["checks"]
        blk = {k: np.asarray(v, dtype=float) for k, v in summary["per_block_thermo"].items()}
        m = len(blk["T"])
        glob = {k: float(v["global"]) for k, v in thermo.items()}
        comparison = {
            k: (float(thermo[k]["global"]), float(thermo[k]["jackknife_err"]),
                float(thermo[k]["block_mean"]), float(thermo[k]["block_se"]))
            for k in order
        }
        obs_res = {
            "K": tuple(obs["K"]),
            "1/K": tuple(obs["K_inv"]),
            "E_pot": tuple(obs["Ep"]),
            "E_pot^2": tuple(obs["Ep2"]),
            "D1": tuple(obs["dfiv"]),
            "D1/K": tuple(obs["dfiv_Ecin"]),
            "E_pot*D1": tuple(obs["Epot_dfiv"]),
            "D1^2": tuple(obs["dfiv2"]),
            "D1^2/K": tuple(obs["dfiv2_Ecin"]),
            "D2": tuple(obs["d2fiv"]),
        }
        etot_mean, etot_se = obs["Etot_prod"]
        etot_std = float(obs["Etot_prod_std_blocks"])
        eq_last_mean, eq_last_std = obs["Etot_eq_last_1000"]
        var_Ep = float(checks["var_Ep"])
        cov_Ep_d1 = float(checks["cov_Ep_dfiv"])
        Cv_LPV = float(checks["Cv_LPV"])
        cv_LPV = float(checks["cv_LPV"])
        Z = float(checks["compressibility_factor_Z"])
        corr_K_Ki = float(checks["corr_K_Ki"])
        corr_ks_sub = float(checks["corr_ksinv_sub"])
        cv_err_naive = float(checks["cv_err_naive"])
        sub_jk_err = float(thermo["sub_kt"]["jackknife_err"])
        kt_inv_err_naive = float(checks["kt_inv_err_naive"])
    else:
        raise FileNotFoundError(
            f"Neither promedios.dat nor analysis_summary.json found in {data_dir}"
        )

    lines = []
    lines.append("=" * 78)
    lines.append("MICROCANONICAL (NVE) STATIC THERMODYNAMICS ANALYSIS")
    lines.append("=" * 78)
    lines.append(
        f"Parameters: N={N}, rho={rho}, L={L:.4f}, V={V:.1f}, dt={dt}, "
        f"blocks={m}, nsteps_per_block={nsteps}, E_tot_target={Etot_obj}"
    )
    lines.append(
        f"<E_tot> production = {etot_mean:.6f} +/- {etot_se:.6f} "
        f"(block std = {etot_std:.6e})"
    )
    if np.isfinite(eq_last_mean):
        lines.append(
            f"<E_tot> final 1000 eq. samples = {eq_last_mean:.6f} +/- {eq_last_std:.6f}"
        )

    lines.append("\n--- MICROSCOPIC OBSERVABLES ---")
    for name, (val, err) in obs_res.items():
        lines.append(f"{name:<14} {val:16.8e} +/- {err:14.6e}")
    lines.append(f"Var(E_pot)     {var_Ep:16.8e}")
    lines.append(f"Cov(E_pot,D1)  {cov_Ep_d1:16.8e}")

    lines.append("\n--- GLOBAL +/- JACKKNIFE vs BLOCK MEAN +/- SE ---")
    lines.append(f"{'Quantity':<10} {'Global +/- JK':>24} {'Rel%':>7} {'Block Mean +/- SE':>24} {'Rel%':>7}")
    for key in order:
        g, ge, b, be = comparison[key]
        rg = 100.0 * ge / abs(g)
        rb = 100.0 * be / abs(b)
        lines.append(
            f"{key:<10} {g:11.5f} +/- {ge:9.5f} {rg:6.2f}% "
            f"{b:11.5f} +/- {be:9.5f} {rb:6.2f}%"
        )

    lines.append("\n--- CONSISTENCY CHECKS ---")
    lines.append(f"Compressibility factor Z = P/(rho*T) = {Z:.6f}")
    lines.append(
        f"Cv (PHT) = {glob['Cv']:.4f} (cV = {glob['cv']:.6f}) | "
        f"Cv (LPV) = {Cv_LPV:.4f} (cV = {cv_LPV:.6f})"
    )
    lines.append(
        f"corr(<K>, <1/K>) = {corr_K_Ki:.6f} | "
        f"naive err(cV) = {cv_err_naive:.4f} vs JK = {comparison['cv'][1]:.4f}"
    )
    lines.append(
        f"T*rho*cV*Gamma^2 = {glob['sub_kt']:.4f} +/- {sub_jk_err:.4f} | "
        f"corr(1/kS, T*rho*cV*Gamma^2) = {corr_ks_sub:.4f} | "
        f"naive err(1/kT) = {kt_inv_err_naive:.4f}"
    )
    print("\n".join(lines))

    plt.rcParams.update({
        "font.size": 10.5, "axes.titlesize": 11.5, "axes.labelsize": 10.5,
        "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "legend.fontsize": 8.8,
        "figure.dpi": 200, "savefig.dpi": 200, "axes.grid": True,
        "grid.alpha": 0.25, "grid.linestyle": "--",
    })

    blocks = np.arange(1, m + 1)
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.6))

    ax = axes[0, 0]
    l1, = ax.plot(blocks, blk["T"], marker="o", color="#1f77b4")
    ax.axhline(comparison["T"][0], color="#1f77b4", linestyle="--", alpha=0.7)
    ax.fill_between(
        blocks,
        comparison["T"][0] - comparison["T"][1],
        comparison["T"][0] + comparison["T"][1],
        color="#1f77b4",
        alpha=0.15,
    )
    ax.set_xticks(blocks)
    ax.set_xlabel("Block")
    ax.set_ylabel(r"$T$")
    ax.set_title(r"(a) Kinetic temperature and pressure per block")
    ax_p = ax.twinx()
    l2, = ax_p.plot(blocks, blk["P"], marker="s", color="#d62728", linestyle=":")
    ax_p.set_ylabel(r"$P$", color="#d62728")
    ax_p.tick_params(axis="y", labelcolor="#d62728")
    ax_p.grid(False)
    ax.legend([l1, l2], [r"$T_b$ (left axis)", r"$P_b$ (right axis)"], loc="lower left", fontsize=8.3)

    ax = axes[0, 1]
    ax.plot(blocks, blk["cv"], marker="o", color="#2ca02c", label=r"$c_{V,b}$")
    ax.axhline(
        comparison["cv"][0], color="#2ca02c", linestyle="--", alpha=0.8,
        label=rf"Global: ${comparison['cv'][0]:.4f} \pm {comparison['cv'][1]:.4f}$",
    )
    ax.fill_between(
        blocks,
        comparison["cv"][0] - comparison["cv"][1],
        comparison["cv"][0] + comparison["cv"][1],
        color="#2ca02c",
        alpha=0.15,
    )
    ax.set_xticks(blocks)
    ax.set_xlabel("Block")
    ax.set_ylabel(r"$c_V = C_V/N$")
    ax.set_ylim(1.815, 1.985)
    ax.set_title(r"(b) Isochoric heat capacity per particle")
    ax.legend(loc="lower right", fontsize=8.3)

    ax = axes[1, 0]
    ax.plot(blocks, blk["Gamma"], marker="o", color="#9467bd", label=r"$\Gamma_b$")
    ax.axhline(
        comparison["Gamma"][0], color="#9467bd", linestyle="--", alpha=0.8,
        label=rf"Global: ${comparison['Gamma'][0]:.3f} \pm {comparison['Gamma'][1]:.3f}$",
    )
    ax.fill_between(
        blocks,
        comparison["Gamma"][0] - comparison["Gamma"][1],
        comparison["Gamma"][0] + comparison["Gamma"][1],
        color="#9467bd",
        alpha=0.15,
    )
    ax.set_xticks(blocks)
    ax.set_xlabel("Block")
    ax.set_ylabel(r"$\Gamma$")
    ax.set_title(r"(c) Grüneisen parameter per block")
    ax.legend(loc="lower left")

    ax = axes[1, 1]
    ax.plot(blocks, blk["ks_inv"], marker="o", color="#1f77b4", label=r"$\kappa_{S,b}^{-1}$")
    ax.plot(blocks, blk["sub_kt"], marker="s", color="#ff7f0e", label=r"$T_b \rho c_{V,b} \Gamma_b^2$")
    ax.plot(
        blocks, blk["kt_inv"], marker="^", color="#d62728", linewidth=1.6,
        label=r"$\kappa_{T,b}^{-1} = \kappa_{S,b}^{-1} - T_b \rho c_{V,b} \Gamma_b^2$",
    )
    ax.axhline(0.0, color="black", linestyle="-", linewidth=0.9, alpha=0.6)
    ax.set_xticks(blocks)
    ax.set_xlabel("Block")
    ax.set_ylabel("Bulk modulus (reduced units)")
    ax.set_ylim(-0.6, 5.9)
    ax.set_title(r"(d) Cancellation in $\kappa_T^{-1}$ and zero crossing (block 3)")
    ax.legend(loc="upper center", ncol=3, fontsize=7.6)

    plt.tight_layout()
    fig_path = os.path.join(out_dir, "fig2_static_blocks.png")
    plt.savefig(fig_path, bbox_inches="tight")
    plt.close()
    print(f"\nSaved figure: {fig_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="NVE static thermodynamic analysis")
    parser.add_argument("--data-dir", default=DEFAULT_DATA_DIR, help="Directory with promedios.dat")
    parser.add_argument("--out-dir", default=DEFAULT_FIG_DIR, help="Directory for generated figures")
    args = parser.parse_args()
    run_analysis(args.data_dir, args.out_dir)
