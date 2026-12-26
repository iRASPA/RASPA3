#!/usr/bin/env python3
"""Regenerate the three Mg-MOF-74 result plots from the CSV files here.

Run with ``python3 make_plots.py`` from this directory. Requires matplotlib.
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
MG_SITES_PER_KG = 2.0 / 0.242708  # Mg2(dobdc), 242.708 g/mol per formula unit


def read_csv(name):
    with (HERE / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def plot_isotherm(rows):
    pressure = [float(row["pressure_Pa"]) for row in rows]
    herm_rows = [row for row in rows if row["herm_excess_loading_mol_kg"]]

    fig, ax = plt.subplots(figsize=(7.4, 5.0), constrained_layout=True)
    for model, label, marker in (("off", "Polarization off", "o"),
                                 ("direct", "Direct polarization", "^"),
                                 ("mutual", "Mutual polarization", "s")):
        ax.errorbar(pressure,
                    [float(row[f"{model}_excess_loading_mol_kg"]) for row in rows],
                    yerr=[float(row[f"{model}_excess_loading_error_mol_kg"])
                          for row in rows],
                    marker=marker, ms=4, lw=1.5, capsize=2, label=label)
    ax.scatter([float(row["pressure_Pa"]) for row in herm_rows],
               [float(row["herm_excess_loading_mol_kg"]) for row in herm_rows],
               marker="x", s=30, linewidths=1.2, color="black",
               label="Herm experiment")
    ax.set_xscale("log")
    ax.set_xlabel(r"Pressure, $p$ / Pa")
    ax.set_ylabel("Excess CO₂ loading / mol kg⁻¹ framework")
    ax.set_title("313 K excess isotherm by polarization model")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(frameon=False)
    fig.savefig(HERE / "isotherm.png", dpi=200)
    plt.close(fig)


def plot_enthalpy(rows):
    loading = [float(row["absolute_loading_mol_kg"]) / MG_SITES_PER_KG
               for row in rows]
    loading_error = [float(row["absolute_loading_error_mol_kg"])
                     / MG_SITES_PER_KG for row in rows]
    enthalpy = [float(row["enthalpy_adsorption_kJ_mol"]) for row in rows]
    enthalpy_error = [float(row["enthalpy_error_kJ_mol"]) for row in rows]
    experiments = read_csv("experimental-qst-reference.csv")

    fig, ax = plt.subplots(figsize=(7.4, 5.0), constrained_layout=True)
    ax.errorbar(loading, enthalpy, xerr=loading_error, yerr=enthalpy_error,
                marker="o", ms=4, lw=1.5, capsize=2,
                label="Mutual polarization")
    for source, marker in (("Queen et al. (2014)", "s"),
                           ("Yu et al. (2013)", "^")):
        points = [row for row in experiments if row["source"] == source]
        ax.plot([float(row["loading_CO2_per_Mg"]) for row in points],
                [float(row["Qst_kJ_mol"]) for row in points],
                linestyle="--", marker=marker, ms=3, lw=1.0, label=source)
    ax.set_xlabel("CO₂ loading / molecules per Mg")
    ax.set_ylabel("Heat of adsorption, Qst = −ΔHads / kJ mol⁻¹")
    ax.set_title("CO₂ adsorption heat: model and experimental references")
    ax.set_ylim(0, 45)
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=False)
    fig.savefig(HERE / "enthalpy-adsorption.png", dpi=200)
    plt.close(fig)


def plot_dft(rows):
    distance = [float(row["distance_A"]) for row in rows]
    dft = [float(row["dft_kJ_mol"]) for row in rows]
    model = [float(row["model_kJ_mol"]) for row in rows]

    fig, ax = plt.subplots(figsize=(7.4, 5.0), constrained_layout=True)
    ax.plot(distance, dft, "o-", ms=4, lw=1.5, label="DFT reference")
    ax.plot(distance, model, "s--", ms=4, lw=1.5, label="RASPA3 model")
    ax.set_xlabel(r"Mg-O distance, $d$ /Å")
    ax.set_ylabel("Interaction energy / kJ mol⁻¹")
    ax.set_title("CO₂ interaction with Mg-MOF-74: DFT comparison")
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=False)
    fig.savefig(HERE / "dft-comparison.png", dpi=200)
    plt.close(fig)


def main():
    plt.rcParams.update({"font.size": 11, "axes.labelsize": 12,
                         "legend.fontsize": 10})
    plot_isotherm(read_csv("model-results-313K.csv"))
    plot_enthalpy(read_csv("model-results-313K.csv"))
    plot_dft(read_csv("dft-comparison-data.csv"))
    print("Wrote isotherm.png, enthalpy-adsorption.png, and dft-comparison.png")


if __name__ == "__main__":
    main()
