#!/usr/bin/env python3
"""Draw Figure 2 and SI Figures S15–S18 from the calculated CSV files.

Figure 2a uses the Pt electron energy in each panel as its reference.
The two operating profiles in Figure S15 use the electron energy of RHE."""

from __future__ import annotations

import argparse
import tempfile
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import fitz
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]


def make_figures(data_dir: Path, output_dir: Path):
    """Render S15–S18 with energies in eV, potentials in V and currents in mA/cm²."""
    DATA = Path(data_dir)
    OUT = Path(output_dir)
    OUT.mkdir(parents=True, exist_ok=True)
    required = [
        "operating_states.csv",
        "AA_operating_profile.csv",
        "BA_operating_profile.csv",
        "native_band_bending_sweep.csv",
        "common_transfer_rate_sweep.csv",
        "intensity_sweep.csv",
        "AA_thickness_plot_data.csv",
    ]
    missing = [x for x in required if not (DATA / x).is_file()]
    if missing:
        raise FileNotFoundError(f"Missing publication CSV files: {missing}")
    with (
        tempfile.TemporaryDirectory(prefix="caj_panels_") as temporary,
        plt.rc_context(
            {
                "font.size": 13,
                "axes.labelsize": 13,
                "axes.titlesize": 13.5,
                "legend.fontsize": 11.3,
                "pdf.fonttype": 42,
                "ps.fonttype": 42,
            }
        ),
    ):
        PANELS = Path(temporary)

        def chart(title, xlabel, ylabel, figsize=(5.1, 3.9)):
            """Create one panel with dimensions shared across the parameter studies."""
            fig = plt.figure(figsize=figsize)
            ax = fig.add_axes([0.155, 0.18, 0.80, 0.72])
            ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
            ax.grid(alpha=0.15)
            return fig, ax

        def save(fig, name):
            """Store an intermediate vector panel until assembly."""
            path = PANELS / f"{name}.pdf"
            fig.savefig(path)
            plt.close(fig)
            return path

        def assemble(name, files, cols=2):
            """Place the panels on one PDF page and render a PNG preview."""
            docs = [fitz.open(f) for f in files]
            w = max(d[0].rect.width for d in docs)
            h = max(d[0].rect.height for d in docs)
            rows = (len(docs) + cols - 1) // cols
            out = fitz.open()
            page = out.new_page(width=cols * w, height=rows * h)
            for i, d in enumerate(docs):
                x = (i % cols) * w
                y = (i // cols) * h
                page.show_pdf_page(fitz.Rect(x, y, x + w, y + h), d, 0)
            out.save(OUT / f"{name}.pdf", garbage=4, deflate=True)
            pix = page.get_pixmap(matrix=fitz.Matrix(1.7, 1.7))
            pix.save(str(OUT / f"{name}.png"))
            for d in docs:
                d.close()
            out.close()

        summary = pd.read_csv(DATA / "operating_states.csv").set_index("architecture")
        # S15: energy profiles. All energies reference the RHE electron level.
        files = []
        for i, mode in enumerate(["AA", "BA"]):
            f = pd.read_csv(DATA / f"{mode}_operating_profile.csv")
            x = f.x_um
            r = summary.loc[mode]
            EH = r.E_cat_HER_eV
            EO = r.E_cat_OER_eV
            fig, ax = chart(
                f"({chr(97 + i)}) {mode}: finite-current OWS",
                r"Position, $x$ ($\mu$m)",
                r"Electron energy, $E$ (eV)",
                figsize=(5.3, 4.5),
            )
            ax.set_position([0.145, 0.24, 0.81, 0.66])
            for col, label, ls in [
                ("E_CB_eV", r"$E_{\rm CB}$", "-"),
                ("E_VB_eV", r"$E_{\rm VB}$", "-"),
                ("E_Fn_eV", r"$E_{F,n}$", "--"),
                ("E_Fp_eV", r"$E_{F,p}$", "--"),
            ]:
                ax.plot(x, f[col], label=label, ls=ls, lw=1.7)
            ax.plot(
                [-0.075, 0, np.nan, 1, 1.075],
                [EH, EH, np.nan, EO, EO],
                lw=3,
                label=r"$E_{\rm cat}$",
            )
            ax.plot(
                [-0.08, 1.08, np.nan, -0.08, 1.08],
                [0, 0, np.nan, -1.229, -1.229],
                ls=":",
                lw=1.3,
                label=r"$E_{\rm redox}$",
            )
            ax.set(xlim=(-0.09, 1.09), ylim=(-2.70, 1.40), xticks=[0, 0.25, 0.5, 0.75, 1])
            for pos in [0, 1]:
                ax.axvline(pos, ls=":", lw=0.6)
            ax.text(
                0.5,
                0.965,
                r"$E_{\rm RHE}=0$",
                transform=ax.transAxes,
                ha="center",
                va="top",
                fontsize=11.5,
            )
            values = f"{r.J_gen_mA_cm2:.3g} = {r.J_OWS_mA_cm2:.3g} + {r.J_contact_mA_cm2:.3g} + {r.J_SRH_mA_cm2:.3g}"
            ax.text(
                0.5,
                -0.68,
                r"$J_{\rm gen}=J_{\rm OWS}+J_{\rm contact}+J_{\rm SRH}$" + "\n" + values,
                ha="center",
                va="center",
                fontsize=11.5,
                bbox=dict(boxstyle="round,pad=.4", fc="white", lw=0.55),
            )
            ax.legend(
                loc="upper center",
                bbox_to_anchor=(0.5, -0.16),
                ncol=3,
                frameon=False,
                handlelength=2,
                columnspacing=1.1,
            )
            files.append(save(fig, "S15" + mode))
        assemble("Figure_S15_AA_BA_operating_profiles", files)

        # S16: same native bending voltages; neither coordinate is an energy.
        g = pd.read_csv(DATA / "native_band_bending_sweep.csv")
        files = []
        fig, ax = chart(
            "(a) Differential native band bending",
            r"$\Delta V_{\rm bb}^{0}$ (V)",
            r"$J_{\rm OWS}$ (mA cm$^{-2}$)",
        )
        for mean in sorted(g.mean_V_bb_0_V.unique()):
            ss = g[np.isclose(g.mean_V_bb_0_V, mean)].sort_values("Delta_V_bb_0_V")
            ax.plot(ss.Delta_V_bb_0_V, ss.J_OWS_mA_cm2, marker="o", ms=3, label=f"{mean:g} V")
        ax.axvline(0.15, ls=":", lw=1)
        ax.set_ylim(-0.03, 1.10)
        ax.legend(
            title=r"$\overline{V}_{\rm bb}^{0}$",
            loc="lower right",
            frameon=False,
            ncol=2,
            fontsize=11,
        )
        files.append(save(fig, "S16a"))
        fig, ax = chart(
            "(b) Mean native band bending",
            r"$\overline{V}_{\rm bb}^{0}$ (V)",
            r"$J_{\rm OWS}$ (mA cm$^{-2}$)",
        )
        ss = g[np.isclose(g.Delta_V_bb_0_V, 0.15)].sort_values("mean_V_bb_0_V")
        ax.plot(ss.mean_V_bb_0_V, ss.J_OWS_mA_cm2, marker="o", ms=4)
        ax.axvline(0.925, ls=":", lw=1)
        ax.set_ylim(0, 1.05)
        ax.text(
            0.5, 0.12, r"$\Delta V_{\rm bb}^{0}=0.150$ V", transform=ax.transAxes, ha="center"
        )
        files.append(save(fig, "S16b"))
        assemble("Figure_S16_native_asymmetry_sensitivity", files)

        # S17: current and energy separations. Energy differences are in eV;
        # the numerical catalyst-energy separation equals Delta Vcat in V.
        k = pd.read_csv(DATA / "common_transfer_rate_sweep.csv").sort_values("k_m_s")
        i = pd.read_csv(DATA / "intensity_sweep.csv").sort_values("intensity_mW_cm2")
        files = []
        for panel, frame, xcol, xlabel, log in [
            ("a", k, "k_m_s", r"$k_n=k_p$ (m s$^{-1}$)", True),
            ("c", i, "intensity_mW_cm2", r"365-nm intensity (mW cm$^{-2}$)", False),
        ]:
            fig, ax = chart(
                f"({panel}) "
                + ("Common transfer coefficient" if log else "Illumination intensity"),
                xlabel,
                r"Current density (mA cm$^{-2}$)",
            )
            ax.plot(frame[xcol], frame.J_OWS_mA_cm2, marker="o", ms=4, label=r"$J_{\rm OWS}$")
            if log:
                ax.plot(
                    frame[xcol],
                    frame.J_contact_mA_cm2,
                    marker="s",
                    ms=4,
                    label=r"$J_{\rm contact}$",
                )
            else:
                ax.plot(frame[xcol], frame.J_gen_mA_cm2, marker="s", ms=4, label=r"$J_{\rm gen}$")
            if log:
                ax.set_xscale("log")
            ax.legend(frameon=False)
            files.append(save(fig, "S17" + panel))
            panel2 = chr(ord(panel) + 1)
            fig, ax = chart(f"({panel2}) Energy separations", xlabel, "Energy separation (eV)")
            ax.plot(
                frame[xcol],
                frame.Delta_E_cat_eV,
                marker="o",
                ms=4,
                label=r"$E_{\rm cat,HER}-E_{\rm cat,OER}$",
            )
            ax.plot(
                frame[xcol],
                frame.Delta_E_F_center_eV,
                marker="s",
                ms=4,
                label=r"$E_{F,n}-E_{F,p}$ (center)",
            )
            if log:
                ax.set_xscale("log")
            ax.set_ylim(1.55, 2.95)
            ax.legend(frameon=False, loc="center", fontsize=11)
            files.append(save(fig, "S17" + panel2))
        assemble("Figure_S17_transfer_intensity_sensitivity", files)

        # S18: original global grid (31 stored operating points, no interpolation fit).
        t = pd.read_csv(DATA / "AA_thickness_plot_data.csv").sort_values("thickness_um")
        files = []
        fig, ax = chart(
            "(a) Steady-state current balance",
            r"STO thickness, $L$ ($\mu$m)",
            r"Current density (mA cm$^{-2}$)",
        )
        for c, label in [
            ("J_gen_mA_cm2", r"$J_{\rm gen}$"),
            ("J_OWS_mA_cm2", r"$J_{\rm OWS}$"),
            ("J_contact_mA_cm2", r"$J_{\rm contact}$"),
            ("J_SRH_mA_cm2", r"$J_{\rm SRH}$"),
        ]:
            ax.plot(t.thickness_um, t[c], label=label, lw=1.5)
        ax.axvline(1, ls=":", lw=1)
        ax.set(xscale="log", xlim=(0.01, 10), ylim=(0, 3.2))
        ax.legend(loc="upper left", frameon=False)
        files.append(save(fig, "S18a"))
        fig, ax = chart(
            "(b) Catalyst-potential separation",
            r"STO thickness, $L$ ($\mu$m)",
            r"$\Delta V_{\rm cat}$ (V)",
        )
        ax.plot(t.thickness_um, t.Delta_V_cat_V, lw=1.7, marker="o", ms=2.5)
        ax.axvline(1, ls=":", lw=1)
        ax.axhline(1.229, ls="--", lw=1, label="Reversible OWS: 1.229 V")
        ax.set(xscale="log", xlim=(0.01, 10), ylim=(1.15, 2.02))
        ax.legend(frameon=False, loc="center", fontsize=11.5)
        files.append(save(fig, "S18b"))
        assemble("Figure_S18_AA_thickness_sensitivity", files)
        print(f"Rendered Figures S15-S18 from {DATA}", flush=True)


def plot_figure2a(data_dir: Path, output_dir: Path):
    """Plot the recomputed profiles relative to Pt, as in Figure 2a."""
    output_dir.mkdir(parents=True, exist_ok=True)
    states = pd.read_csv(data_dir / "selected_catalyst_off_states.csv").set_index("architecture")
    with plt.rc_context({"font.size": 10, "pdf.fonttype": 42}):
        fig, axes = plt.subplots(1, 5, figsize=(9.2, 3.85), sharey=True)
        fig.subplots_adjust(top=0.88, bottom=0.27, left=0.075, right=0.987, wspace=0.16)
        for ax, tag in zip(axes, ("dark", "AA", "AB", "BA", "BB")):
            dark = tag == "dark"
            fn = "AA_dark_equilibrium" if dark else tag + "_open_circuit"
            f = pd.read_csv(data_dir / (fn + "_profile.csv"))
            h = 0.0 if dark else states.at[tag, "V_cat_HER_V_vs_RHE"]
            dv = 0.0 if dark else states.at[tag, "Delta_V_cat_V"]
            for key in ("E_CB_eV", "E_VB_eV"):
                (bands,) = ax.plot(f.x_um, f[key] + h, color="#1262af", lw=1.6)
            for level in (h, h - 1.229):
                redox = ax.axhline(level, color="#8f9398", lw=0.9, ls=":", zorder=0)
            if dark:
                ax.plot(f.x_um, f.E_Fn_eV, "k--", lw=1.3)
            else:
                (en,) = ax.plot(f.x_um, f.E_Fn_eV + h, "--", color="#c75405", lw=1.4)
                (ep,) = ax.plot(f.x_um, f.E_Fp_eV + h, "-.", color="#00845c", lw=1.4)
            for x, level, label in ((-0.055, 0, "Pt"), (1.055, -dv, r"CoO$_x$")):
                ax.axvspan(x - 0.055, x + 0.055, color="#f0f1f3", zorder=-1)
                ax.plot([x - 0.065, x + 0.065], [level, level], "k-", lw=2, clip_on=False)
                ax.text(x, 1.32, label, ha="center", va="center", fontsize=8)
            ax.text(
                0.5,
                -3.41,
                "Equilibrium" if dark else rf"$V_{{\rm OC}}={dv:.3f}$ V",
                ha="center",
                fontsize=9,
            )
            ax.set(
                title="Dark" if dark else tag,
                xlim=(-0.11, 1.11),
                ylim=(-3.52, 1.58),
                xticks=[0, 0.5, 1],
                xlabel=r"$x$ ($\mu$m)",
            )
            ax.spines[["top", "right"]].set_visible(False)
        axes[0].set_ylabel("Electron energy relative to Pt (eV)")
        fig.legend(
            [bands, en, ep, redox],
            [
                r"$E_{\mathrm{CB}},\ E_{\mathrm{VB}}$",
                r"$E_{\mathrm{Fn}}$",
                r"$E_{\mathrm{Fp}}$",
                "HER and OER equilibrium levels",
            ],
            loc="lower center",
            ncol=4,
            frameon=False,
        )
        for ext in ("pdf", "png"):
            fig.savefig(
                output_dir / ("Figure_2a." + ext), dpi=220, bbox_inches="tight", pad_inches=0.06
            )
        plt.close(fig)


def plot_figure2b(data_dir: Path, output_dir: Path):
    """Plot the catalyst-off and forward operating points on common axes."""
    output_dir.mkdir(parents=True, exist_ok=True)
    oc = pd.read_csv(data_dir / "selected_catalyst_off_states.csv", index_col="architecture")
    op = pd.read_csv(data_dir / "operating_states.csv", index_col="architecture")
    with plt.rc_context({"font.size": 10, "pdf.fonttype": 42}):
        fig, ax = plt.subplots(figsize=(6.25, 4.2))
        ax.set(
            xlim=(0, 3),
            ylim=(-0.12, 1.08),
            xticks=np.arange(0, 3.1, 0.5),
            yticks=np.arange(0, 1.01, 0.2),
            xlabel=r"$\Delta V_{\rm cat}=V_{\rm cat,OER}-V_{\rm cat,HER}$ (V)",
            ylabel=r"$J_{\rm OWS}$ (mA cm$^{-2}$)",
        )
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e0e5e8", linewidth=0.65)
        ax.axvline(1.229, ls="--", color="#707782", lw=1, zorder=1)
        ax.text(1.18, 0.83, "1.229 V", rotation=90, ha="right", color="#4a5058")
        for tag, marker in zip(["AA", "AB", "BA", "BB"], ["o", "s", "^", "D"]):
            v = oc.at[tag, "Delta_V_cat_V"]
            ax.scatter(v, 0, marker=marker, color="#545d68", s=39, zorder=4)
            ax.annotate(
                rf"{tag} $V_{{\rm OC}}$" + "\n" + f"{v:.3f} V",
                (v, 0),
                (8 if tag == "BB" else 0, 9),
                textcoords="offset points",
                ha="center",
                fontsize=9,
            )
        for tag, marker, color, digits in [("AA", "o", "#095e9b", 2), ("BA", "^", "#b34917", 3)]:
            v, j = op.loc[tag, ["Delta_V_cat_V", "J_OWS_mA_cm2"]]
            ax.vlines(v, 0, j, lw=1, colors=color)
            ax.scatter(v, j, marker=marker, color=color, s=53, zorder=4)
            text = f"{tag} OWS\n{v:.3f} V\n{j:.{digits}f}" + r" mA cm$^{-2}$"
            if tag == "AA":
                ax.annotate(
                    text, (v, j), (10, -16), textcoords="offset points", color=color, fontsize=9
                )
            else:
                center = (1.229 + op.at["AA", "Delta_V_cat_V"]) / 2
                ax.annotate(
                    text,
                    (v, j),
                    (center, 0.27),
                    color=color,
                    fontsize=9,
                    ha="center",
                    arrowprops=dict(arrowstyle="-", color=color, shrinkB=6),
                )
        fig.tight_layout()
        for ext in ("pdf", "png"):
            fig.savefig(
                output_dir / ("Figure_2b." + ext), dpi=220, bbox_inches="tight", pad_inches=0.06
            )
        plt.close(fig)


def main():
    """Draw the SI figures and, where open-circuit profiles are available, Figure 2."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data/publication")
    parser.add_argument("--outdir", type=Path, default=ROOT / "redrawn_figures")
    args = parser.parse_args()
    make_figures(args.data_dir, args.outdir)
    if (args.data_dir / "AA_open_circuit_profile.csv").is_file():
        plot_figure2a(args.data_dir, args.outdir)
        plot_figure2b(args.data_dir, args.outdir)


if __name__ == "__main__":
    main()
