# Model changes

## Figure 2 and Table S8

The open-circuit calculation now solves for both catalyst potentials. For AA, AB and BA, the second condition is the normalized carrier-density limit in SI Eq. 35. For BB, the mean potential sets the reference. The [calculated profiles](data/publication/) and [comparison results](validation/figure_2/) accompany the code.

- The figure routines generate both panels of Figure 2 and use the final numbering for Figures S14–S18. The [figure index](FIGURE_INDEX.csv) links the stored files to the final figure numbers.
- The full study runs through `code/run_all.py` on Windows, macOS and Linux. The shell and PowerShell launchers use the same sequence.
- After a failed direct illumination solve, the continuation routine now refines the final state at the requested tolerance. The sweep checks detect missing results and repeated grid coordinates.

The transport equations, kinetic parameters and reference data are unchanged. [Earlier release notes](https://github.com/BoettcherLab/NatureCatalysis-CooperativeAdaptiveJunctions-1D/blob/509859ff958ae844d3727d727b2ddbaae83702d2/CHANGES.md) describe the preceding version.
