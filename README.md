# W-XIV-Radiative-Rates-with-the-Flexible-Atomic-Code

Python script for processing **Flexible Atomic Code (FAC)** output tables and computing radiative recombination (RR) rate coefficients for **W XIV** ($W^{13+}$, open $f$-shell) in plasmas across temperatures from $10^3\text{ K}$ to $10^9\text{ K}$.

![Comparison of Radiative Recombination Rates](comparison_RR_H_vs_noH.png)

## Process

Radiative recombination from the ground state of $\text{W}^{13+}$ (W XIV) into $\text{W}^{12+}$ (W XIII):

$$\text{W}^{13+}(i_0) + e^-(E_k) \longrightarrow \text{W}^{12+}(j) + h\nu$$

where $i_0$ denotes the ground state of W XIV, $E_k$ is the incident electron kinetic energy, $j$ is a bound level of W XIII, and $h\nu$ is the emitted photon.

## Pipeline and File Map

1. **FAC base calculation (input):** `RR_GS_13+.sf`
   - Generates the ASCII energy-level table `RR_GS_13+.lev` (characterizing the recombined W XIII levels).
   - Generates the RR cross-section outputs `RR_GS_13+.rr` (ASCII) and `RR_GS_13+.rr.b` (binary) for individual recombination channels.
2. **Total cross-section inputs (FAC):**
   - `TotalRRCross_GS_13+_H.sf`: uses `.lev` and `.rr` and includes an analytical hydrogenic extrapolation for high-$n$ levels ($n > 8$).
   - `TotalRRCS_GS_13+_n-H.sf`: uses `.lev` and `.rr` without the hydrogenic high-$n$ extrapolation.
3. **Total cross-section outputs (FAC):**
   - `RR_GS_13__H_TotalCS`: total cross section vs. incident electron energy (with hydrogenic extrapolation).
   - `RR_GS_13_n-H_TotalCS`: total cross section vs. incident electron energy (without hydrogenic extrapolation).
   - `RR_GS_13_TotalCS`: additional total cross-section table from the run.
4. **Post-processing and plotting (Python):** `PlotRR_rates_GS_13+.py`
   - Reads the total cross-section tables and convolves them with a Maxwell-Boltzmann electron energy distribution.
   - Computes RR rate coefficients in $\text{cm}^3\text{ s}^{-1}$ for $T \in [10^3, 10^9]\text{ K}$.
   - Produces `comparison_RR_H_vs_noH.png`, comparing the calculations with and without the hydrogenic approximation against two reference studies from the literature.

## Project

This work was carried out within the project Spectral Analysis and Radiative Data for Elemental Kilonovae Identification (SPARKLE), funding reference 2023.14470.PEX
