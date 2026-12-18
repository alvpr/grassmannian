# Grassmannian Constellations for MIMO Noncoherent Communications

Structure family of Grassmannian constellations for MIMO noncoherent communications. The proposed constellation design is built upon the geodesic curves of the Grassmann manifold, thereby exploiting its underlying geometric structure. Remarkably, the obtained space-time constellations have a single nonzero entry per row, meaning that a single antenna is active in transmission per time slot.

## Please cite the paper
The paper is open access and avaliable here (IEEE Transactions on Wireless Communications): https://ieeexplore.ieee.org/document/11639612

> Á. Pendás-Recondo and E. Pendás-Recondo, "A Structured Family of Grassmannian Constellations via Geodesic Mapping for MIMO Noncoherent Communications," in *IEEE Transactions on Wireless Communications*, vol. 25, pp. 21089-21104, 2026, DOI [10.1109/TWC.2026.3717208](https://doi.org/10.1109/TWC.2026.3717208).

Contributors:
- [Álvaro Pendás-Recondo](https://scholar.google.com/citations?user=akuJpAIAAAAJ&hl=en)
- [Enrique Pendás-Recondo](https://scholar.google.com/citations?user=hlbBliwAAAAJ&hl=en)


This repository contains examples of constellations obtained with this approach and the code to generate them. The code was developed and tested using MATLAB 2023b, although examples of the generated constellations are also provided directly in the .mat files.

Variables are:

- T -> Duration of the coherence block in symbols.
- M -> Number of transmit antennas.
- L -> Constellation size or number of points.
- N -> Number of receive antennas.

This code is intended for research purposes. Some tasks could be further automated; for example, the selection of geodesic indices is currently performed by running the script diametral_set.m and then manually adjusting the indices.

**Example for T=2, M=1 and L=4**

<p align="center">
  <img src="./sphere.png" alt="Grassmannian constellation example" width="600">
</p>
