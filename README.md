# How many spherical-harmonic degrees are needed to capture the South Atlantic Anomaly?

*Türkçe özet aşağıdadır / Turkish summary below.*

A MATLAB study of the **South Atlantic Anomaly (SAA)**, the region over South America and the South Atlantic where Earth's magnetic field is unusually weak. The main field is computed from the **IGRF-14** spherical-harmonic series (degree N = 1…13) with my own implementation, and the series is truncated at each degree to find how many degrees are needed to reproduce the anomaly.

Course project for *Bilimsel Hesaplama Teknikleri* (Scientific Computing Techniques), Kocaeli University, December 2026.

## Main results

- A pure dipole (N = 1) cannot produce the SAA: its minimum field is B₀ = 29,733 nT, while the real 2025 minimum is 22,076 nT (27°S, 60°W).
- With the criterion *minimum-intensity error < 1 % and location shift < 5° for this N and all larger N*, **N = 6 is sufficient** for 1900, 1950, 2000 and 2025. These thresholds are my own choice.
- From 1900 to 2025 the SAA minimum weakened from 25,432 nT to 22,076 nT (−13.2 %) and moved about 24° west, while the dipole strength dropped by 7.6 %.
- Validation: for N = 13, 2025, the maximum difference between my code and MATLAB's `igrfmagm` is 0.00 nT.

![Truncation error](figures/sekil_kesme_hatasi.png)
![Field maps by degree](figures/sekil_derece_haritalari.png)
![SAA over time](figures/sekil_saa_zaman.png)

## Files

| File | Purpose |
|---|---|
| `matlab/igrfSeri.m` | `F = igrfSeri(lat, lon, G, H, N)`: total field (nT) from the series truncated at degree N |
| `matlab/saa_analiz.m` | Main script: reads coefficients, validates, runs the truncation analysis and the 1900–2025 analysis, saves the figures |
| `matlab/igrf14coeffs.txt` | IGRF-14 coefficients (NOAA NCEI) |
| `figures/` | Figures produced by `saa_analiz.m` |

## How to run

1. Open MATLAB and set the Current Folder to `matlab/`.
2. Run `saa_analiz.m` (takes 1–3 minutes).

Requirements: MATLAB with the **Aerospace Toolbox** (`igrfmagm`, used for validation) and the **Mapping Toolbox** (coastlines in the maps). `igrfSeri.m` itself needs no toolbox.

## Method in short

Geodetic latitude (WGS84, sea level) is converted to geocentric radius and colatitude. Schmidt semi-normalized Legendre functions come from `legendre(n, x, 'sch')`, the θ-derivative is a central difference, and the Br, Bθ, Bφ terms are summed for n = 1…N. Errors are measured against the full N = 13 model on a 2° grid.

## Limitations

The 1 % and 5° thresholds are my choice. Location is quantized by the 2° grid. Only the core (main) field at sea level is modeled, with no crustal or external fields. The SAA is defined as the global minimum point; its area was not measured.

## Data and references

- IGRF-14 coefficients: NOAA NCEI, <https://www.ncei.noaa.gov/products/international-geomagnetic-reference-field>
- Beggan, C. D. et al. (2026). International geomagnetic reference field: the fourteenth generation. *Earth, Planets and Space*, 78, 127. <https://doi.org/10.1186/s40623-025-02360-0>
- Hartmann, G. A. & Pacca, I. G. (2009). Time evolution of the South Atlantic Magnetic Anomaly. *An. Acad. Bras. Ciênc.*, 81(2), 243–255. <https://doi.org/10.1590/S0001-37652009000200010>
- Pavón-Carrasco, F. J. & De Santis, A. (2016). The South Atlantic Anomaly: The key for a possible geomagnetic reversal. *Front. Earth Sci.*, 4, 40. <https://doi.org/10.3389/feart.2016.00040>

## Türkçe özet

Bu çalışmada Dünya'nın manyetik alanının zayıf olduğu **Güney Atlantik Anomalisi**'ni yakalamak için IGRF-14 küresel harmonik serisinin kaçıncı dereceye kadar toplanması gerektiği incelenmiştir. Seri MATLAB'da kendim yazdığım `igrfSeri.m` ile hesaplanmış ve `igrfmagm` ile doğrulanmıştır (fark 0,00 nT). Kriterime göre (şiddet hatası < %1, konum kayması < 5°) **N = 6 yeterlidir**. 1900–2025 arasında anomalinin minimum şiddeti %13,2 azalmış ve yaklaşık 24° batıya kaymıştır. Çalıştırmak için MATLAB'da `matlab/` klasörünü açıp `saa_analiz.m`'i çalıştırın (Aerospace ve Mapping Toolbox gerekir).
