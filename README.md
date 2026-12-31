# france-quiet-windows

Code and aggregated results for a study of dwellings that have no window on a side where night road noise is low, the passive cooling lost when windows stay closed because of noise, and the choice of roads for noise reduction, in apartments of six French cities (Lille, Strasbourg, Rennes, Lyon, Toulouse and Marseille).

The calculation joins the windows of each dwelling by orientation (energy performance certificates in the national building database BDNB) with public maps of night road noise, estimates the night indoor temperature with windows open and closed, and compares ways of selecting road segments for a 5 dB noise reduction.

![Overview: source data, the three groups of scripts, and one main result of each group](docs/overview.png)

*Overview. Top: source data, which are not included. Middle: the three groups of scripts in `code/`. Bottom: one main result of each group, drawn from the files in `results/`. (1) Share of dwellings in which every side with a window is at 50 dB or more at night. (2) Reduction in dwellings that had no window on a quiet side before the noise reduction, mean of six cities, with 95% intervals. (3) The effect is the reduction in the estimated number of dwellings where occupants sleep with a window open on a side at 50 dB or more. The noise map of Rennes may leave out some streets with moderate traffic.*

## Study cities

<img src="docs/cities.png" width="520" alt="Map of France with the six study cities, colored by their use in the road ranking, and Paris as a reference">

*Numbers and circle areas give the certificate records analyzed in each city (428,405 in total). Marseille is the municipality; the other five areas include the central municipality and the main adjacent municipalities. Paris was calculated in the same way but is a reference only, because its public noise map is limited to major roads. Country outlines: Natural Earth (public domain).*

## Contents

| Folder or file | Content |
|---|---|
| `code/` | Python and C scripts. `run_all.sh` gives their order and arguments |
| `results/` | Aggregated results (CSV). `results/README.md` lists the table or figure of the article that uses each file, the script that writes it, and the meaning of the columns |
| `docs/` | The two figures above, drawn by `code/overview.py` and `code/cities.py`, and the country outlines (`outline.csv`) |
| `DATA_SOURCES.md` | Source data: provider, license, and the file name expected by the scripts |
| `requirements.txt` | Python packages |

**Not included.** The source data are public but are not copied here; download them from the providers. Records of single dwellings, addresses, building identifiers, and records of the participants of the housing survey are not included. All result files are totals, means, or statistics by city or by group of dwellings, except `uk_model_nights.csv` and `uk_tracer_gas.csv`, which contain the published measurements of an unoccupied pair of test houses.

## Use

1. Install Python 3.11 or later with the packages in `requirements.txt`, and gcc with OpenMP (Linux).
2. Make a working folder with the subfolders `data/` and `work/`, and download the source data as described in `DATA_SOURCES.md`.
3. In the working folder, run the scripts in the order of `code/run_all.sh`. Each script starts with a short description and its arguments.

Figures 2, 3 and 4 and Supplementary Figures S1, S3 and S4 can be drawn from `results/` alone, for example:

```
python code/figs_misc_en.py results fig2 fig2.png
python code/fig3_cooling_en.py results fig3.png
python code/fig4_cities_en.py results fig4.png
python code/overview.py results overview.png
python code/cities.py results docs/outline.csv cities.png
```

`python code/without_rennes.py results out.csv` makes Table S23 from the other result files.

## Main definitions

- **Quiet side**: a side of the building with a mean Lnight below 50 dB (energy mean over the façades facing the same cardinal direction, 2 m in front of the wall). 55 dB is used as a second threshold.
- **Dwelling without a window on a quiet side**: every side on which the dwelling has windows is at 50 dB or more. Walls are assigned to the nearest of the four cardinal directions, and buildings with five or more certificates are used.
- **5 dB noise reduction**: 5 dB less on all façades, or 5 dB less sound power on the selected road segments.
- **Two ways of opening windows**: only windows on quiet sides are opened (`step`), or the probability of opening falls with noise as in a published survey (`measured_c`).

## Random numbers

Samples and resampling use fixed seeds. With the package versions noted in `requirements.txt`, the scripts give the same values as the files in `results/`. Compiler options (`-march=native -ffast-math`) can change the last digits of the road noise calculation on other processors.

## License

- Code: MIT License (`LICENSE`).
- Result files: Creative Commons Attribution 4.0 International (CC BY 4.0), except `hour_profile_paris.csv`, which is made from the traffic counts of the City of Paris and is available under the Open Database License (ODbL) 1.0. Results for Rennes contain information from Rennes Métropole, which is made available under the ODbL 1.0.
- `uk_model_check.csv`, `uk_model_nights.csv` and `uk_tracer_gas.csv` contain measurements by Roberts et al. (CC BY 4.0, see `DATA_SOURCES.md`).

## Citation

See `CITATION.cff`. DOI of the archive on Zenodo (all versions): https://doi.org/10.5281/zenodo.25678937

## Versions

- 1.1.0: adds road rankings by the number of dwellings along noisy roads (`noisy` and `band` in `rank`) to the comparison in four cities, with checks (`roads_robust.py`) and an independent calculation (`check_noisy.py`); adds the error in passive cooling when window opening is judged by the building instead of the dwelling (`rooms_building.py`, `building_summary.py`, `building_opening.py`); Figure 4 and the table numbers follow the current article. The values of version 1.0.0 are unchanged.
- 1.0.0: first version.
