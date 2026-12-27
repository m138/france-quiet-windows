# Data sources

None of the source data are included in this repository. The scripts read them from a working folder with two subfolders, `data/` (inputs and intermediate tables) and `work/` (road and building rasters). "Script" means that a script downloads the file; the other files are downloaded by hand and saved under the name given here.

## Buildings, windows and dwellings

| Data | Provider | License | Saved as |
|---|---|---|---|
| Base de données nationale des bâtiments (BDNB), version 2026-02.b, archives by department (59, 67, 35, 69, 31, 13; 75 for the reference value of Paris) | CSTB | Licence Ouverte 2.0 | `data/bdnb_zip/d{department}.zip`; tables of windows by orientation: script (`bdnb_remote.py`, `fetch_raw.py`, `fetch_extra.py`) |
| Energy performance certificates, dataset `dpe03existant` (national summer comfort rating) | ADEME | Licence Ouverte 2.0 | script (`ademe_comfort.py`) |
| Floor of each dwelling in Lyon, from the fields `numero_dpe`, `complement_adresse_logement` and `numero_etage_appartement` of the same dataset | ADEME | Licence Ouverte 2.0 | `data/floor/lyon_floor.parquet` (used only by `analyse.py` and `checks.py`) |
| Income by IRIS, Filosofi 2021 | INSEE | see https://www.insee.fr/fr/statistiques/8229323 | script (`fetch_extra.py`) |

## Nighttime road noise maps (Lnight, 22:00-06:00)

| City | Dataset | Provider | Year | License | Saved as |
|---|---|---|---|---|---|
| Lille | Niveau d'exposition du bruit - ensemble des infrastructures (roads, night, type A) | Métropole Européenne de Lille | 2024 | not stated by the provider | `data/noise_maps/mel_ln.json` |
| Strasbourg | Bruit 2022 - Zones exposées au bruit routier (nuit) | Ville et Eurométropole de Strasbourg | 2022 | Licence Ouverte 2.0 | `data/noise_maps/sxb.geojson` |
| Rennes | Cartographie du bruit sur Rennes Métropole - type a isophones | Rennes Métropole | 2021 | ODbL 1.0 | `data/noise_maps/rns.geojson` |
| Lyon | Bruit routier 2022 LN de la Métropole de Lyon (10 m grid) | Métropole de Lyon | 2022 | Licence Ouverte 2.0 | `data/noise_maps/ln_metro.tif` |
| Toulouse | Carte du bruit routier (LN) | Toulouse Métropole | not stated by the provider | Licence Ouverte 2.0 | `data/noise_maps/tls.geojson` |
| Marseille | Bruit routier - Zones exposées, de 22h à 6h (indicateur Ln) | Métropole Aix-Marseille-Provence | 2021 | Licence Ouverte 2.0 | `data/noise_maps/marseille/*.shp` |
| Paris (reference value only) | Lot de données relatives aux cartes de bruit stratégiques pour Paris (major roads, type A) | DRIEAT Île-de-France | 2022 | Licence Ouverte 2.0 | `data/noise_maps/paris/*.shp` |

## Roads and traffic

| City | Dataset | Provider | License | Saved as |
|---|---|---|---|---|
| Lyon | Road segments (`pvochausseetrottoir`) and traffic counts (`pvocomptagecriter`) | Métropole de Lyon | Licence Ouverte 2.0 | `data/floor/pvochausseetrottoir.json`, `data/floor/pvocomptagecriter.json` (GeoJSON, EPSG:2154) |
| Lyon | Zones apaisées de la Métropole de Lyon (30 km/h zones) | Métropole de Lyon | Licence Ouverte 2.0 | script (`fetch_extra.py`) |
| Toulouse | `filaire-de-voirie`, `comptages-en-section-tous-vehicules`, `comptages_tout_mode`, `zones-30` | Toulouse Métropole | Licence Ouverte 2.0 | `data/tls/{dataset}.geojson` |
| Marseille | Comptage routier - Base routière métropole (2020) | Métropole Aix-Marseille-Provence | Licence Ouverte 2.0 | `work/mrs2.geojson` |
| Rennes | Road network, counting stations and annual counts | Rennes Métropole | ODbL 1.0 | `work/ren_net.geojson`, `work/ren_st.geojson`, `work/ren_counts.geojson` |
| Paris | Comptage routier, données trafic issues des capteurs permanents (hourly profile of traffic) | Ville de Paris | ODbL 1.0 | script (`paris_hourly.py`) |

## Weather

Hourly and daily records of the stations of Météo-France (Licence Ouverte 2.0), downloaded by `wx.py`, `wxh.py`, `wxh_years.py`, `wx0405.py` and `winddir.py`.

## Measurements in dwellings and test houses

| Data | Provider | License | Saved as |
|---|---|---|---|
| First national housing survey (CNL1, 2003-2005): bedroom temperature, CO2 and questionnaires | Observatoire de la qualité des environnements intérieurs (OQEI), https://www.oqei.fr/fr/jeu-de-donnees/jeu-de-donnees-de-la-campagne-nationale-logements-1-cnl1 | Licence Ouverte 2.0 | `data/cnl1/`; `data/cnl1_dep.csv` is a table of dwelling code (`CODELIEU`) and department made from it |
| Test houses in Loughborough, 2017 (`temp.xlsx`, `wx.xlsx`) | Roberts, Allinson and Lomas, https://doi.org/10.17028/rd.lboro.8094575 | CC BY 4.0 | `data/uk17/` |
| Test houses in Loughborough, 2021 (`East_AT.csv`, `Weather.csv`) | Roberts et al., https://doi.org/10.17028/rd.lboro.19308299 | CC BY 4.0 | `data/uk21/` |

The relation between night noise and window opening in `behaviour_measured.py`, `behaviour_heat.py` and `behaviour_sens.py` uses shares read from published surveys: Öhrström et al. (2006), https://doi.org/10.1016/j.jsv.2005.11.034 and https://doi.org/10.1016/j.jenvp.2006.06.004, and Campagna et al. (2026), https://doi.org/10.1016/j.buildenv.2025.114168.
