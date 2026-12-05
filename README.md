# QAEI coursework (AERO70042, Imperial College London)

Quantification des impacts climat et qualité de l'air des opérations annuelles d'une compagnie fictive « premium » : **Gulfstream G650ER** (2 × RR BR725), **Los Angeles ↔ Mykonos**, 1 aller-retour par jour, load factor 60 % (jeu de données `LONG`).

## Environnement

```
conda create --name qaei -c conda-forge python=3.12 numpy scipy xarray netCDF4 pandas matplotlib cartopy pycontrails tqdm jupyterlab ipykernel
conda activate qaei
```

## Données

Non versionnées (voir `.gitignore`). Les télécharger depuis le Google Drive du module et les placer ainsi :

```
data/
  Emissions/       LONG.nc
  GC_Output/       long_data_v2.npz, base_data_v2.npz, c48_grid.nc4, Population_2015_c48.nc
  QAEI_Contrails/  LONG_01.npz … LONG_12.npz
```

## Utilisation

```
conda activate qaei
python main.py path/to/data
```

L'environnement doit être **activé** : sous Windows, numpy (MKL) plante (code 0xC06D007F) si on lance `envs\qaei\python.exe` directement sans activation. Sans activation : `conda run -n qaei python main.py data`.

Résultats écrits dans `Results_Basic/` (méthodes basiques) puis `Results_Advanced/` (méthode avancée).

## Structure

- `config.py` : toutes les hypothèses, commentées avec leurs sources ; choix des méthodes basique/avancée (`METHODS_BASIC`, `METHODS_ADVANCED`).
- `emissions.py` : set 1 (émissions) — `calc_LTO`, `cruise_mission`, `cruise_fuel`, `NOx_EI`, `nvPM_EI`, `calc_waypoints`, `grid_fuel`.
- `composition.py` : set 2 (composition) — réponses GEOS-Chem mises à l'échelle (ΔO₃ global, ΔO₃ et ΔPM2.5 en surface, expositions pondérées par la population `calc_exposure`), cartes avec `plot_sfc_cs` (annexe C).
- `contrails.py` : set 3 (traînées) — basique : EF annuel à partir des simulations pyContrails pré-calculées, équivalent CO₂ (Teoh et al. 2020), statistiques mensuelles, figures `contrails_monthly.png` et `contrails_hist.png` ; avancé (`cocip_sample`) : nos propres simulations CoCiP (BAU et SAF), Monte Carlo, figures `contrails_cocip_vs_files.png` et `contrails_saf_monte_carlo.png`.
- `impacts.py` : set 4 (impacts) — mortalité O₃ (Jerrett) et PM2.5 (EPA) maille par maille, équivalent CO₂ GWP100 (CO₂, NOx, traînées), valorisation USD2024 (VSL, SCC), coût du carburant, bilan SAF ; test de l'exemple Albion du T4.
- `main.py` : enchaîne les calculs pour les scénarios BAU puis SAF (`config.SCENARIOS`) et écrit `numerical.dat`, `Fuelburn.png`, `Ozone.png`, `PM.png`, les figures des traînées et la grille 3D du carburant `fuel_grid_3d.npz`.

## Méthode avancée (set 3 : traînées)

Simulations CoCiP (pycontrails 0.66.1) faites par nous sur 12 vols (le 15 de chaque mois 2019), météo ERA5, avec les performances du G650ER/BR725 et l'EI nvPM du set 1, pour BAU et SAF (nvPM × 0,5). Référence : niveau de croisière du set 1 (163,7 hPa) ; sensibilité : 225 hPa. `main.py` lit seulement les résultats pré-calculés, versionnés dans `data_advanced/cocip_12flights_results.csv`. Pour les régénérer (environ 6 Go de météo et 1 à 3 h de calcul) :

```
python tests/cds_batch_requests.py --sequential   # ERA5 régional via le CDS (~/.cdsapirc requis), dans met_cache/
python tests/cocip_12flights.py data              # 12 vols x 8 cas
```

Autres scripts de `tests/` : `cocip_feasibility.py` (vol test du 15 janvier), `cocip_diag_altitude.py` (humidité et EF par niveau de pression), `contrail_saf_planB.py` (facteur SAF tiré de la littérature, solution de repli).
