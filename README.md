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
- `contrails.py` : set 3 (traînées) — basique : EF annuel à partir des simulations pyContrails pré-calculées, équivalent CO₂ (Teoh et al. 2020), statistiques mensuelles, figures `contrails_monthly.png` et `contrails_hist.png` ; avancé (`cocip_sample`) : nos propres simulations CoCiP (BAU et SAF), tableau par altitude, Monte Carlo, figures `contrails_cocip_vs_files.png`, `contrails_altitude.png` et `contrails_saf_monte_carlo.png`.
- `impacts.py` : set 4 (impacts) — mortalité O₃ (Jerrett) et PM2.5 (EPA) maille par maille, équivalent CO₂ GWP100 (CO₂, NOx, traînées), valorisation USD2024 (VSL, SCC), coût du carburant, bilan SAF ; test de l'exemple Albion du T4.
- `main.py` : enchaîne les calculs pour les scénarios BAU puis SAF (`config.SCENARIOS`) et écrit `numerical.dat`, `Fuelburn.png`, `Ozone.png`, `PM.png`, les figures des traînées et la grille 3D du carburant `fuel_grid_3d.npz`.

## Méthode avancée (set 3 : traînées)

Simulations CoCiP (pycontrails 0.66.1) faites par nous, météo ERA5 2019, avec les performances du G650ER/BR725 et l'EI nvPM du set 1, pour BAU et SAF (nvPM × 0,5), avec et sans correction d'humidité. Départ à 01:00 UTC comme dans les fichiers LONG (choix accepté par Seb s'il est expliqué).

Échantillon : **52 vols, un par semaine de 2019** (1er janvier + 7k jours), chacun simulé aux 5 niveaux 250, 225, 200, 180 et 163,7 hPa. Pas 365 vols : la météo ERA5 d'un vol (35 h, 150-300 hPa, domaine Atlantique Nord) demande ~20 Go lus sur ARCO-ERA5 (~13 min) et chaque requête au CDS attendait 8 à 12 h dans la file ; une année entière n'était pas téléchargeable avant la date de rendu. Un vol tous les 7 jours (toujours un mardi, sans effet sur la météo) couvre toutes les saisons. Seuls 2 des 52 vols tombent un 15 (15 janvier et 15 octobre) ; les 12 vols du 15 de chaque mois simulés auparavant ne font pas partie de l'échantillon.

- **Référence** : niveau de croisière du set 1 (163,7 hPa, FL428).
- **Sensibilité à l'altitude** : les 5 niveaux sur les mêmes 52 vols. 225 hPa sert de sensibilité au set 4.
- **Validation** : à 250 hPa (FL340 ; Seb indique seulement que les fichiers LONG sont à une altitude basse pour un G650ER, et notre validation suggère qu'ils sont proches de 250 hPa), on compare l'EF vol par vol avec celui des fichiers (rapport et corrélation).
- **Météo** : les mêmes 6 variables (t, q, u, v, w, ciwc) sur 150-300 hPa pour tous les vols ; fichiers CDS pour les vols du 15 (z et cc retirés, effet < 0,1 % sur l'EF), copie ARCO-ERA5 sur Google Cloud pour les autres (même réanalyse ; écart avec le CDS < 3e-4 K sur la température).

`main.py` lit seulement les résultats pré-calculés, versionnés dans `data_advanced/cocip_weekly_full.csv`. Pour les régénérer :

```
python tests/cds_batch_requests.py --sequential    # ERA5 du 15-16 de chaque mois + 300 hPa (~/.cdsapirc requis), dans met_cache/
python tests/arco_weekly_download.py               # ERA5 des autres vols hebdomadaires depuis ARCO-ERA5 (~13 min par vol)
python tests/cocip_weekly_full.py data             # CoCiP, 52 vols x 5 niveaux x BAU/SAF x humidité
```

Autres scripts de `tests/` : `cocip_validation_250.py` (validation contre les fichiers LONG), `cocip_check_optional_vars.py` (le géopotentiel et la nébulosité ne changent pas l'EF), `cocip_altitude_sensitivity.py`, `cocip_52flights.py`, `cds_weekly_requests.py`, `cocip_16th_flights.py`, `cocip_12flights.py` (premières versions, sur 12 à 24 vols), `cocip_feasibility.py` (vol test du 15 janvier), `cocip_diag_altitude.py` (humidité et EF par niveau de pression), `contrail_saf_planB.py` (facteur SAF tiré de la littérature, solution de repli).
