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
python main.py path/to/data
```

Résultats écrits dans `Results_Basic/` (méthodes basiques) puis `Results_Advanced/` (méthode avancée).
