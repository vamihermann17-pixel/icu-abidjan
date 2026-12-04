# Îlots de chaleur urbains de surface et confort thermique — district d'Abidjan

Page web (après publication) : https://vamihermann17-pixel.github.io/icu-abidjan/

Cartographie dynamique des îlots de chaleur urbains de surface (ICUS) du district autonome
d'Abidjan (2 139 km²) à six époques de saison sèche (1986, 2000, 2010, 2015, 2020, 2025), indice
UTFVI et confort thermique mesuré dans l'air à la station de l'aéroport, sur le modèle des pages
SMADI, semis et SEBAL : un calcul planifié sur GitHub Actions (le 15 de chaque mois), une page
statique sur GitHub Pages, des résultats agrégés gardés dans le dépôt. **Aucun compte ni clé.**

## Ce que montre la page
- Pour chaque époque : carte de l'écart de température de surface à la campagne (K), carte des
  classes UTFVI, carte du bâti GHSL ; intensité de l'îlot, surface « très mauvaise », habitants
  exposés, zone urbaine.
- Le tableau d'évolution entre époques.
- La série de chaque passage Landsat 8/9 depuis 2013, colorée par l'indice d'inconfort de Thom
  mesuré à la station au même moment.

## Méthode (scripts/icu_abidjan.py)
1. Landsat Collection 2 niveau 2 (4/5 TM, 7 ETM+, 8/9 TIRS) via Microsoft Planetary Computer ;
   chemins 195 (lignes 056–057) et 196 (ligne 056) ; grille UTM 30N de 30 m.
2. Nuages et ombres masqués (QA_PIXEL bits 1–4), eau exclue (bit 7 ou MNDWI > 0).
3. Pour chaque date, référence rurale = médiane de la température de surface des pixels de terre
   peu bâtis (GHSL < 2 % de surface bâtie, NDVI > 0,3) ; écart ΔLST = LST − référence.
4. Composite d'époque = médiane des ΔLST des dates de saison sèche (décembre–mars) ; intensité de
   l'îlot = ΔLST moyen des pixels urbains (GHSL ≥ 20 % de surface bâtie).
5. UTFVI (Zhang et al., 2006) sur le composite, six classes ; population exposée : GHS-POP.
6. Îlot de chaleur de surface (SUHI) : intensité SUHII = écart moyen des pixels urbains ; zones
   d'îlot = écart > μ + 0,5σ (îlot) et > μ + σ (îlot fort) du district ; points chauds Getis-Ord
   Gi* (pixels de 90 m, voisinage de 450 m) avec correction des tests multiples de Benjamini et
   Hochberg (Caldas de Castro et Singer, 2006), taux de fausses découvertes de 5 % et 1 %.
7. Série : chemin 196 (91 % du district), toutes saisons ; station NOAA ISD 65578 à l'heure du
   passage : THI de Thom, Humidex, indice de chaleur NOAA.

Paramètres : blocs `CFG` et `EPOQUES` en tête du script.

| Époque | Saisons sèches utilisées | Capteurs | GHSL |
|---|---|---|---|
| 1986 | 1985–1988 | Landsat 4/5 | 1985 |
| 2000 | 1998–2002 | Landsat 5/7 | 2000 |
| 2010 | 2009–2011 | Landsat 7 | 2010 |
| 2015 | 2014–2016 | Landsat 8 | 2015 |
| 2020 | 2019–2021 | Landsat 8 | 2020 |
| 2025 | 2024–2026 | Landsat 8/9 | 2025 |

Aucune image de saison sèche exploitable n'existe en 1990 ni en 1995 au-dessus d'Abidjan.

## Lancer sur un PC
```
python -m pip install -r requirements.txt
cd scripts
python icu_abidjan.py           # époques + série (≈ 1 h selon le réseau)
```
Puis ouvrir la page via un petit serveur : `python -m http.server -d docs`.

## Publication
`publier.ps1` (après avoir créé le dépôt vide `icu-abidjan` sur GitHub), puis
**Settings → Pages → Source : GitHub Actions** et **Actions → Mise à jour des îlots de chaleur →
Run workflow**. Aucun secret à configurer.

## Validation
Voir [VALIDATION.md](VALIDATION.md).

## Limites
Une seule station : le confort dans l'air est un signal dans le temps, pas une carte. Landsat passe
vers 10 h 30 : pas d'îlot nocturne. L'UTFVI décrit la surface, pas le confort ressenti. Landsat 7
après 2003 a des bandes manquantes, comblées par plusieurs dates.

## Sources
USGS Landsat C2 L2 (Microsoft Planetary Computer) ; GHSL R2023A, Commission européenne, JRC
(GHS-BUILT-S, GHS-POP) ; NOAA Integrated Surface Database (station 65578) ; limite du district :
geoBoundaries CIV ADM1 (CC BY 4.0). Zhang, Y., Yu, T., Gu, X., Zhang, Y., Chen, L., 2006 ; Thom,
E.C., 1959.
