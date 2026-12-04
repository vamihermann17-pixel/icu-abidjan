# Validation — îlots de chaleur urbains de surface et confort thermique, district d'Abidjan (calcul du 4 décembre 2026)

Script : `scripts/icu_abidjan.py` (→ `docs/icu_abidjan.json`, `scripts/cache_icu/`). Aucune mesure de
température de surface au sol ni réseau de capteurs d'air n'existe dans le district : on vérifie la
cohérence physique, la robustesse des délimitations et l'accord avec la seule station
météorologique (aéroport Félix Houphouët-Boigny, NOAA ISD 65578), pas l'exactitude absolue.

## 1. Images disponibles
- Six époques de saison sèche (décembre–mars) : 1986 (4 dates), 2000 (7), 2010 (7), 2015 (10),
  2020 (10), 2025 (15) ; chemins Landsat 195 (lignes 056–057) et 196 (ligne 056).
- **Aucune** image de saison sèche exploitable en 1990 ni en 1995 au-dessus d'Abidjan.
- 2010 : Landsat 7 seul (bandes manquantes depuis 2003) ; surface de terre observée 1 781 km²
  contre 1 909–1 988 km² aux autres époques.
- Série 2013–2026 (chemin 196, 91 % du district) : 189 dates trouvées, 99 retenues (≥ 25 % du
  district dégagé), 90 écartées pour nuages ; 85 avec observation de station au passage (le fichier
  NOAA 2026 n'est pas encore publié).

## 2. Cohérence physique
| Écart moyen à la campagne (K) selon la part bâtie GHSL | < 10 % | 10–20 % | 20–50 % | 50–80 % | ≥ 80 % |
|---|---|---|---|---|---|
| 1986 | +0,4 | +4,2 | +6,2 | +6,8 | +6,0 |
| 2000 | +0,4 | +3,8 | +5,9 | +7,1 | +7,1 |
| 2010 | +0,3 | +2,7 | +5,2 | +7,2 | +7,0 |
| 2015 | +0,2 | +3,2 | +5,5 | +7,4 | +6,9 |
| 2020 | +0,6 | +4,0 | +6,3 | +8,1 | +8,4 |
| 2025 | +0,4 | +3,1 | +5,9 | +7,6 | +8,1 |

L'écart croît avec la densité du bâti à toutes les époques ; les zones peu bâties restent proches
de la référence rurale (+0,2 à +0,6 K), comme attendu par construction.
- Température de surface rurale de référence : 28,9 à 33,3 °C selon l'époque (vers 10 h 30).
- Nuages résiduels : pixels plus de 10 K sous la campagne retirés (0 à 0,25 % des pixels selon
  l'époque ; maximum en 2015 et 2025). Effet sur l'intensité de l'îlot : < 0,05 K.

## 3. Intensité et délimitation de l'îlot
| Époque | SUHII (K) | Zone urbaine (km²) | Îlot μ + 0,5σ (km²) | Îlot fort μ + σ (km²) | Points chauds FDR 1 % (km²) | UTFVI « très mauvais » (km²) |
|---|---|---|---|---|---|---|
| 1986 | 6,36 | 199 | 471 | 318 | 452 | 87 |
| 2000 | 6,22 | 245 | 498 | 303 | 438 | 87 |
| 2010 | 5,69 | 278 | 418 | 267 | 378 | 79 |
| 2015 | 5,99 | 300 | 445 | 307 | 418 | 104 |
| 2020 | 6,69 | 332 | 549 | 354 | 525 | 101 |
| 2025 | 6,28 | 336 | 537 | 344 | 503 | 81 |

- Correction des tests multiples (Benjamini-Hochberg) sur Gi* : seuils |z| ≈ 2,1 (5 %) et 2,8 (1 %) ;
  la surface des points chauds ne baisse que de 3 à 4 % par rapport au test sans correction.
- Les délimitations relatives (μ + 0,5σ, UTFVI) ne suivent pas la croissance de la zone urbaine
  (+69 % de 1986 à 2025) : à interpréter comme une répartition de la chaleur dans le district, pas
  comme une mesure absolue de l'étendue de l'îlot.

## 4. De la surface à l'air (85 dates, 2013–2025)
Corrélation de rang (Spearman) entre l'intensité de l'îlot de surface d'une date et les conditions
mesurées à la station au même moment : température de l'air +0,22 (p = 0,04) ; humidité relative
−0,22 (p = 0,04) ; THI de Thom +0,17 (p = 0,12) ; Humidex +0,10 (p = 0,35) ; Humidex maximal du
jour +0,02 (p = 0,86). Le THI est compris entre 27 et 29 (« la plupart des personnes gênées ») sur
66 des 85 dates, pour une humidité moyenne de 76 %. **L'îlot de surface ne renseigne presque pas
sur l'inconfort ressenti dans l'air, qui reste élevé presque en permanence et dépend surtout de
l'humidité.** Résultats bruts, à confirmer sur anomalies mensuelles dans l'article.

## 5. Limites
- Une seule station, située près de la côte (aéroport) : le confort « air » est un signal dans le
  temps, pas dans l'espace.
- Landsat passe vers 10 h 30 : pas d'îlot nocturne.
- GHSL modélise le bâti et la population ; il n'est pas une observation directe.
- Six époques composées de 4 à 15 dates : l'écart d'une époque à l'autre (± 0,5 K) est du même ordre
  que la variabilité entre dates d'une même époque.
