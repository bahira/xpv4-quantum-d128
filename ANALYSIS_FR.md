# Audit expérimental complet — XPv4 D=128 / hypercube à 20 qubits

> **Verdict court.** Le chemin XPv4 retrouve exactement le ground state sur l’instance et les campagnes testées, en ouvrant seulement une poignée de chunks. En revanche, le programme ne calcule pas une thermodynamique exacte : son reweighting par centroïde est une approximation mesurable. Et, pour ce cas particulier, le Hamiltonien diagonal est séparable ; un calcul fermé en `O(NQ)` est à la fois exact et beaucoup plus simple que l’énumération de `2^20` états.

Rapport généré à partir de `results/all.jsonl` (250 exécutions enregistrées), de deux campagnes ciblées et du code source actuel. Les temps dépendent de la machine ; les égalités d’arguments, les violations de bornes et les valeurs analytiques sont les résultats importants.

## 1. Ce que fait réellement le projet

Le code construit les `2^20 = 1 048 576` vecteurs `K_k` d’un hypercube de dimension 20, les stocke dans un tableau de dimension 128 (zéro-padding), puis construit une hiérarchie de blocs :

- `PAGE=256` : **4 096 pages** (et non 1 024) ;
- `CHUNK=16` : **65 536 chunks** ;
- chaque `Block` contient `L`, `U`, `mu` et `radius` ;
- `Q_i=-h_i` pour `i<20`, puis `Q_i=0` pour `20≤i<128` ;
- le score `s_k=<Q,K_k>=-E_k` est maximisé pour obtenir l’état fondamental.

Le bound est `UB(B)=min(box(B), ball(B))`. Le tableau des 8 meilleures pages est bien trié pendant la présélection, mais la boucle de traitement qui suit parcourt les pages dans l’ordre d’index ; le README initial disait à tort que toutes les pages étaient scannées par `UB` décroissant.

## 2. Oracle indépendant et résultat exact

`tools/oracle.py` clone la graine SplitMix64, `urand()` et `nrand()` en FP32, puis évite toute énumération :

```text
Z(beta) = product_i 2 cosh(beta h_i)
F       = -log(Z)/beta
<E>     = -sum_i h_i tanh(beta h_i)
S       = beta (<E> - F)
```

Pour la graine par défaut `0x243F6A8885A308D3`, `beta=2` :

| quantité | valeur analytique |
|---|---:|
| `arg` | **42278** |
| `E_gs` | **-20.0896379054** |
| `F` | **-20.9715788007** |
| `<E>` | **-18.7317523408** |
| `S` | **4.47965291982** |

L’argument `42278` a les bits `[1, 2, 5, 8, 10, 13, 15]` à 1. L’exécutable original, l’oracle Python et le build instrumenté concordent sur l’argument et les grandeurs à l’arrondi affiché.

## 3. Baseline reproduit

Deux exécutions de l’original ont donné les mêmes valeurs discrètes et les temps suivants sur le sandbox (Xeon 2,60 GHz, 2 vCPU, GCC 12.2 ; la machine documentée dans le README est différente) :

| phase | médiane observée | interprétation |
|---|---:|---|
| build + index | **385.65 ms** | génération de `K`, pages et chunks |
| brute force FP32 | **276.2 ms** | référence exhaustive |
| XPv4 après index | **2.35 ms** | recherche + reweighting des blocs |

Résultat par défaut : `arg=42278`, `E_gs=-20.08964`, `F=-20.97158`, `<E>=-18.73175`, `S=4.47965`, `chunks=7/65536 (0,011 %)`, `bounds=0`. La recherche XPv4 seule est environ **118×** plus rapide que la boucle brute, mais un lancement unique reste dominé par les **~386 ms** de construction : l’XPv4 n’est pas un gain end-to-end si l’index doit être reconstruit à chaque requête.

## 4. Exactitude des bounds et du ground state

Sur le baseline instrumenté, les 4 096 pages et 65 536 chunks ont été vérifiés contre leurs états exacts, soit 2 097 152 comparaisons de scores au total : `bound_viol=0`, `bound_viol_f64=0`, `ball_lt_box=0`, `max_box_gap=0`. Les campagnes de modes synthétiques ont également gardé zéro violation.

Dans cette géométrie précise, chaque bloc contigu fixe les bits hauts et laisse libres les bits bas. Le box bound est donc exactement le maximum du score sur le bloc :

```text
box(B) = score(bits fixes) + sum_{i libres} |Q_i|
```

Le ball bound est redondant ici : Cauchy–Schwarz donne `sum |Q_i| <= ||Q|| sqrt(nombre_de_bits_libres)`, donc `ball >= box` (hors effets de flottants). Le `min` sélectionne toujours le box dans les expériences normales.

La certification du ground state est réelle pour les marges positives utilisées et les bounds valides. Le code ne valide pourtant ni les marges ni `beta`. Avec une marge négative, la condition devient permissive dans le mauvais sens (`UB < m_best + |marge|`) ; dans cette instance le top-page prescan conserve quand même l’argmax car le box page est exact, mais ce comportement ne doit pas être généralisé à un autre index ou à un bound moins fort.

## 5. Thermodynamique : l’erreur est structurelle, pas un bruit de mesure

Au baseline, l’approximation par centroïde donne `dF=0.31497`, `dE=0.7825723`, `dS=2.195085`. Le calcul instrumenté ajoute un reweighting exact des bits libres de chaque bloc, sans modifier la sélection XPv4 : son erreur sur `F` est `dF_exact_rw=1.446e-07` au voisinage de la précision flottante.

Pour `beta>0`, on peut l’expliquer par Jensen : `b exp(beta <s>_B) <= sum_{k in B} exp(beta s_k)`. Le centroid/MF sous-estime donc `Z`, et fournit une borne supérieure de `F`. Inversement le bound `UB` fournit une borne supérieure de `Z` et une borne inférieure de `F`. Le build instrumenté confirme sur le balayage positif que `F_lo <= F_exact <= F_MF`.

| beta | erreur `dF` MF | erreur reweighting exact | chunks ouverts |
|---:|---:|---:|---:|
| 0.5 | 1.68339 | 3.43e-09 | 7 |
| 1 | 1.76448 | 4.14e-08 | 7 |
| 2 | 0.31497 | 1.45e-07 | 7 |
| 3 | 0.0601109 | 1.54e-07 | 7 |
| 5 | 0.00294802 | 1.32e-07 | 7 |
| 10 | 3.5114e-06 | 1.44e-07 | 7 |
| 20 | 1.48886e-07 | 1.49e-07 | 7 |
| 50 | 1.49012e-07 | 1.49e-07 | 7 |
| 100 | 1.49012e-07 | 1.49e-07 | 7 |

Sur les 13 valeurs positives testées, les argmax analytiques ont tous été retrouvés ; `max(dF_MF)=1.764483` alors que `max(dF_exact_rw)=1.537e-07`. La thermodynamique originale doit donc être présentée comme **approximate**, jamais comme une certification exacte.

## 6. Campagne multi-graines

`64` graines réellement distinctes ont été testées après réduction modulo `2^64` : **64/64** hits analytiques et aucun retour non-zéro. Ces runs avaient `VERIFY=0` pour tenir la durée ; ils ne constituent donc pas une campagne de validation exhaustive des bounds. Distribution :

| mesure | min | médiane | moyenne | max |
|---|---:|---:|---:|---:|
| `dF` MF | 0.12869 | 0.299208 | 0.304533 | 0.526143 |
| `dE` MF | 0.255021 | 0.625694 | 0.631573 | 1.08448 |
| `dS` MF | 0.767422 | 1.8256 | 1.87221 | 3.22125 |
| chunks ouverts | 5 | 11.5 | 12.2656 | 23 |
| états scannés | 80 | 184 | 196.25 | 368 |

Les seeds sont surtout utiles pour montrer que l’erreur thermodynamique varie avec le spectre de `h`, alors que l’argmax reste trivialement déterminé bit par bit.

## 7. Marges, géométrie et modes

### Marges `DP/DC`

Le balayage contient 63 couples non négatifs et 8 cas adversariaux. Tous les cas ont gardé `hit_analytic=1` dans ce build ; les marges négatives ont cependant ouvert zéro chunk et rendu la partie MF très mauvaise, ce qui illustre le risque.

| `DP` | `DC` | chunks ouverts | états scannés | `dF_MF` |
|---:|---:|---:|---:|---:|
| 0 | 0 | 1 | 16 | 0.758627 |
| 2 | 1 | 7 | 112 | 0.31497 |
| 2 | 2 | 36 | 576 | 0.109004 |
| 2 | 4 | 175 | 2800 | 0.0520769 |
| 2 | 8 | 336 | 5376 | 0.0503544 |
| -1 | 1 | 0 | 0 | 4.55927 |
| 2 | -1 | 0 | 0 | 3.25795 |

Plus de marge signifie plus de blocs ouverts et une meilleure intégration thermodynamique. Pour la recherche seule, `DP=DC=0` suffit presque à isoler le chunk du maximum ; pour une thermodynamique fidèle, il faut ouvrir davantage ou remplacer le reweighting.

### Taille des blocs et top-K

Les variantes `PAGE∈{64,256,1024,4096}`, `CHUNK∈{4,16,64,256}` et `TOPK∈{1,2,4,8,16,64}` ont toutes retrouvé l’argmax et n’ont produit aucune violation dans les exécutions instrumentées. Le nombre de chunks ouverts est resté entre 1 et 7 dans les géométries testées avec les marges par défaut ; le coût de présélection augmente avec le nombre de pages.

### Spectres synthétiques

Pour `HMODE=zero`, tous les scores sont égaux : le test strict `<` ne peut rien élaguer et ouvre 65 536 chunks, comme il doit. `const`/`bimodal` se prêtent à un élagage très agressif ; `onehot` et `expdecay` laissent davantage de dégénérescences et ouvrent presque tout. Le pruning dépend donc fortement de la structure de `h`, pas seulement de `NQ`.

## 8. Mise à l’échelle et compilation

### Nombre de qubits

| NQ | build+index (ms) | XPv4 (ms) | RSS (KiB) |
|---:|---:|---:|---:|
| 8 | 0.157 | 0.266 | 14712 |
| 10 | 0.466 | 0.286 | 14712 |
| 12 | 1.469 | 0.299 | 14712 |
| 14 | 6.159 | 0.337 | 14712 |
| 16 | 23.831 | 0.715 | 14712 |
| 18 | 101.650 | 0.849 | 47796 |
| 20 | 448.830 | 3.289 | 185236 |
| 22 | 1808.582 | 9.397 | 736016 |

Le build suit la croissance exponentielle de `2^NQ` : de 0,157 ms à NQ=8 à 1 809 ms à NQ=22 dans ce test. La mémoire allouée au baseline vaut exactement : `K=128 MiB`, pages=3,016 MiB, chunks=48,25 MiB, soit **179,27 MiB** avant allocator/binaire ; RSS observé est autour de 181 MiB. À NQ=22, l’empreinte calculée dépasse 717 MiB.

### Dimension D

| D | build+index (ms) | XPv4 (ms) | RSS (KiB) |
|---:|---:|---:|---:|
| 20 | 61.979 | 0.466 | 30640 |
| 32 | 98.982 | 0.616 | 48204 |
| 64 | 190.155 | 1.089 | 93716 |
| 128 | 432.027 | 2.773 | 185336 |
| 256 | 941.168 | 5.943 | 368916 |

D ne porte aucune information supplémentaire : les dimensions 20..D−1 sont nulles. Elles multiplient pourtant les boucles, les structures `Block` et la mémoire presque linéairement.

### Compilateur

| flags | build ms | brute ms | XPv4 ms |
|---|---:|---:|---:|
| `O0` | 2186.1 | 739.8 | 6.4 |
| `O2` | 750.2 | 287.8 | 2.6 |
| `O3` | 751.6 | 280.0 | 2.5 |
| `O3_native` | 432.1 | 300.5 | 2.4 |
| `Ofast` | 155.8 | 58.7 | 0.8 |
| `ffast_math` | 151.7 | 59.1 | 0.8 |
| `no_fma` | 443.8 | 304.5 | 2.7 |
| `lto` | 429.2 | 293.6 | 2.4 |
| `generic` | 794.8 | 285.3 | 2.6 |

`-Ofast`/`-ffast-math` ont donné un run beaucoup plus rapide sur cette machine, avec le même argument et les mêmes valeurs affichées, mais relâchent les garanties IEEE et peuvent changer les bounds/arrondis. Pour une référence reproductible, conserver `-O3 -march=native` et ne présenter `Ofast` que comme variante de benchmark.

## 9. Robustesse numérique et entrées limites

Les variables d’environnement sont lues avec `atof` sans validation. Expériences ciblées :

- `BETA=0` ou `BETA=abc` : sortie avec `F=-inf`/`nan`, mais **exit 0** ;
- `BETA<0` : le ground state est encore trouvé, mais le calcul XPv4 centré sur le maximum et le MF ne constitue pas une thermodynamique anti-ferromagnétique correcte ; à `beta=-20` le brute force produit déjà `inf/nan` ;
- `DP=DC=-1` : tous les blocs peuvent être élagués après le prescan ; le résultat actuel reste correct sur l’hypercube testé, mais la marge négative n’est pas une garantie algorithmique ;
- `DP=DC=1e30` : tout est ouvert ; le XPv4 monte à environ 164 ms, ce qui montre le coût de l’ablation du pruning.

Le stress `HSCALE={10^-9,…,10^9}` garde zéro violation dans le chemin FP32 du laboratoire. En revanche, la vérification auxiliaire mixte FP64 signale `bound_viol_f64={545,12561,29152}` pour `hscale={10^3,10^6,10^9}` : le terme boule peut perdre de la marge par annulation/arrondi à très grande échelle. Il faut utiliser des bounds outward-rounded ou des échelles normalisées si l’outil doit accepter des coefficients arbitraires.

## 10. Sanitizers et reproductibilité

Le build original avec `-fsanitize=address,undefined` a terminé sans rapport ASan/UBSan sur le baseline. Le laboratoire sanitizer (NQ=12, beta=2, beta=0, HMODE=zero) a également terminé sans rapport. Cela ne remplace pas une preuve, mais aucun dépassement/UB n’a été observé dans les cas exercés.

Le mode `run.sh` était `100644` et échouait directement avec exit 126 ; il a été rendu exécutable et `./run.sh` fonctionne maintenant. Le script d’expériences conserve le correctif modulo `2^64` pour garantir de vraies graines distinctes.

## 11. Ce que je recommande

### Si le but est ce modèle diagonal précis

1. Supprimer l’énumération de `K`, l’index et les `2^20` scores pour le chemin de production ; calculer `arg`, `E_gs`, `F`, `<E>`, `S` directement en `O(NQ)`.
2. Garder `tools/oracle.py` comme oracle de non-régression.
3. Ajouter une validation stricte : `isfinite(beta)`, `beta>0` pour la thermodynamique, `DP>=0`, `DC>=0`, tailles qui divisent `N_TOK`, et message d’erreur avec exit non nul.
4. Si l’index est conservé pour des requêtes multiples, le construire une seule fois et réutiliser `K`/les blocs ; documenter le coût amorti plutôt que le coût d’un lancement unique.

### Si le but est une vraie démo XPv4 générique

1. Remplacer l’instance séparable par un score non factorisable (couplages, contraintes ou embedding non-hypercubique), sinon le pruning ne démontre pas une difficulté physique réelle.
2. Conserver le brute force seulement pour de petites tailles et publier des métriques : taux de pruning, temps de construction, temps de requête, largeur de bracket `F_hi-F_lo`, et erreur thermodynamique.
3. Séparer les modes `GROUND_CERTIFIED`, `THERMO_APPROX` et `THERMO_CERTIFIED`; ne pas mélanger hit exact et approximation Gibbs dans un même chiffre.
4. Calculer le box bound directement pour cette hiérarchie ; supprimer le ball bound redondant ou le garder comme test de cohérence numérique clairement identifié.

## 12. Fichiers produits

- `tools/oracle.py` : oracle analytique indépendant ;
- `experiments/xp_lab.c` : build instrumenté et paramétrable ;
- `tools/run_experiments.py` : matrice reproductible ;
- `tools/analyze_results.py` : génération de ce rapport, du résumé JSON et du SVG ;
- `results/all.jsonl` : 250 exécutions ; `results/*.csv` : extractions par campagne ;
- `results/plots.svg` : graphiques sans dépendance NumPy/Matplotlib ;
- `results/analysis.html` : version navigable du résumé ;
- `results/targeted_beta.jsonl` et `results/targeted_negative.jsonl` : cas limites ciblés.

Commandes minimales de reproduction :

```bash
python3 tools/oracle.py --check-bounds
make clean && make
./run.sh
python3 tools/run_experiments.py --group baseline beta margins
python3 tools/analyze_results.py
```
