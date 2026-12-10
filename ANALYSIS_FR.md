# Audit expérimental complet — XPv4 D=128 / hypercube à 20 qubits

> **Verdict court.** Le chemin XPv4 retrouve exactement le ground state sur l’instance et les campagnes testées, en ouvrant seulement une poignée de chunks. En revanche, le programme ne calcule pas une thermodynamique exacte : son reweighting par centroïde est une approximation mesurable. Et, pour ce cas particulier, le Hamiltonien diagonal est séparable ; un calcul fermé en `O(NQ)` est à la fois exact et beaucoup plus simple que l’énumération de `2^20` états.

Rapport généré à partir de `results/all.jsonl` (255 exécutions enregistrées), de deux campagnes ciblées et du code source actuel. Les temps dépendent de la machine ; les égalités d’arguments, les violations de bornes et les valeurs analytiques sont les résultats importants. Les 4 retours non nuls de la campagne sont des rejets d’entrées invalides attendus.

### Trois niveaux à ne pas confondre

1. **Démonstration analytique** : `ALGORITHM=exact` exploite la séparabilité du Hamiltonien diagonal et résout uniquement ce modèle en `O(NQ)`.
2. **Benchmark XPv4** : le chemin `ALGORITHM=xpv4` et l’index réutilisable certifient les argmax lorsque leurs bounds admissibles sont valides ; la thermodynamique par blocs reste une approximation sauf bracket explicitement certifié.
3. **Capacité générale** : l’expérience Ising ajoute des couplages `J_ij` et montre une capacité sur une famille non factorisable, mais quelques instances synthétiques ne démontrent ni une supériorité universelle ni une capacité de résolution quantique générale.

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
| build + index | **400.2 ms** | génération de `K`, pages et chunks |
| brute force FP32 | **289.35 ms** | référence exhaustive |
| XPv4 après index | **2.4 ms** | recherche + reweighting des blocs |

Résultat par défaut : `arg=42278`, `E_gs=-20.08964`, `F=-20.97158`, `<E>=-18.73175`, `S=4.47965`, `chunks=7/65536 (0,011 %)`, `bounds=0`. La recherche XPv4 seule est environ **121×** plus rapide que la boucle brute, mais un lancement unique reste dominé par les **~400 ms** de construction : l’XPv4 n’est pas un gain end-to-end si l’index doit être reconstruit à chaque requête.

## 4. Breakthrough : chemin analytique exact sans index

Le code C expose désormais `ALGORITHM=exact` ou `--exact`. Pour cette instance diagonale séparable, il calcule `arg`, `E_gs`, `F`, `<E>` et `S` en `O(NQ)`, sans créer `K`, sans construire les 4 096 pages et sans allouer les ~180 MiB de l’index.

```bash
ALGORITHM=exact ./xp_quantum_d128
# ou
./xp_quantum_d128 --exact
```

La sortie baseline est identique à l’oracle Python à la précision affichée. Les runs de breakthrough sont enregistrés dans `results/breakthrough.csv`. Le temps de formule est inférieur à la résolution utile de certains chronomètres ; le gain principal est surtout l’absence de mémoire et de construction exponentielle.

| scénario | beta | arg | temps formule (ms) | wall (s) |
|---|---:|---:|---:|---:|
| default | 2 | 42278 | 0.032 | 0.001386 |
| seed=1 | 2 | 24468 | 0.026 | 0.001256 |
| seed=2 beta=0.5 | 0.5 | 787074 | 0.021 | 0.001204 |
| seed=3 beta=10 | 10 | 228762 | 0.021 | 0.001197 |
| seed=max | 2 | 379253 | 0.023 | 0.001205 |

Ce mode ne remplace pas le benchmark XPv4 : `ALGORITHM=xpv4` reste le chemin de démonstration et de recherche par bornes.

## 5. V2 : index réutilisable et amortissement multi-requêtes

`include/xp_index.h` / `src/xp_index.c` extraient une API immutable : construction une fois, copie des vecteurs, puis `xp_index_query` pour une suite de vecteurs `q`. Le benchmark ne mélange pas les coûts : `build_ms` est payé une fois, `query_*` est mesuré par requête, et `amortized_mean_ms` ajoute `build_ms/queries`.

Sur le JSON enregistré : **64** requêtes, construction **149.7377 ms**, moyenne requête **0.504427 ms**, médiane **0.497448 ms**, moyenne amortie **2.844079 ms**, mémoire logique **30.62505 MiB**, certification **64/64** et hits **64/64**.

La référence brute est mesurée sur 4 requêtes : **15.97584 ms/requête**. Le point mort estimé est **9.678348 requêtes** lorsque le coût brut par requête est supérieur au coût indexé ; il s’agit d’une extrapolation de benchmark, pas d’une garantie de performance.

La validation ici porte sur l’hypercube diagonal où `analytic_arg` est connu. L’API est générale pour des vecteurs `int8`, mais ce benchmark ne démontre pas à lui seul l’efficacité sur tous les ensembles de vecteurs ou fonctions de score.

## 6. Breakthrough scientifique : instance Ising non séparable

`experiments/ising_lab.c` ajoute une instance où la solution ne se factorise plus : `E(z)=sum_i h_i z_i + sum_{i<j} J_ij z_i z_j`. Les coefficients de couplage rendent impossible le choix indépendant de chaque bit. La brute force reste utilisée comme oracle pour les tailles expérimentales, tandis que XPv4 utilise une borne intervalle admissible et fournit un bracket thermodynamique `F_lo <= F_exact <= F_hi`.

Le laboratoire ajoute une marge de roundoff calculée à partir de `FLT_EPSILON`, arrondit les upper bounds vers `+inf` et les contributions de centroïde vers `-inf`, puis indique explicitement `bounds_verified`, `ground_certified` et `thermo_certified`. Cela ne transforme pas le benchmark en preuve de précision arbitraire : les coefficients dont la plage de score déborde le `float` sont rejetés.

| cas | NQ | chunks ouverts | brute ms | XPv4 ms | build+XPv4 ms | largeur bracket |
|---|---:|---:|---:|---:|---:|---:|
| scaling nq=10 | 10 | 46 | 0.161989 | 0.230648 | 0.242142 | 0.450006 |
| scaling nq=12 | 12 | 96 | 0.928948 | 0.442114 | 0.486066 | 1.06438 |
| scaling nq=14 | 14 | 229 | 4.42671 | 0.981482 | 1.19354 | 1.02196 |
| scaling nq=16 | 16 | 145 | 22.263 | 0.948543 | 2.0872 | 2.00291 |
| scaling nq=18 | 18 | 820 | 110.864 | 4.10673 | 9.79087 | 2.14913 |
| scaling nq=20 | 20 | 2471 | 543.691 | 13.6549 | 41.3423 | 2.88294 |

Sur les 15 runs Ising : **15/15** argmax corrects, **15/15** ground states certifiés, **15/15** brackets thermodynamiques certifiés et **0** violation de borne.

Résultat marquant : à NQ=20, la brute force reste exhaustive alors que la requête XPv4 n’ouvre qu’une fraction des chunks ; le gain end-to-end dépend ensuite du coût de construction, qui doit être amorti sur plusieurs requêtes. Les temps exacts sont ceux du JSONL généré et non une constante universelle.

Les modes montrent aussi la limite honnête : un modèle `zero` ouvre tout, un modèle ferromagnétique très dégénéré ouvre presque tout, tandis qu’un modèle aléatoire ouvre une fraction des chunks. La difficulté et la qualité du bracket dépendent fortement de la structure des couplages.

## 7. Exactitude des bounds et du ground state

Sur le baseline instrumenté, les 4 096 pages et 65 536 chunks ont été vérifiés contre leurs états exacts, soit 2 097 152 comparaisons de scores au total : `bound_viol=0`, `bound_viol_f64=0`, `ball_lt_box=0`, `max_box_gap=0`. Les campagnes de modes synthétiques ont également gardé zéro violation.

Dans cette géométrie précise, chaque bloc contigu fixe les bits hauts et laisse libres les bits bas. Le box bound est donc exactement le maximum du score sur le bloc :

```text
box(B) = score(bits fixes) + sum_{i libres} |Q_i|
```

Le ball bound est redondant ici : Cauchy–Schwarz donne `sum |Q_i| <= ||Q|| sqrt(nombre_de_bits_libres)`, donc `ball >= box` (hors effets de flottants). Le `min` sélectionne toujours le box dans les expériences normales.

La certification du ground state est réelle pour les marges positives utilisées et les bounds valides. Le C de production rejette maintenant les marges négatives et les `beta` invalides. Le laboratoire conserve des cas adversariaux pour tester les limites ; avec une marge négative, la condition devient permissive dans le mauvais sens (`UB < m_best + |marge|`) et ne doit pas être utilisée en mode certifié.

## 8. Thermodynamique : l’erreur est structurelle, pas un bruit de mesure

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

## 9. Campagne multi-graines

`64` graines réellement distinctes ont été testées après réduction modulo `2^64` : **64/64** hits analytiques et aucun retour non-zéro. Ces runs avaient `VERIFY=0` pour tenir la durée ; ils ne constituent donc pas une campagne de validation exhaustive des bounds. Distribution :

| mesure | min | médiane | moyenne | max |
|---|---:|---:|---:|---:|
| `dF` MF | 0.12869 | 0.299208 | 0.304533 | 0.526143 |
| `dE` MF | 0.255021 | 0.625694 | 0.631573 | 1.08448 |
| `dS` MF | 0.767422 | 1.8256 | 1.87221 | 3.22125 |
| chunks ouverts | 5 | 11.5 | 12.2656 | 23 |
| états scannés | 80 | 184 | 196.25 | 368 |

Les seeds sont surtout utiles pour montrer que l’erreur thermodynamique varie avec le spectre de `h`, alors que l’argmax reste trivialement déterminé bit par bit.

## 10. Marges, géométrie et modes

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

## 11. Mise à l’échelle et compilation

### Nombre de qubits

| NQ | build+index (ms) | XPv4 (ms) | RSS (KiB) |
|---:|---:|---:|---:|
| 8 | 0.102 | 0.324 | 15000 |
| 10 | 0.371 | 0.279 | 15000 |
| 12 | 1.442 | 0.307 | 15000 |
| 14 | 6.408 | 0.332 | 15000 |
| 16 | 25.506 | 0.489 | 15000 |
| 18 | 103.620 | 0.862 | 47768 |
| 20 | 388.521 | 3.234 | 185256 |
| 22 | 1734.108 | 8.724 | 736040 |

Le build suit la croissance exponentielle de `2^NQ` : de 0,157 ms à NQ=8 à 1 809 ms à NQ=22 dans ce test. La mémoire allouée au baseline vaut exactement : `K=128 MiB`, pages=3,016 MiB, chunks=48,25 MiB, soit **179,27 MiB** avant allocator/binaire ; RSS observé est autour de 181 MiB. À NQ=22, l’empreinte calculée dépasse 717 MiB.

### Dimension D

| D | build+index (ms) | XPv4 (ms) | RSS (KiB) |
|---:|---:|---:|---:|
| 20 | 59.650 | 0.431 | 30604 |
| 32 | 85.863 | 0.609 | 47708 |
| 64 | 180.328 | 1.108 | 93732 |
| 128 | 388.961 | 2.484 | 185348 |
| 256 | 933.143 | 6.791 | 368896 |

D ne porte aucune information supplémentaire : les dimensions 20..D−1 sont nulles. Elles multiplient pourtant les boucles, les structures `Block` et la mémoire presque linéairement.

### Compilateur

| flags | build ms | brute ms | XPv4 ms |
|---|---:|---:|---:|
| `O0` | 2121.6 | 735.2 | 6.8 |
| `O2` | 722.3 | 276.2 | 2.3 |
| `O3` | 726.3 | 274.4 | 2.3 |
| `O3_native` | 402.8 | 287.0 | 2.9 |
| `Ofast` | 171.9 | 51.5 | 0.7 |
| `ffast_math` | 143.2 | 52.2 | 0.6 |
| `no_fma` | 461.0 | 293.8 | 2.5 |
| `lto` | 482.7 | 326.6 | 2.3 |
| `generic` | 806.2 | 294.0 | 2.6 |

`-Ofast`/`-ffast-math` ont donné un run beaucoup plus rapide sur cette machine, avec le même argument et les mêmes valeurs affichées, mais relâchent les garanties IEEE et peuvent changer les bounds/arrondis. Pour une référence reproductible, conserver `-O3 -march=native` et ne présenter `Ofast` que comme variante de benchmark.

## 12. Robustesse numérique et entrées limites

Le C de production valide désormais strictement les entrées : `BETA` fini et strictement positif, `DP/DC` finis et non négatifs, `SEED` entier non signé, et `ALGORITHM` limité à `xpv4` ou `exact`.

Les anciens cas adversariaux ont été conservés dans les résultats historiques pour documenter le défaut initial. Ils doivent maintenant échouer avec un code non nul plutôt que produire silencieusement `nan` ou un pruning non certifiable.

- `BETA=0`, `BETA=nan`, `BETA=abc` : rejet explicite ;
- `BETA<0` : rejet explicite ;
- `DP<0` ou `DC<0` : rejet explicite ;
- `DP=DC=1e30` : accepté, mais ouvre tout et sert d’ablation de performance.

Le stress `HSCALE={10^-9,…,10^9}` garde zéro violation dans le chemin FP32 du laboratoire. La vérification auxiliaire mixte FP64 signale toutefois des écarts à très grande échelle : des bounds outward-rounded ou une normalisation des coefficients seront nécessaires pour une certification flottante générale.

## 13. Sanitizers et reproductibilité

Le build original avec `-fsanitize=address,undefined` a terminé sans rapport ASan/UBSan sur le baseline. Le laboratoire sanitizer couvre également les petits cas dégénérés. Cela ne remplace pas une preuve, mais aucun dépassement/UB n’a été observé dans les cas exercés.

Le mode `run.sh` est exécutable et `./run.sh` fonctionne. Le script d’expériences conserve le correctif modulo `2^64` pour garantir de vraies graines distinctes.

## 14. Ce que je recommande

### Si le but est ce modèle diagonal précis

1. Utiliser `ALGORITHM=exact` pour ce modèle : le chemin O(NQ) évite l’index et reste exact.
2. Garder `tools/oracle.py` comme oracle de non-régression.
3. Réutiliser le chemin `ALGORITHM=xpv4` pour les benchmarks et les modèles futurs non factorisables.
4. Si l’index est conservé pour plusieurs requêtes, le construire une seule fois et réutiliser `K`/les blocs ; documenter le coût amorti plutôt que le coût d’un lancement unique.

### Si le but est une vraie démo XPv4 générique

1. Remplacer l’instance séparable par un score non factorisable (couplages, contraintes ou embedding non-hypercubique), sinon le pruning ne démontre pas une difficulté physique réelle.
2. Conserver le brute force seulement pour de petites tailles et publier des métriques : taux de pruning, temps de construction, temps de requête, largeur de bracket `F_hi-F_lo`, et erreur thermodynamique.
3. Séparer les modes `GROUND_CERTIFIED`, `THERMO_APPROX` et `THERMO_CERTIFIED`; ne pas mélanger hit exact et approximation Gibbs dans un même chiffre.
4. Calculer le box bound directement pour cette hiérarchie ; supprimer le ball bound redondant ou le garder comme test de cohérence numérique clairement identifié.

## 15. Fichiers produits

- `tools/oracle.py` : oracle analytique indépendant ;
- `experiments/xp_lab.c` : build instrumenté et paramétrable ;
- `tools/run_experiments.py` : matrice reproductible ;
- `tools/run_targeted.py` : reproduction des cas limites ciblés ;
- `tools/run_ising_experiments.py` : matrice Ising et exports JSONL/CSV ;
- `tools/analyze_results.py` : génération de ce rapport, du résumé JSON et du SVG ;
- `include/xp_index.h` / `src/xp_index.c` : API d’index immutable réutilisable ;
- `examples/multiqueue_bench.c` : coûts build/requête/amortissement/mémoire en JSON ;
- `experiments/ising_lab.c` : modèle non séparable, ground state exhaustif et bracket certifié ;
- `tests/test_project.py` / `tests/test_index.c` : contrats et cas adversariaux ; `.github/workflows/ci.yml` : CI build/sanitize/oracle ;
- `results/all.jsonl` : 255 exécutions historiques ; `results/*.csv` : extractions par campagne ;
- `results/multiquery.json`, `results/ising.jsonl`, `results/ising.csv` : sorties V2 reproductibles ;
- `results/breakthrough.csv` : mesures du chemin exact sans index ;
- `results/plots.svg` : graphiques sans dépendance NumPy/Matplotlib ;
- `results/analysis.html` : version navigable du résumé ;
- `results/targeted_beta.jsonl` et `results/targeted_negative.jsonl` : cas limites ciblés.

Commandes minimales de reproduction :

```bash
python3 tools/oracle.py --check-bounds --full-bounds
make clean && make check
make multiquery
make ising
python3 tools/run_ising_experiments.py --quick
python3 tools/analyze_results.py
make dashboard
make sanitize
```
