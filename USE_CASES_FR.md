# XPv4 D=128 — catalogue de cas d’usage

> **Objet de l’artefact :** transformer le prototype en quelque chose de lisible et actionnable : ce que le projet sait faire aujourd’hui, ce qu’on peut démontrer, ce qu’il ne faut pas lui faire dire, et quelles extensions ont le meilleur retour sur effort.

Date de l’audit : 10 décembre 2026
Référence expérimentale : `ANALYSIS_FR.md`, `results/all.jsonl`

---

## 0. Résumé en une phrase

Le projet est un **moteur de recherche branch-and-bound sur une hiérarchie de blocs d’un hypercube**, capable de retrouver rapidement le meilleur vecteur binaire pour un score linéaire, avec des bornes vérifiables ; l’instance actuelle est toutefois suffisamment simple pour que son ground state et sa thermodynamique se calculent directement en forme fermée.

## 1. Carte de maturité

| Cas d’usage | Ce que l’on obtient | État actuel | Verdict |
|---|---|---:|---|
| UC-01 — trouver l’état fondamental | `argmax <Q,K>` / énergie minimale | XPv4 + chemin exact O(NQ) | **Prêt pour démo/recherche** |
| UC-02 — comparer pruning et brute force | temps, taux de pruning, violations | Instrumenté | **Prêt pour benchmark** |
| UC-03 — auditer une borne admissible | aucune borne ne doit sous-estimer le maximum | Vérifié sur l’instance | **Prêt pour test de régression** |
| UC-04 — servir plusieurs requêtes `Q` | réutiliser l’index `K`/blocs | Architecture plausible, API absente | **Extension prioritaire** |
| UC-05 — calculer une thermodynamique exacte | `F`, `<E>`, `S` | Exact par oracle factorisé pour ce modèle | **Prêt uniquement pour ce modèle** |
| UC-06 — estimer une thermodynamique par pruning | estimation rapide sur blocs élagués | Disponible, erreur mesurée | **Expérimental / approximatif** |
| UC-07 — enseigner branch-and-bound et géométrie | visualisation des bornes et blocs | Très bon support pédagogique | **Prêt pour atelier** |
| UC-08 — benchmark de compilation/mémoire | scaling `NQ`, `D`, flags | Campagne automatisée | **Prêt pour CI/recherche** |
| UC-09 — optimiser un problème quantique réel | molécules, hardware, VQE, QAOA | Non démontré | **Ne pas revendiquer** |
| UC-10 — problème combinatoire générique | couplages, contraintes, score non linéaire | Nécessite une nouvelle instance | **Roadmap** |

### Légende

- **Prêt** : on peut le lancer avec le dépôt actuel et produire une mesure reproductible.
- **Expérimental** : cela fonctionne, mais le résultat ou l’hypothèse doit être clairement qualifié.
- **Roadmap** : l’architecture suggère le cas d’usage, mais l’implémentation actuelle ne le couvre pas encore.

---

## 2. Ce que le projet manipule réellement

### Entrées

- `NQ=20` bits/qubits, donc `2^20 = 1 048 576` états ;
- dimension de stockage `D=128`, avec seulement les 20 premières dimensions actives ;
- coefficients gaussiens `h_i` générés de manière déterministe ;
- `Q_i=-h_i` ;
- variables d’environnement de l’exécutable original :
  - `BETA` : inverse de température ;
  - `DP` : marge d’élagage des pages ;
  - `DC` : marge d’élagage des chunks.

### Pipeline

```text
h / Q
  │
  ├── génération de K_k : 2^20 sommets ±1
  │
  ├── indexation :
  │     ├── 4 096 pages de 256 états
  │     └── 65 536 chunks de 16 états
  │
  ├── bornes par bloc : box et boule
  │
  ├── présélection des 8 pages au meilleur UB
  │
  ├── recherche exacte dans les blocs ouverts
  │
  └── résultat : argmax, énergie, statistiques de pruning,
                estimation Gibbs par centroïde
```

Dans le layout actuel, un bloc contigu fixe les bits hauts et laisse libres les bits bas. La borne boîte vaut donc directement :

```text
UB_box(B) = score(bits fixes) + somme des |Q_i| des bits libres
```

Elle est égale au maximum exact du score dans le bloc. Le test expérimental a trouvé zéro violation sur les pages et chunks du baseline.

---

# 3. Catalogue détaillé

## UC-01 — Trouver rapidement l’état fondamental

### Besoin

Pour un Hamiltonien diagonal `H = somme h_i Z_i`, trouver l’état `k` d’énergie minimale sans parcourir naïvement tous les états.

### Démonstration actuelle

```bash
make
./run.sh                         # benchmark XPv4
./xp_quantum_d128 --exact       # chemin exact O(NQ)
```

Sortie attendue, à l’arrondi près pour le benchmark XPv4 :

```text
arg=42278
E_gs=-20.08964
hits=1/1
chunks 7/65536 (0.011%)
bounds 0 viol
```

### Ce que cela prouve

- l’algorithme XPv4 retrouve le même argument que la référence brute force ;
- le pruning ouvre une fraction minuscule des chunks ;
- les bornes n’ont pas écarté le maximum sur l’instance testée.

### Ce que cela ne prouve pas

Cela ne prouve pas que XPv4 est nécessaire pour ce Hamiltonien : ici le ground state se déduit bit par bit, en `O(NQ)`, par le signe de chaque `h_i`.

### KPI

- `hit = 1` contre l’oracle indépendant ;
- nombre de chunks ouverts ;
- temps de requête hors construction ;
- zéro violation de borne ;
- comportement sur les dégénérescences.

### Extension utile

Remplacer l’instance séparable par un score avec couplages ou contraintes. Ce sera le vrai test de valeur de la recherche par blocs.

---

## UC-01 bis — Chemin analytique exact et sans index

### Breakthrough

Pour le modèle actuel, le projet expose maintenant :

```bash
./xp_quantum_d128 --exact
# équivalent : ALGORITHM=exact ./xp_quantum_d128
```

Ce chemin :

- calcule le ground state et `F`, `<E>`, `S` exactement ;
- coûte `O(NQ)` ;
- ne construit pas les `2^20` vecteurs `K` ;
- n’alloue pas les ~180 MiB de l’index ;
- sert de référence de production pour le modèle diagonal séparable.

Sur le baseline, il donne les mêmes valeurs que l’oracle Python et mesure environ `0,018 ms` de calcul interne, contre environ `386 ms` pour la construction XPv4. Le temps exact dépend de la résolution du chronomètre ; le résultat important est l’élimination de l’allocation et du coût exponentiel.

### Positionnement

Ce chemin ne rend pas XPv4 inutile : il rend explicite la différence entre :

1. le solveur exact spécialisé du modèle actuel ;
2. le benchmark XPv4 ;
3. le futur solveur de problèmes non factorisables.

---

## UC-02 — Comparer brute force, XPv4 et oracle analytique

### Besoin

Répondre proprement à la question : « le pruning accélère-t-il réellement la recherche, et à quel prix ? »

### Commandes

```bash
python3 tools/oracle.py --check-bounds
make clean && make
./run.sh
python3 tools/run_experiments.py --group baseline beta margins
python3 tools/analyze_results.py
```

### Résultats observés

Sur le sandbox :

| Méthode | Temps typique |
|---|---:|
| construction + index | ~386 ms médiane dans les runs originaux |
| brute force FP32 | ~276 ms |
| recherche XPv4 après index | ~2,35 ms |
| oracle fermé | `O(NQ)`, sans énumération des états |

### Lecture correcte

- **requête seule** : XPv4 est environ 118 fois plus rapide que la boucle brute ;
- **lancement complet** : la construction de l’index domine et annule le gain si l’index n’est pas réutilisé ;
- **modèle actuel** : l’oracle analytique est encore beaucoup plus pertinent que les deux approches énumératives.

### Bon cas d’usage

Benchmark académique de structures de données, bornes et amortissement multi-requêtes.

### Mauvais cas d’usage

Présenter le chiffre « 118× » comme une accélération end-to-end universelle.

---

## UC-03 — Auditer une borne supérieure admissible

### Besoin

Vérifier qu’un bloc peut être élagué sans perdre le meilleur état.

### Test automatisé

```bash
python3 tools/oracle.py --check-bounds
```

Le build de laboratoire instrumenté ajoute une vérification exhaustive :

```bash
gcc -O3 -march=native -std=gnu11 -Wall -Wextra \
  experiments/xp_lab.c -o build/xp_lab -lm
VERIFY=1 NOBRUTE=0 ./build/xp_lab
```

### Résultats actuels

- 4 096 pages vérifiées ;
- 65 536 chunks vérifiés ;
- `bound_viol = 0` ;
- `bound_viol_f64 = 0` sur le baseline ;
- `max_box_gap = 0` ;
- `ball_lt_box = 0`.

### Utilité

Ce cas d’usage est intéressant même si le problème est simplifié : il fournit un banc de test pour une future hiérarchie de vecteurs plus générale.

### Risques

- les marges négatives ne doivent pas être acceptées en mode certifié ;
- les grandes échelles de `h` peuvent réduire la marge numérique ;
- le laboratoire autorise encore des valeurs adversariales pour les tests, mais le C de production les rejette.

### Critère de mise en production — implémenté dans le C de production

Retourner une erreur explicite si :

```text
!isfinite(beta) || beta <= 0
!isfinite(DP)   || DP < 0
!isfinite(DC)   || DC < 0
```

---

## UC-04 — Réutiliser l’index pour de nombreuses requêtes

### Besoin

Construire les vecteurs `K` et les blocs une fois, puis interroger l’index avec plusieurs vecteurs `Q`.

### Pourquoi c’est le meilleur cas d’usage produit

Le coût actuel de construction est d’environ 386 ms, alors qu’une requête XPv4 prend environ 2,35 ms. Le seuil d’amortissement approximatif face à une brute force est donc très bas : après quelques requêtes, l’index peut devenir utile, surtout si `K` et les blocs sont persistés.

### État actuel

L’index est construit dans `main()` et n’existe que pendant le processus. Il n’y a pas encore :

- de format de sauvegarde ;
- d’API `build_index()` / `query(Q)` ;
- de séparation nette entre données statiques et requête ;
- de batch de vecteurs `Q` ;
- de gestion de cache ou de mémoire mappée.

### Design proposé

```c
Index *xp_build(const int8_t *K, size_t n, int d,
                unsigned page, unsigned chunk);
Result xp_query(const Index *index, const float *Q,
                float dp, float dc);
void xp_free(Index *index);
```

### Format d’un résultat

```text
arg
score_max
energy_min
pages_seen
chunks_open
states_scanned
bound_violations
query_ms
certified_ground_state
```

### Démo future

Générer 100 vecteurs `Q`, comparer :

1. brute force répétée ;
2. XPv4 avec index reconstruit à chaque fois ;
3. XPv4 avec index réutilisé.

C’est l’expérience qui permettra de défendre un vrai gain end-to-end.

---

## UC-05 — Calculer exactement la thermodynamique du modèle diagonal

### Besoin

Obtenir `F`, `<E>` et `S` sans approximation.

### Commande

```bash
python3 tools/oracle.py --beta 2 --json
```

### Formules

```text
Z(beta) = produit_i 2 cosh(beta h_i)
F       = -log(Z) / beta
<E>     = -somme_i h_i tanh(beta h_i)
S       = beta * (<E> - F)
```

### Résultat baseline

```text
F  = -20.9715788007
<E> = -18.7317523408
S  = 4.47965291982
```

### Pourquoi ce cas est important

Il sert d’oracle de référence et montre une limite conceptuelle du projet : pour l’instance actuelle, énumérer `2^20` états n’est pas nécessaire.

### Règle de communication

Dire :

> « l’oracle factorisé est exact pour le Hamiltonien diagonal indépendant actuel »

Ne pas dire :

> « XPv4 calcule exactement la thermodynamique générale ».

---

## UC-06 — Estimer la thermodynamique par reweighting de blocs

### Besoin

Approcher la fonction de partition sans ouvrir tous les états.

### Méthode actuelle

Pour un bloc élagué de taille `B`, le code original remplace les scores du bloc par le score au centroïde :

```text
Z_bloc ≈ B * exp(beta * <score>_bloc)
```

C’est une approximation mean-field.

### Résultat baseline

```text
dF = 0.314970
dE = 0.782572
dS = 2.195084
```

### Amélioration testée dans `experiments/xp_lab.c`

Pour cette hypercube, les bits libres se factorisent. On peut donc remplacer le centroïde par une somme exacte sur les bits libres, sans ouvrir chaque état :

```text
Z_bloc = exp(beta * score_bits_fixes)
         * produit_i_libre 2 cosh(beta * Q_i)
```

Cette variante donne une erreur `dF` d’environ `1.4e-7` au baseline, c’est-à-dire la précision numérique du calcul instrumenté.

### Décision

- modèle actuel : utiliser l’oracle ou le reweighting factorisé ;
- modèle générique : conserver un bracket `F_lo <= F <= F_hi` et publier explicitement l’erreur ;
- ne jamais convertir une estimation MF en valeur « exacte ».

---

## UC-07 — Support pédagogique et visualisation

### Public

- cours d’algorithmique ;
- optimisation combinatoire ;
- géométrie convexe ;
- introduction au branch-and-bound ;
- comparaison exactitude / approximation ;
- vulgarisation de l’idée « index coûteux, requête rapide ».

### Déroulé d’atelier de 30 minutes

1. lancer `./run.sh` ;
2. observer `1 048 576` états contre `7` chunks ouverts ;
3. lancer `BETA=5 ./xp_quantum_d128` ;
4. expliquer pourquoi le ground state reste exact mais `F`, `<E>`, `S` ne le sont pas ;
5. lancer `python3 tools/oracle.py --check-bounds` ;
6. modifier `DP` et `DC` ;
7. comparer le coût de plus de chunks ouverts ;
8. terminer par la limite : le modèle est séparable.

### Message pédagogique central

```text
Une borne admissible peut certifier un optimum sans visiter tous les états.
Mais accélérer l’optimisation ne rend pas automatiquement une statistique
thermodynamique exacte.
```

### Artefacts utiles

- `results/plots.svg` ;
- `results/analysis.html` ;
- `ANALYSIS_FR.md` ;
- `results/margins.csv` ;
- `results/beta.csv`.

---

## UC-08 — Régression scientifique et benchmark CI

### Besoin

Détecter automatiquement une régression de correction, de performance ou de mémoire.

### Suite minimale recommandée

À chaque modification du C :

```bash
python3 tools/oracle.py --check-bounds
make clean && make
./run.sh
```

Puis vérifier :

```text
arg == 42278
bounds == 0 viol
F_exact / E_exact / S_exact inchangés à la tolérance prévue
```

### Suite étendue

```bash
python3 tools/run_experiments.py --group baseline seeds beta margins
python3 tools/analyze_results.py
```

### Seuils possibles

| Métrique | Seuil de régression proposé |
|---|---:|
| erreur ground state | 0 mauvais argument |
| violations de bounds | 0 |
| dérive de `F_exact_rw` | `< 1e-5` sur baseline |
| chunks ouverts | alerte si `> 10×` baseline |
| mémoire baseline | alerte si `> 220 MiB` RSS |
| temps build | alerte si `> 2×` médiane historique |

Les seuils de temps doivent être adaptés à la machine CI ; les seuils de correction sont indépendants de la machine.

---

## UC-09 — Ce que le projet n’est pas encore

### Pas encore un simulateur quantique général

Il n’y a pas de matrice d’état, de portes quantiques, de mesure, de bruit ni de circuit.

### Pas encore un solveur moléculaire

Le Hamiltonien actuel est diagonal, sans intégrales électroniques, sans ansatz, sans VQE et sans mapping chimique.

### Pas encore une preuve de performance sur hardware quantique

Les mesures sont CPU, sur une instance synthétique, avec zero-padding de dimension 128.

### Pas encore un solveur combinatoire générique

Les bornes sont très favorables à l’hypercube actuel. Il faut tester des données non structurées et des scores couplés.

### Pas encore une thermodynamique exacte générique

L’approximation par centroïde est utile pour expérimenter, mais elle n’est pas une identité mathématique générale.

---

# 4. Scénarios utilisateurs

## Scénario A — Chercheur en optimisation

**Question :** « Mon bound élimine-t-il vraiment des sous-problèmes sans perdre l’optimum ? »

**Parcours :**

1. remplace ou génère un petit jeu de vecteurs ;
2. compile `experiments/xp_lab.c` ;
3. active `VERIFY=1` ;
4. compare `hit_analytic`, `bound_viol`, `states_scanned` ;
5. augmente la taille jusqu’à rendre l’oracle brute force impossible.

**Succès :** zéro violation, résultat identique sur les tailles vérifiables, taux de pruning documenté.

**Extension nécessaire :** permettre d’injecter `K` et `Q` depuis un fichier au lieu de générer uniquement l’hypercube.

---

## Scénario B — Ingénieur qui reçoit beaucoup de requêtes

**Question :** « Puis-je amortir le coût de construction ? »

**Parcours cible :**

1. construire l’index une fois ;
2. envoyer 1, 10, 100 puis 10 000 vecteurs `Q` ;
3. mesurer le temps total et le temps par requête ;
4. comparer avec une brute force vectorisée ;
5. choisir le seuil d’utilisation.

**Succès :** le coût amorti par requête baisse réellement et les résultats restent certifiés.

**État :** cas d’usage prioritaire, mais API à extraire du `main()`.

---

## Scénario C — Enseignant

**Question :** « Comment montrer concrètement qu’une borne peut économiser des calculs ? »

**Parcours :**

```bash
./run.sh
DP=0 DC=0 ./xp_quantum_d128
DP=4 DC=4 ./xp_quantum_d128
python3 tools/oracle.py --check-bounds
```

**Succès :** les étudiants relient marge, chunks ouverts, temps et erreur thermodynamique.

**Message à retenir :** l’exactitude du maximum et l’exactitude de la distribution de Gibbs sont deux problèmes différents.

---

## Scénario D — Mainteneur du dépôt

**Question :** « Une modification a-t-elle cassé le résultat ou seulement changé les performances ? »

**Parcours :**

```bash
python3 tools/oracle.py --check-bounds
make clean && make
./run.sh
python3 tools/run_experiments.py --group baseline sanitize
python3 tools/analyze_results.py
```

**Succès :** rapport lisible, données JSONL conservées, différence explicable.

---

# 5. Matrice de décision rapide

| Si votre besoin est… | Utilisez… | Ne faites pas… |
|---|---|---|
| connaître le ground state de l’instance actuelle | `tools/oracle.py` | payer 180 MiB pour une formule triviale |
| montrer le pruning | `./run.sh` et `experiments/xp_lab.c` | conclure à une accélération générale |
| obtenir la thermodynamique actuelle exacte | oracle factorisé | utiliser `F` MF de l’exécutable comme vérité |
| auditer des bounds | `VERIFY=1` + brute force sur petite taille | tester uniquement un `hit=1` |
| répondre à beaucoup de `Q` | extraire un index persistant | reconstruire l’index à chaque requête |
| viser un problème générique | écrire une nouvelle instance non séparable | extrapoler depuis le seul hypercube |
| faire une démo pédagogique | `ANALYSIS_FR.md` + `results/plots.svg` | cacher les limites du modèle |

---

# 6. Feuille de route proposée

## P0 — Stabiliser le prototype

- [x] valider toutes les variables d’environnement du C de production ;
- [x] imposer `beta > 0` pour les sorties thermodynamiques ;
- [x] documenter `DP >= 0` et `DC >= 0` ;
- [x] distinguer `ALGORITHM=exact` et `ALGORITHM=xpv4` ;
- [x] garder l’oracle et les smoke tests dans la CI.

## P1 — Rendre l’index réutilisable

- extraire `build_index()` et `query()` ;
- ajouter batch de vecteurs `Q` ;
- mesurer le break-even build amorti ;
- ajouter un format binaire versionné ou `mmap` ;
- exposer le taux de pruning et le temps de requête.

## P2 — Tester le vrai intérêt algorithmique

- générer des `K` non hypercubiques ;
- ajouter des couplages entre variables ;
- introduire des contraintes ou un score quadratique ;
- conserver un brute force seulement pour les petites tailles ;
- comparer box, boule et bornes spécialisées.

## P3 — Certifier la thermodynamique générique

- produire `F_lo` et `F_hi` avec une tolérance explicite ;
- ajouter une règle d’arrêt sur la largeur du bracket ;
- ouvrir adaptativement les blocs contribuant le plus à `Z` ;
- tester une borne de variance ou un développement local ;
- publier erreur absolue et erreur relative, pas seulement une sortie unique.

---

# 7. Conclusion

Le projet a trois usages immédiatement crédibles :

1. **banc de test de pruning exact** ;
2. **support pédagogique branch-and-bound / approximation** ;
3. **prototype d’index réutilisable pour des recherches de maximum linéaire**.

Son meilleur prochain investissement n’est pas d’augmenter `D` ou `NQ` sur la même instance : c’est de **séparer l’index de la requête**, puis de tester une famille de scores non factorisables. C’est cela qui permettra de savoir si XPv4 apporte une valeur au-delà d’un oracle analytique déguisé en problème quantique.
