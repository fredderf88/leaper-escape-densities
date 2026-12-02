# Rapport de Recherche Autonome — Domination Connectée sur Graphes de Cayley (EXÉCUTION COMPLÈTE)

- Généré (UTC) : `2026-12-02T04:48:09Z`
- Dernier jalon achevé : `step_3_complete`

## 1. Synthèse exécutive en français clair

- **Étape 1 (Sonde Z^4 -> Branche B)** : dans `Z^4`, un témoin exact à zéro défaut subsiste pour `(1c)`/`(1d)` (la rigidité totale dans `Z^4` jusqu'à `r=4` n'a pas eu lieu). Le pipeline a basculé automatiquement vers l'obstruction directe sur les boules de graphe : Zèbre `(2,3)` `infeasible_at_r=None`, Girafe `(1,4)` `infeasible_at_r=None`, et rognage fin du Cavalier `(1,2)` ramenant la fenêtre d'obstruction de 81 cases à `74` cases (borne certifiée `443/518` ~ `0.85521236`).
- **Étape 2A (Chasse périodique HNF sur le Cavalier)** : sur `1277` réseaux uniques D4 pour `N=6..72`, aucun contre-exemple dépassant `5/6` n'a été trouvé ; `N_max` certifié à 100 % = `39` (timeouts : `109`).
- **Étape 2B (Déchargement automatisé Master LP + Oracle)** : meilleure borne obtenue sur `W_7` (ordre `1`) : `c(1,2) <= 299241/343000` (`0.87242274`), statut CP-SAT `OPTIMAL`. Contre-vérification HiGHS MILP sur `W_6` (ordre `1`) : `26237/28000` (`0.93703571`) (`Optimization terminated successfully. (HiGHS Status 7: Optimal)`).
- **Étape 3 (Approche universelle vers 6/7)** : formule fermée `(7t, 7t+1)` vérifiée à 100 % jusqu'à `t=25` ; nouveau plus petit seuil séparateur `t* = 21` (sauteur `(147, 148)`, densité `37466/43809` > `443/518`). Coupe-et-projection Voronoï `Z^4 -> Z^2` sur `120x120` : `5/5` sauteurs ont atteint 100 % d'évasion vérifiée par BFS.

## 2. Tableau récapitulatif des bornes exactes certifiées

| Sujet / Graphe | Type | Borne exacte (Fraction) | Valeur décimale | Certification solveur(s) | Statut |
| :--- | :--- | :---: | :---: | :--- | :--- |
| Cavalier `(1,2)` fenêtre `Omega_min` (74 cases) | Borne sup. | `<= 443/518` | `0.85521236` | CP-SAT (INFEASIBLE) + HiGHS MILP (`True`) | Certifié (100 %) |
| Sauteur `(2,3)` | Obstruction `delta=0` | `—` | `—` | CP-SAT (FEASIBLE/TIMEOUT) | Ouvert |
| Sauteur `(1,4)` | Obstruction `delta=0` | `—` | `—` | CP-SAT (FEASIBLE/TIMEOUT) | Ouvert |
| Cavalier `(1,2)` déchargement `W_7` (ord. 1) | Borne sup. | `<= 299241/343000` | `0.87242274` | CP-SAT (`OPTIMAL`, `B_int=-5241/1000`) | Certifié OPTIMAL |
| Cavalier `(1,2)` déchargement `W_6` (ord. 1) | Borne sup. | `<= 26237/28000` | `0.93703571` | HiGHS MILP (`B_int=-20133/1000`) | Contre-vérif HiGHS |
| Famille `(7t,7t+1)` seuil `t*=21` (`(147,148)`) | Borne inf. (Thm. B) | `>= 37466/43809` | `0.85521240` | Vérification mod `m` exacte | Certifié |

## 3. Détail mathématique des résultats par étape

### 3.1 Étape 1 — Rigidité Z^4 et bifurcation

| Configuration | Rayons testés | Rayon `INFEASIBLE` | Contre-vérif HiGHS (`|W+|<=350`) |
| :--- | :--- | :---: | :--- |
| `1a_turn_90` (Virage à 90° (e[0]=e[e1]=e[e2]=1)) | 1:OPTIMAL, 2:INFEASIBLE, 3:INFEASIBLE_BY_MONOTONICITY, 4:INFEASIBLE_BY_MONOTONICITY | `2` | r=2:inf=True |
| `1b_branching` (Branchement (e[0]=1, degF[0]>=3)) | 1:OPTIMAL, 2:INFEASIBLE, 3:INFEASIBLE_BY_MONOTONICITY, 4:INFEASIBLE_BY_MONOTONICITY | `2` | r=2:inf=True |
| `1c_leaf` (Feuille / demi-droite (e[0]=1, degF[0]==1)) | 1:OPTIMAL, 2:OPTIMAL, 3:OPTIMAL, 4:OPTIMAL | `None` | — |
| `1d_skew_lines` (Droites croisées/gauches (e1 et u+-e2 dans B_2)) | 3:INFEASIBLE, 4:INFEASIBLE_BY_MONOTONICITY | `3` | r=3:inf=True |

- Rognage du Cavalier `(1,2)` : `81` -> `74` cases, 1-minimalité (IIS) = `True`, défaut minimal sur `Omega_min` = `1`.

### 3.2 Étape 2 — Tenaille sur le Cavalier (1,2)
- **2A (Réseaux HNF `N=6..72`)** : `1277` réseaux uniques ; `N_max_certified = 39` ; timeouts = `109` ; désaccords HiGHS = `0`.
- **2B (`W_6`, Ordre 1)** : `45` itérations en `147.845s`, `best_lb_int=-20133` (`D=1000`), borne = `26237/28000` (`0.93703571`).
- **2B (`W_7`, Ordre 1)** : `45` itérations en `164.709s`, `best_lb_int=-5241` (`D=1000`), borne = `299241/343000` (`0.87242274`).
- **2B (`W_6`, Ordre 2)** : `35` itérations en `300.084s`, `best_lb_int=-86224` (`D=1000`), borne = `18889/15750` (`1.19930159`).

### 3.3 Étape 3 — Sauteurs généraux, seuil `t*` et Coupe-et-Projection
- Formule `(7t, 7t+1)` vérifiée exactement modulo `m = 98t^2 + 28t + 3` pour `t = 1..25`, plus vérification BFS sur `80x80` pour `(7,8)` (`5263/5263`).
- Seuil séparateur vs meilleure borne Cavalier (`443/518`) : `t* = 21`, sauteur `(147, 148)`, densité `37466/43809` (`0.85521240`).

| Sauteur `(p, q)` | `k_seam` | Évasion BFS | Densité effective | `6/7 - dens` | Constante `C = (6/7 - dens)*sqrt(p^2+q^2)` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `(2,3)` | `1` | `6558/6558` (100 %) | `1093/2400` (`0.455417`) | `0.401726` | `1.4484` |
| `(1,4)` | `1` | `6635/6635` (100 %) | `1327/2880` (`0.460764`) | `0.396379` | `1.6343` |
| `(3,8)` | `1` | `9542/9542` (100 %) | `4771/7200` (`0.662639`) | `0.194504` | `1.6618` |
| `(5,12)` | `1` | `10578/10578` (100 %) | `1763/2400` (`0.734583`) | `0.122560` | `1.5933` |
| `(8,15)` | `1` | `11040/11040` (100 %) | `23/30` (`0.766667`) | `0.090476` | `1.5381` |

## 4. Limites honnêtes & Points restant à vérifier dans la littérature

- **Bornes finies vs théorèmes asymptotiques** : les vérifications BFS sur plateaux `80x80` ou `120x120` valident des patchs finis avec bord ; pour les constructions périodiques (`(7t,7t+1)`), la couverture mod `m` est algébriquement exacte sur `Z^2` infini, tandis que les constructions coupe-et-projection avec couture de Voronoï méritent une preuve analytique de connectivité infinie hors du domaine fini testé.
- **Timeouts éventuels** : toute instance marquée `TIMEOUT` ou `FEASIBLE` (non `OPTIMAL`) donne uniquement une borne duale valide (ou aucune obstruction) et ne constitue pas une preuve d'optimalité primale.
- **Littérature à consulter** : vérifier dans la littérature combinatoire (domination connectée / *escape problem* / *knight domination* sur graphes de Cayley de `Z^2` et codes parfaits de Lee dans `Z^4`) si les constantes d'approche `O(1/sqrt(p^2+q^2))` ou les bornes obtenues sur le Cavalier `(1,2)` recoupent des bornes déjà publiées.

## 5. Commande de reproductibilité

```bash
python verify_autopilot.py
```
