# MATH-H301 – Compléments de calcul numérique — Projet n°1 (2026-2027)

> **Note :** les sections 1 à 6 de ce README ont été rédigées par l'IA (Claude) à partir du code du projet.
> La section 7 (usage de l'IA) est rédigée par l'étudiant.

---

## 1. Problème traité

Distribution stationnaire de la température dans une pièce en forme de L :

- Domaine : Ω = [0,6] × [0,5] \ [0,2] × [0,3] (longueurs en m)
- Porte  Γp = {6} × [1,3] : T = Tp = 20 °C (Dirichlet)
- Fenêtre Γf = [1,3] × {5} : T = Tf = 0 °C (Dirichlet)
- Murs : isolants, ∂T/∂n = 0 (Neumann)
- Équation : −ΔT = ρ, discrétisée par différences finies à 5 points
  (pas h = 6/(mx−1), numérotation lexicographique, stockage CSR).

La grille doit être un raffinement de la grille de l'annexe (h = 1 m) :
**mx = 6k + 1** (mx ≥ 7), my = 5k + 1.

---

## 2. Compilation et exécution

### Prérequis
- SuiteSparse (fourni avec le code du cours) : dans `SuiteSparse/`, faire `make distclean` puis `make`.
- BLAS / LAPACK.
- **SuperLU** (solveur alternatif, tâche 5) :
  - macOS : `brew install superlu`
  - Linux (Ubuntu/Debian) : `sudo apt install libsuperlu-dev`
- gnuplot (visualisation, tâche 3).

### Adapter le Makefile
En haut du `Makefile`, les variables `SLU_INC` et `SLU_LIB` indiquent où se trouve SuperLU.
Par défaut elles pointent vers Homebrew (macOS). Sous Linux :
```
SLU_INC = -I/usr/include/superlu
SLU_LIB =
```

### Compiler et lancer
```
make
./main
```
La taille de la grille se règle via `#define MX` en haut de `main.c` (valeur par défaut : 505).

---

## 3. Structure des fichiers

| Fichier | Rôle |
|---|---|
| `main.c` | Programme principal : enchaîne les tâches 1 à 5 (voir section 4). Contient la fonction `solve()`. |
| `prob.c` / `prob.h` | **Tâche 1.** `prob()` génère A (CSR) et b pour un mx donné et une fonction ρ passée en argument. `type()` classe chaque point de grille (PIECE, PORTE, FENETRE, OUT). |
| `residu.c` / `residu.h` | **Tâche 2.** `residu()` calcule ‖Au − b‖₂ / ‖b‖₂ en un seul passage sur la matrice. |
| `plot.c` / `plot.h` | **Tâche 3.** `plot()` écrit `data.txt` et deux scripts gnuplot : surface 3D (`cmd.txt`) et carte de température avec isothermes (`carte.txt`). |
| `rho.c` / `rho.h` | Termes sources : `rho_nul` (pas de chauffage), `rho_fenetre` (radiateur horizontal sous la fenêtre), `rho_porte` (radiateur vertical face à la porte). |
| `stats.c` / `stats.h` | **Tâche 4.** Moyenne, variance, écart-type, covariance pondérés ; `calculer_poids()` donne les poids de la règle des trapèzes 2D pour chaque inconnue. |
| `umfpack.c` / `umfpk.h` | Interface UMFPACK (fournie par le cours). |
| `superlu.c` / `superlu.h` | **Tâche 5.** `solve_superlu()` : interface vers SuperLU (`dgssv`), même signature que `solve_umfpack()`. |
| `time.c` / `time.h` | Mesure des temps CPU et horloge (fourni par le cours). |
| `Makefile` | Compilation (`make`, `make clean`). |

### La fonction `solve()` (main.c)
```
int solve(int mx, int *n, double (*rho)(double,double), double **x,
          int (*solveur)(int, int*, int*, double*, double*, double*))
```
Elle génère le système (`prob`), alloue la solution, appelle le solveur passé en argument
(`solve_umfpack` ou `solve_superlu`), mesure le temps, affiche le résidu (tâche 2) et libère A et b.
Passer le solveur en pointeur de fonction garantit que les deux solveurs sont mesurés exactement de la même manière.

---

## 4. Déroulement de `main()` et lien avec les tâches

1. **Tâches 1–2** : `solve(..., rho_nul, &x0, solve_umfpack)` → solution sans radiateur T0 ;
   `solve(..., rho_fenetre, &x1, solve_umfpack)` → solution avec radiateur de puissance unité.
   Chaque appel affiche n, nnz, le temps et le résidu.
2. **Tâche 3** : `plot(mx, x0)` → surface 3D et carte des températures avec isothermes.
3. **Tâche 4** :
   - Par linéarité, T(P) = T0 + P·α avec α = T(P=1) − T0.
   - Var(T) = Var(T0) + 2P·Cov(T0,α) + P²·Var(α), minimisée en **P\* = −Cov(T0,α) / Var(α)**.
   - Moyennes et variances pondérées par les poids des trapèzes (les points de bord comptent moins).
   - Flux à travers la fenêtre : Φ/λ ≈ Σ wᵢ (T(xᵢ, 5−h) − Tf), comparé à P\*.
   - Conversion en watts : P[W/m] = λ·P\* (λ_air = 0.025 W/(m·K)), × hauteur de la pièce (2 m).
4. **Tâche 5** : `solve(..., rho_nul, &x_slu, solve_superlu)` puis écart max |x_UMFPACK − x_SuperLU|.

---

## 5. Principaux résultats (mx = 505)

- Résidu UMFPACK ≈ 5·10⁻¹⁵.
- Sans radiateur : σ₀ ≈ 5.10 °C.
- Radiateur sous la fenêtre : P\* ≈ 51.5 (unités W/m/λ), soit ≈ 1.29 W/m, ≈ 2.57 W pour 2 m de hauteur ; σ ≈ 3.32 °C.
- Radiateur face à la porte : P\* ≈ −9.2 < 0 → P = 0 (un radiateur ne peut pas refroidir) ; σ = σ₀.
  → **Meilleur emplacement : sous la fenêtre.**
- Flux sortant par la fenêtre ≈ 51.46 (W/m/λ) ≈ P\* : la quasi-totalité de la puissance du radiateur sort par la fenêtre (bilan d'énergie vérifié).
- SuperLU vs UMFPACK : écart max ≈ 2·10⁻¹¹, résidus du même ordre (10⁻¹⁵–10⁻¹⁴) → précision équivalente ;
  différence de temps dépendant de l'environnement (BLAS utilisé). Détails et tableau dans les commentaires de `main.c`.

Les figures de la tâche 3 (mx = 19 et mx = 505) sont dans `Temp_map_surface/`.

---

## 6. Remarques

- Le radiateur (`rho.c`) a une épaisseur de 0.2 m ; sa normalisation (aire A = 0.407 m²) est calculée pour mx = 505.
  Pour une autre grille, la puissance injectée diffère légèrement de 1.
- Les fichiers générés (`*.o`, `main`, `data.txt`, `cmd.txt`, `carte.txt`) ne font pas partie des sources.

---

## 7. Usage de l'IA

J'ai utilisé l'IA dans la rédaction de 3 manières différentes. La première est pour les commentaires, tableaux et remplissages itérés de valeurs ou d'informations. La seconde est pour le makefile et la troisième est pour une partie de la fontion solve_superlu qui permet de résoudre grâce à superlu. 

Chaque ligne rédigée par IA est précisée. 

J'ai aussi utilisé l'agent comme support de réflexion pour comment je comptais aborder le travail et pour me permettre de rafiner mes idées. 

Le travail a bel et bien été réalisé (en de nombreuses heures) par moi...

Bonne lecture ! 