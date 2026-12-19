# TP 03 — Différences finies (Poisson 1D, Diffusion FTCS et Ondes 1D)
**Institut 2iE — Méthodes Numériques 2 (S4 — 2026–2027)**  
**Enseignant :** Dr Babacar LEYE

## Membres du groupe et contributions
* **KANAZOE Wendtoin Bruno** : Implémentation et tests unitaires de `poisson1d` (Q1–Q4), étude de convergence spatiale de Poisson, transfert analytique $u_*(x) = 1+2x+\sin(2\pi x)$, structure du dépôt et compilation LaTeX.
* **ZAMBI Egène** : Implémentation de `chaleurFTCS` (Q5–Q9), vérification de la mise à jour simultanée vs en place, profils temporels de diffusion et analyse spectrale de l'instabilité FTCS ($r > 1/2$).
* **ILBOUDO Bassirata** : Implémentation du module ondes `ondes1d` (Q11–Q14), initialisation d'ordre 2 par Taylor, transfert de l'impulsion décentrée en $x_0=0,4$ jusqu'à $t_{max}=0,28$, diagnostic CFL ($\nu > 1$) et synthèse critique.

## Environnement et commande de relance
* **Logiciel :** Scilab 6.1.1 / Scilab 2025
* **Commande de relance dans la console Scilab :**
  ```scilab
  GRAPHIQUES=%t;
  exec("TP03_execution_complete.sce", -1);
  ```

## Déclaration d'assistance et vérifications indépendantes
Les scripts Scilab et la mise en forme LaTeX ont été structurés avec l'aide d'un assistant IA à partir des fonctions de référence du cours (`CM03_fonctions_Scilab.sci`). Chaque membre a vérifié indépendamment :
1. Les calculs analytiques à la main (Q1 : système $3\times 3$ de Poisson ; Q5 : $U_2^1 = 0,765685425$ ; Q6 : $U_2^2 = 0,36$ ; Q11 : $U_2^1 = 0,81254834$).
2. Les invariants numériques (conditions aux limites exactes, temps final $T$ atteint sans dérive d'arrondi, ordres de convergence $p_N \approx 2$).
3. Les critères théoriques de stabilité (facteur d'amplification $|G_{19}| = 1,373359 > 1$ pour FTCS et racine dominante $|\zeta_+| = 2,216598 > 1$ pour les ondes).
