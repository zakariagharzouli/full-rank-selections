# Comptage des sélections de rang plein sur 𝔽₂

*Counting Full-Rank Selections over 𝔽₂* · Zakaria Gharzouli · Residual Labs · Prépublication v1.1 · 26 novembre 2026.

Pour compter les choix d’un vecteur par domaine qui engendrent tout l’espace, le bit de parité se calcule par élimination de Gauss. Décider si le deuxième bit vaut un est ⊕P-complet, même pour les plans d’arêtes d’un graphe simple sans sommet isolé et à au moins deux arêtes. Le lien avec les 3-colorations à permutation près donne un test concret sur le triangle. Prépublication non évaluée par les pairs.

The least significant bit is computable by Gaussian elimination. Deciding whether the second bit is one is ⊕P-complete, even for the edge planes of a simple graph with no isolated vertices and at least two edges. The preprint gives proofs, prior work and reproducible computations.

[PDF français](preprint-fr.pdf) · [English PDF](preprint-en.pdf) · [Dix figures](Apercu-des-10-figures.pdf) · [Zenodo et archive](https://zenodo.org/records/24557901) · [DOI](https://doi.org/10.5281/zenodo.24557901) · [Article Medium](https://medium.com/p/bf2862cd48af)

![Le triangle a quatorze sélections de rang plein et N modulo quatre vaut deux.](figures/apercu-05.png)

## Reproduction

Python 3.10 ou plus récent. La bibliothèque standard suffit pour les calculs.

~~~sh
python -B -S code/reproduire.py calculs-reproduits
python -B -S code/verifier_raccordement.py
python -B -S code/calculer.py calculs/instance_triangle.json --mode parity
python -B -S code/calculer.py calculs/instance_triangle.json --mode mod4
python -B -S code/calculer.py calculs/instance_triangle.json --mode exact
~~~

Les trois dernières commandes donnent respectivement 0, 2 et 14. Les modes `mod4` et `exact` énumèrent des sous-espaces et conviennent aux petits rangs. Le mode `parity` emploie l’élimination binaire.

[Guide de reproduction](LISEZ-MOI.md) · [Journal](calculs/verification.txt) · [Sources](sources/) · [Antériorité](ANTERIORITE.md) · [Licence CC BY 4.0](LICENSE.md)
