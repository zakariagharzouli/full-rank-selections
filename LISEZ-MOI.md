# Comptage des sélections de rang plein sur 𝔽₂

Prépublication v1.1 · Zakaria Gharzouli · Residual Labs · 26 novembre 2026.

Les deux PDF contiennent le même article en français et en anglais. Le premier bit du compte de rang plein se calcule par élimination de Gauss. Le deuxième bit est ⊕P-complet, même pour certains domaines de quatre vecteurs. L’article contient les preuves, une annexe sur le raccordement entre deux blocs et des exemples d’usage pour les codes binaires, les capteurs et le calcul distribué.

| Fichier ou dossier | Contenu |
|---|---|
| `preprint-fr.pdf`, `preprint-en.pdf` | Manuscrits |
| `sources/` | Sources Markdown modifiables et script de composition PDF |
| `code/` | Calcul par Gauss, inversion de Möbius, raccordement et vérificateurs |
| `calculs/graphes.csv`, `calculs/resultats.json` | Sorties exactes, dont la valeur décimale des grands comptes |
| `calculs/verification.txt` | Journal des contrôles exécutés |
| `calculs/instance_triangle.json` | Exemple d’entrée pour le calculateur |
| `SHA256SUMS.txt` | Empreintes des fichiers du dossier |
| `ZENODO.md` | Fiche de métadonnées et validations auteur |
| `ANTERIORITE.md` | Sources consultées, comparaison par théorème et limites de la recherche |
| `CHANGELOG.md` | Modifications depuis la v1 |

## Refaire les calculs

Depuis la racine du dossier, avec Python 3.10 ou plus récent. La bibliothèque standard suffit pour les calculs.

```text
python -B -S code/reproduire.py calculs
python -B -S code/verifier_raccordement.py
python -B -S code/calculer.py calculs/instance_triangle.json --mode parity
python -B -S code/calculer.py calculs/instance_triangle.json --mode mod4
python -B -S code/calculer.py calculs/instance_triangle.json --mode exact
```

Depuis la racine d’une copie fraîchement extraite, `sha256sum -c SHA256SUMS.txt` contrôle les fichiers avant réexécution. Sous PowerShell, `Get-FileHash -Algorithm SHA256` permet de comparer une empreinte au manifeste.

Le calculateur affiche respectivement 0, 2 et 14. Dans une entrée JSON, `rank` désigne la dimension cible et chaque entier de `domains` encode un vecteur. Le bit de poids faible correspond à e₁. Ainsi 3 code e₁+e₂. Les valeurs dupliquées d’un domaine comptent une seule fois.

Le mode `parity` utilise une élimination binaire et convient aussi aux rangs élevés. Les modes `mod4` et `exact` énumèrent des sous-espaces et sont à réserver aux petits rangs. Les formules et restrictions de complexité sont décrites dans le manuscrit.

## Recomposer les PDF

Le script de composition utilise Python, ReportLab et la famille Cambria. Il prend le répertoire des polices Windows par défaut ou un répertoire fourni en argument.

```text
python sources/construire_pdf.py
```

Les manuscrits, résultats et scripts originaux de cette archive sont distribués sous [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Les références externes conservent leurs propres licences. Les dépendances de composition, ReportLab et les polices Cambria, ne sont pas redistribuées.
