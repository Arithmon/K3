# Une surface, soixante cartes

Pourquoi une même surface paraît-elle accessible plus ou moins loin selon la carte choisie ? On fixe un point de la K3 par les carrés de ses coordonnées. Parmi les six coordonnées homogènes, on en choisit trois à résoudre et une quatrième à fixer comme jauge. Les deux autres varient librement. Il y a donc 20 × 3 choix.

Dans le [notebook](K3_One_Surface_Sixty_Windows.ipynb), exécuter toutes les cellules en mode `offline`. Pour le triplet (3, 4, 5), passer de la jauge 0 à la jauge 2. La majoration triangulaire perd alors un cran. Les polydisques sont fermés et le pas vaut 1/65536. Dans la carte par défaut, le premier polydisque contenant un zéro apparaît au cran 68217. S’arrêter à 65536 aurait laissé la question ouverte.

La [méthode de la partie réelle](REAL_PART_BOUNDS.md) tranche 54 cas. La [réduction aux deux faces](POLYDISK_RADII.md) tranche les 60. Une autre implémentation reconstruit les coefficients à partir des quadriques et vérifie directement les deux extrémités de chaque intervalle. Les deux implémentations utilisent le même argument mathématique.

Les rayons sont locaux, en coordonnées relatives. La vérification optionnelle de l’atlas porte sur son recouvrement publié. Aucune borne globale sur l’écart à la métrique de Ricci nulle ne découle de ces résultats.

[Guide de reproduction](REPRODUCTION.md) · [Portée des calculs](CLAIMS.md)
