# Impact du génome de référence sur la mesure l’hétérozygotie résiduelle dans une espèce autogame
*Medicago truncatula*, est une espèce fortement autogame, mais réalise à de rares occasions des événements de reproductions sexuées.
Ces événements créent de l'hétérozygotie, qualifiée de résiduelle car très faible et difficile à estimer.
L'objectif de mon stage était d'utiliser des données de type NGS (longues lecture et courtes lectures) pour documenter cette hétérozygotie résiduelle dans huit population naturelles de *M. truncatula*.
En particulier de déterminer si le choix du génome de référence sur lequel aligner les séquences courtes peut biaiser ces estimations.

Ainsi, j’ai assemblé, à partir de lectures *PacBio*™ HiFi, huit génomes individuels (un par population).
J'ai utilisé le seul génome de référence public disponible (*A17*) pour les organiser en chromosomes.
J’ai ensuite validé la qualité des assemblages par diverses métriques et analyses.
Dans un deuxième temps, j'ai utilisé les profils de k-mers des lectures courtes pour évaluer la diversité de chaque population.
Pour finir, j’ai aligné les lectures courtes et longues des individus de chaque population sur les nouveaux assemblages et sur *A17*, réalisé l'appel les variants, puis calculé le taux d’hétérozygotie résiduelle observé par individu.

Ces résultats ont permis de confirmer la présence de chromosomes systématiquement plus longs que dans *A17* grace à l'assemblage plus complet des centromères.
De plus j'ai mis en évidence une translocation spécifique du génotype *A17*, déjà décrite dans la littérature
Enfin, nos résultats ont montré que le choix de la référence modifie significativement les taux d’hétérozygotie pour 4 des 6 populations testées, sans que cet effet soit uniforme entre populations.
Globalement, les niveaux d’hétérozygotie observés restent faibles, en accord avec la littérature.

Ces résultats cohérents avec les attendus (faible hétérozygotie résiduelle) valident la pertinence des outils et pipelines mis en place pour ce travail.
La mise en évidence de l'impact du choix du génome de référence sur ce type d'analyse est un résultat très original.
Une des perspectives les plus prometteuses de ce travail sera, après ajustement des génomes de références pour tenir compte de la translocation détectée, de construire un pangénome pour l'espèce *M. truncatula*.

---

**Mots-clés :** *Medicago truncatula*, hétérozygotie résiduelle, génome de référence, assemblage, bioinformatique, workflow.