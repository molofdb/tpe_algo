# Rapport - Segmentation par fusion de regions (RAG)

## 1. Partition en blocs

On considere une partition de l'image en m lignes et n colonnes de blocs
(soit n*m blocs), numerotes de gauche a droite puis de haut en bas, en
indexation 0-based : p = ligne * n + colonne, avec ligne = p / n, colonne = p % n.

Pour un bloc p :
- dessus : p - n (existe si ligne > 0)
- dessous : p + n (existe si ligne < m - 1)
- gauche : p - 1 (existe si colonne > 0)
- droite : p + 1 (existe si colonne < n - 1)

## 2. Coordonnees du pixel haut-gauche

L'image a une taille L x H (largeur x hauteur). Chaque bloc couvre
largeur_bloc = L / n pixels en largeur et hauteur_bloc = H / m en hauteur
(le dernier bloc de chaque ligne/colonne absorbe le reste pour couvrir toute
l'image).

Pour le bloc i (0-based), ligne = i / n, colonne = i % n :
- pixel haut-gauche : (x0, y0) = (colonne * largeur_bloc, ligne * hauteur_bloc)

Exemples : bloc 0 -> (0,0), bloc 1 -> (L/n, 0) (ce qui correspond a
(0, L) dans l'enonce en notation (ligne, colonne) selon la convention du
module image ; le module fourni utilise image_get_pixel(img, ligne, colonne)
avec la convention (ligne, colonne)).

## 3. Moments

calculer_moments(img, bloc, n, m, M0, M1, M2) parcourt les pixels du bloc et
calcule :
- M0 = somme_{p dans B} 1 (nombre de pixels)
- M1[c] = somme_{p dans B} I_c(p) (somme des intensites par canal)
- M2[c] = somme_{p dans B} I_c(p)^2

En niveaux de gris, un seul canal est utilise. Les moyennes se deduisent par
mu_c = M1[c] / M0 et la variance par M2[c]/M0 - mu_c^2.

## 4. Structure RAG

Le RAG est represente par :
- m[] : tableau de moments par bloc
- pere[] : tableau d'union-find (pere initial = soi-meme)
- voisins[] : tableau de listes chainees d'adjacence

Pour eviter la redondance, seule l'adjacence vers les blocs d'indice
superieur est stockee a la creation (voisins droite et bas). Les listes
sont maintenues triees et sans doublons.

## 5. Cout de fusion

L'erreur quadratique d'une region est :
EQ(B) = somme_{p dans B} ||I(p) - mu_B||^2 = M0 * (Var_R + Var_G + Var_B).

Le cout de fusion (augmentation de l'erreur quadratique) est :
delta(B,B') = EQ(B U B') - EQ(B) - EQ(B')
             = (M0(B)*M0(B')/(M0(B)+M0(B'))) * ||mu_B - mu_B'||^2.

RAG_donner_regions_proches parcourt les blocs actifs (pere[i]==i) et leurs
listes de voisins. Pour chaque voisin rencontre, on remplace d'abord l'indice
par sa racine (trouver_racine) avant le calcul du cout (mise a jour paresseuse
des listes apres fusion, comme demande). Les auto-adjacences et doublons
introduits par les fusions sont supprimes a la volee.

## 6. Fusion

RAG_fusionner_regions :
1. Met a jour pere[supprimer] = garder (on garde l'indice le plus grand).
2. Somme les moments (M0,M1,M2) dans garder.
3. Fusionne les listes de voisins de supprimer et garder en une liste triee
   sans doublons, en excluant garder et supprimer.

La mise a jour des listes des autres regions se fait paresseusement dans
RAG_donner_regions_proches (remplacement par le pere/racine lors du parcours).

## 7. Fusion iterative

effectuer_fusions repete : chercher la paire de cout minimal, s'arreter si le
cout depasse le seuil, sinon fusionner. Le seuil est compare directement a
delta (augmentation de l'erreur quadratique). C'est un critere de Ward.

## 8. Normalisation des peres

RAG_normaliser_parents effectue un parcours arriere (de la fin vers le debut)
et applique pere[i] = pere[pere[i]]. Comme les fusions font toujours
pointer un indice supprimer vers un indice garder > supprimer, au moment ou on
traite i, l'indice pere[i] (qui est > i) a deja ete normalise vers la racine
finale. Un second passage de compression garantit la forme plate meme en cas
de chaines.

## 9. Image de sortie

creer_image_sortie reconstruit une image de meme taille. Pour chaque bloc,
la couleur moyenne de sa region racine (M1/M0, arrondie et bornee a [0,255])
est ecrite dans tous les pixels du bloc.

## 10. Complexite

Soit N = n*m le nombre initial de blocs et d le degre moyen d'un bloc
(nombre de voisins), initialement <= 4 en 4-connexite.

- RAG_donner_regions_proches : parcourt tous les blocs et leurs listes de
  voisins -> O(N * d). Avec nettoyage paresseux le cout amorti reste
  O(N * d).
- RAG_fusionner_regions : fusion de deux listes triees + mise a jour des
  moments -> O(d1 + d2) (lineaire en la taille des listes fusionnees), soit
  O(d) en moyenne.
- effectuer_fusions : au plus N-1 fusions. Chaque iteration cherche le minimum
  (O(N*d)) puis fusionne (O(d)). Cout total naive :
  O(k * N * d) pour k fusions, pire cas O(N^2 * d).

Avec des blocs approximativement carres (n ~ L/s, m ~ H/s pour une taille
de bloc s), on a N ~ (L*H)/s^2. La complexite croit donc fortement quand s
diminue (quand le nombre de blocs augmente).

## 11. Compilation et execution

```bash
make
./bin/segment IMAGES/lenna.ppm 64 64 500 out.ppm
# ou sortie sur stdout :
./bin/segment IMAGES/lenna.ppm 64 64 500 > out.ppm
```

Arguments : image, nombre de blocs par ligne (nb_colonnes), nombre de blocs par
colonne (nb_lignes), seuil.

## 12. Tests unitaires

Des tests unitaires simples sont fournis dans `src/test.c` (sans framework
externe). Ils construisent de petites images en mémoire via l'API du module
`image` et vérifient les comportements attendus.

Tests couverts :
- `calculer_moments` sur un bloc entier (M0, M1, M2).
- `calculer_moments` sur une partition en 4 blocs (1 pixel par bloc).
- `creer_RAG` : nombre de blocs/lignes/colonnes, couleurs moyennes initiales,
  présence de voisins adjacents.
- `RAG_fusionner_regions` / `RAG_donner_regions_proches` : paire la plus proche,
  coût de Ward attendu, moyenne après fusion.
- `effectuer_fusions` : respect du seuil (pas de fusion sous le seuil, fusion au-dessus).

Compilation et exécution :
```bash
make test
```

La cible `test` compile `bin/test` puis l'exécute. Le programme affiche chaque
test (`OK`/`ECHEC`) et retourne un code de sortie non nul en cas d'échec.
