# Rapport - Segmentation par fusion de regions (RAG)

## 1. Partition en blocks

On considere une partition de l'image en m lignes et 
 colonnes de blocks
(soit 
*m blocks), numerotes de gauche a droite puis de haut en bas, en
indexation 0-based : p = row * n + col, avec 
ow = p / n, col = p % n.

Pour un block p :
- dessus : p - n (existe si 
ow > 0)
- dessous : p + n (existe si 
ow < m - 1)
- gauche : p - 1 (existe si col > 0)
- droite : p + 1 (existe si col < n - 1)

## 2. Coordonnees du pixel haut-gauche

L'image a une taille L x H (largeur x hauteur). Chaque block couvre
w = L / n pixels en largeur et h = H / m en hauteur (le dernier
block de chaque ligne/colonne absorbe le reste pour couvrir toute l'image).

Pour le block i (0-based), 
ow = i / n, col = i % n :
- pixel haut-gauche : (x0, y0) = (col * bw, row * bh)

Exemples : block 0 -> (0,0), block 1 -> (L/n, 0) (ce qui correspond a
(0, L) dans l'enonce en notation (ligne, colonne) selon la convention du
module image ; le module fourni utilise image_get_pixel(img, row, col)
avec la convention (ligne, colonne)).

## 3. Moments

give_moments(img, block, n, m, M0, M1, M2) parcourt les pixels du block et
calcule :
- M0 = \sum_{p in B} 1 (nombre de pixels)
- M1[c] = \sum_{p in B} I_c(p) (somme des intensites par canal)
- M2[c] = \sum_{p in B} I_c(p)^2

En niveaux de gris, un seul canal est utilise. Les moyennes se deduisent par
mu_c = M1[c] / M0 et la variance par M2[c]/M0 - mu_c^2.

## 4. Structure RAG

Le RAG est represente par :
- m[] : tableau de moments par block
- ather[] : tableau d'union-find (pere initial = soi-meme)
- 
eighbors[] : tableau de listes chainees d'adjacence

Pour eviter la redondance, seule l'adjacence vers les blocks d'indice
superieur est stockee a la creation (voisins droite et bas). Les listes
sont maintenues triees et sans doublons.

## 5. Cout de fusion

L'erreur quadratique d'une region est :
EQ(B) = \sum_{p in B} ||I(p) - mu_B||^2 = M0 * (Var_R + Var_G + Var_B).

Le cout de fusion (augmentation de l'erreur quadratique) est :
delta(B,B') = EQ(B U B') - EQ(B) - EQ(B')
             = (M0(B)*M0(B')/(M0(B)+M0(B'))) * ||mu_B - mu_B'||^2.

RAG_give_closest_region parcourt les blocks actifs (ather[i]==i) et leurs
listes de voisins. Pour chaque voisin rencontre, on remplace d'abord l'indice
par sa racine (ind_root) avant le calcul du cout (mise a jour paresseuse
des listes apres fusion, comme demande). Les auto-adjacences et doublons
introduits par les fusions sont supprimes a la volee.

## 6. Fusion

RAG_merge_region :
1. Met a jour ather[drop] = keep (on garde l'indice le plus grand).
2. Somme les moments (M0,M1,M2) dans keep.
3. Fusionne les listes de voisins de drop et keep en une liste triee
   sans doublons, en excluant keep et drop.

La mise a jour des listes des autres regions se fait paresseusement dans
RAG_give_closest_region (remplacement par le pere/racine lors du parcours).

## 7. Fusion iterative

perform_merge repete : chercher la paire de cout minimal, s'arreter si le
cout depasse le seuil, sinon fusionner. Le seuil est compare directement a
delta (augmentation de l'erreur quadratique). C'est un critere de Ward.

## 8. Normalisation des peres

RAG_normalize_parents effectue un parcours arriere (de la fin vers le debut)
et applique ather[i] = father[father[i]]. Comme les fusions font toujours
pointer un indice drop vers un indice keep > drop, au moment ou on traite
i, l'indice ather[i] (qui est > i) a deja ete normalise vers la racine
finale. Un second passage de compression garantit la forme plate meme en cas
de chaines.

## 9. Image de sortie

create_output_image reconstruit une image de meme taille. Pour chaque block,
la couleur moyenne de sa region racine (M1/M0, arrondie et bornee a [0,255])
est ecrite dans tous les pixels du block.

## 10. Complexite

Soit N = n*m le nombre initial de blocks et d le degre moyen d'un block
(nombre de voisins), initialement <= 4 en 4-connexite.

- RAG_give_closest_region : parcourt tous les blocks et leurs listes de
  voisins -> O(N * d). Avec nettoyage paresseux le cout amorti reste
  O(N * d).
- RAG_merge_region : fusion de deux listes triees + mise a jour des moments
  -> O(d1 + d2) (lineaire en la taille des listes fusionnees), soit
  O(d) en moyenne.
- perform_merge : au plus N-1 fusions. Chaque iteration cherche le minimum
  (O(N*d)) puis fusionne (O(d)). Cout total naive :
  O(k * N * d) pour k fusions, pire cas O(N^2 * d).

Avec des blocks approximativement carres (
 = L/H * m non applicable ici ;
on choisit plutot 
 ~ L/s, m ~ H/s pour une taille de block s), on a
N ~ (L*H)/s^2. La complexite croit donc fortement quand s diminue
(quand le nombre de blocks augmente).

## 11. Compilation et execution

`ash
make
./bin/segment IMAGES/lenna.ppm 64 64 500 out.ppm
# ou sortie sur stdout :
./bin/segment IMAGES/lenna.ppm 64 64 500 > out.ppm
`

Arguments : image, nombre de blocks par ligne (ncols), nombre de blocks par
colonne (nrows), seuil.
