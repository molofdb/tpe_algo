#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

#include "RAG.h"
#include "moments.h"

static cellule creer_cellule(int bloc, cellule suivant) {
    cellule c = (cellule)malloc(sizeof(struct cellule));
    if (c == NULL) {
        fprintf(stderr, "echec de malloc\n");
        exit(1);
    }
    c->bloc = bloc;
    c->suivant = suivant;
    return c;
}

static void liberer_liste(cellule c) {
    while (c != NULL) {
        cellule n = c->suivant;
        free(c);
        c = n;
    }
}

/* Insere v dans une liste triee croissante si absent. */
static cellule inserer_trie_unique(cellule tete, int v) {
    cellule precedent;
    cellule courant;
    if (tete == NULL || v < tete->bloc) {
        if (tete != NULL && tete->bloc == v) return tete;
        return creer_cellule(v, tete);
    }
    if (tete->bloc == v) return tete;
    precedent = tete;
    courant = tete->suivant;
    while (courant != NULL && courant->bloc < v) {
        precedent = courant;
        courant = courant->suivant;
    }
    if (courant != NULL && courant->bloc == v) return tete;
    precedent->suivant = creer_cellule(v, courant);
    return tete;
}

/*
 * Construit une liste triee sans doublons a partir de deux listes,
 * en excluant exclu1/exclu2. Resout les elements via pere[] (racines)
 * pour eviter les entrees obsoletes. Libere les noeuds des deux listes.
 */
static cellule fusionner_listes_voisins(RAG rag, cellule a, cellule b, int exclu1, int exclu2) {
    cellule resultat = NULL;
    cellule reste = a;
    int passage = 0;
    for (passage = 0; passage < 2; passage++) {
        reste = (passage == 0) ? a : b;
        while (reste != NULL) {
            cellule prise = reste;
            int v = prise->bloc;
            reste = reste->suivant;
            /* resoudre vers la racine en cas d'entree obsolete */
            while (rag->pere[v] != v) v = rag->pere[v];
            if (v == exclu1 || v == exclu2) {
                free(prise);
                continue;
            }
            free(prise);
            resultat = inserer_trie_unique(resultat, v);
        }
    }
    return resultat;
}

static int trouver_racine(RAG rag, int i) {
    while (rag->pere[i] != i) {
        i = rag->pere[i];
    }
    return i;
}

RAG creer_RAG(image img, int n, int m) {
    int nb = n * m;
    int i;
    RAG rag;

    rag = (RAG)malloc(sizeof(struct RAG));
    if (rag == NULL) {
        fprintf(stderr, "echec de malloc\n");
        exit(1);
    }
    rag->nb_blocs = nb;
    rag->nb_colonnes = n;
    rag->nb_lignes = m;
    rag->img = img;
    rag->erreur_partition = 0.0L;

    rag->m = (moments)malloc(sizeof(struct moments) * (size_t)nb);
    rag->pere = (int *)malloc(sizeof(int) * (size_t)nb);
    rag->voisins = (cellule *)malloc(sizeof(cellule) * (size_t)nb);
    if (rag->m == NULL || rag->pere == NULL || rag->voisins == NULL) {
        fprintf(stderr, "echec de malloc\n");
        exit(1);
    }

    for (i = 0; i < nb; i++) {
        int ligne = i / n;
        int colonne = i % n;
        int M0 = 0;
        double M1[3] = {0.0, 0.0, 0.0};
        double M2[3] = {0.0, 0.0, 0.0};
        calculer_moments(img, i, n, m, &M0, M1, M2);
        rag->m[i].M0 = M0;
        rag->m[i].M1[0] = M1[0]; rag->m[i].M1[1] = M1[1]; rag->m[i].M1[2] = M1[2];
        rag->m[i].M2[0] = M2[0]; rag->m[i].M2[1] = M2[1]; rag->m[i].M2[2] = M2[2];
        rag->pere[i] = i;
        rag->voisins[i] = NULL;

        /* ne stocker que les voisins d'indice > i (droite et bas) */
        if (colonne < n - 1) {
            rag->voisins[i] = inserer_trie_unique(rag->voisins[i], i + 1);
        }
        if (ligne < m - 1) {
            rag->voisins[i] = inserer_trie_unique(rag->voisins[i], i + n);
        }
    }

    /* erreur de partition initiale : somme (M2 - M1^2/M0) sur blocs et canaux */
    for (i = 0; i < nb; i++) {
        int canal;
        int dimension = image_give_dim(img);
        for (canal = 0; canal < dimension; canal++) {
            double moyenne = (rag->m[i].M0 > 0) ? (rag->m[i].M1[canal] / (double)rag->m[i].M0) : 0.0;
            rag->erreur_partition += (long double)(rag->m[i].M2[canal] - (double)rag->m[i].M0 * moyenne * moyenne);
        }
    }

    return rag;
}

static double cout_fusion(RAG rag, int i, int j) {
    /* cout = (M0i*M0j)/(M0i+M0j) * ||mu_i - mu_j||^2 */
    double m0i = (double)rag->m[i].M0;
    double m0j = (double)rag->m[j].M0;
    double denominateur = m0i + m0j;
    double facteur;
    double distance2 = 0.0;
    int canal;
    int dimension = image_give_dim(rag->img);

    if (denominateur == 0.0) return 0.0;
    facteur = (m0i * m0j) / denominateur;
    for (canal = 0; canal < dimension; canal++) {
        double mu_i = rag->m[i].M1[canal] / m0i;
        double mu_j = rag->m[j].M1[canal] / m0j;
        double diff = mu_i - mu_j;
        distance2 += diff * diff;
    }
    return facteur * distance2;
}

double RAG_donner_regions_proches(RAG rag, int *b1, int *b2) {
    int i;
    double meilleur = DBL_MAX;
    int meilleur_i = -1;
    int meilleur_j = -1;

    for (i = 0; i < rag->nb_blocs; i++) {
        cellule precedent = NULL;
        cellule courant;

        if (rag->pere[i] != i) continue;

        courant = rag->voisins[i];
        while (courant != NULL) {
            int racine = trouver_racine(rag, courant->bloc);

            /* Remplacer le voisin par son pere/racine avant le calcul du cout (spec). */
            courant->bloc = racine;

            if (racine == i) {
                /* auto-adjacence : supprimer */
                cellule tmp = courant;
                if (precedent == NULL) {
                    rag->voisins[i] = courant->suivant;
                    courant = rag->voisins[i];
                } else {
                    precedent->suivant = courant->suivant;
                    courant = precedent->suivant;
                }
                free(tmp);
                continue;
            }

            /* Supprimer les doublons de racines dans cette liste (mises a jour paresseuses). */
            {
                cellule scan = rag->voisins[i];
                int deja_vu = 0;
                while (scan != courant) {
                    if (scan->bloc == racine) { deja_vu = 1; break; }
                    scan = scan->suivant;
                }
                if (deja_vu) {
                    cellule tmp = courant;
                    if (precedent == NULL) {
                        rag->voisins[i] = courant->suivant;
                        courant = rag->voisins[i];
                    } else {
                        precedent->suivant = courant->suivant;
                        courant = precedent->suivant;
                    }
                    free(tmp);
                    continue;
                }
            }

            /* Evaluer la paire une seule fois. */
            if (i < racine) {
                double cout = cout_fusion(rag, i, racine);
                if (cout < meilleur) {
                    meilleur = cout;
                    meilleur_i = i;
                    meilleur_j = racine;
                }
            } else {
                /* racine < i : evaluer ici car l'autre cote peut ne pas lister i. */
                double cout = cout_fusion(rag, racine, i);
                if (cout < meilleur) {
                    meilleur = cout;
                    meilleur_i = racine;
                    meilleur_j = i;
                }
            }

            precedent = courant;
            courant = courant->suivant;
        }
    }

    if (b1) *b1 = meilleur_i;
    if (b2) *b2 = meilleur_j;
    return meilleur;
}

void RAG_fusionner_regions(RAG rag, int i, int j) {
    int canal;
    int garder, supprimer;
    cellule li;
    cellule lj;

    if (i < 0 || i >= rag->nb_blocs || j < 0 || j >= rag->nb_blocs) return;
    if (i == j) return;

    /* s'assurer qu'on travaille sur des racines */
    i = trouver_racine(rag, i);
    j = trouver_racine(rag, j);
    if (i == j) return;

    /* garder l'indice le plus grand comme pere (exemple du sujet : pere[21]=22) */
    if (i < j) { garder = j; supprimer = i; }
    else { garder = i; supprimer = j; }

    /* mettre a jour les moments sur garder */
    rag->m[garder].M0 += rag->m[supprimer].M0;
    for (canal = 0; canal < 3; canal++) {
        rag->m[garder].M1[canal] += rag->m[supprimer].M1[canal];
        rag->m[garder].M2[canal] += rag->m[supprimer].M2[canal];
    }

    /* le pere de supprimer pointe vers garder */
    rag->pere[supprimer] = garder;

    /* fusionner les listes de voisins : N_garder = (N_garder U N_supprimer) - {garder, supprimer} */
    li = rag->voisins[supprimer];
    lj = rag->voisins[garder];
    rag->voisins[supprimer] = NULL;
    rag->voisins[garder] = fusionner_listes_voisins(rag, li, lj, garder, supprimer);
}

void RAG_normaliser_parents(RAG rag) {
    int i;
    /* Parcours arriere : remplacer pere[i] par pere[pere[i]].
     * Comme les fusions posent pere[supprimer] = garder avec garder > supprimer,
     * pere[pere[i]] est deja resolu au moment du traitement. */
    for (i = rag->nb_blocs - 1; i >= 0; i--) {
        if (rag->pere[i] != i) {
            rag->pere[i] = rag->pere[rag->pere[i]];
        }
    }
    /* Passe de securite pour une compression complete */
    for (i = rag->nb_blocs - 1; i >= 0; i--) {
        while (rag->pere[i] != rag->pere[rag->pere[i]]) {
            rag->pere[i] = rag->pere[rag->pere[i]];
        }
    }
}

void RAG_donner_couleur_moyenne(RAG rag, int k, int *couleur) {
    int racine;
    int dimension;
    int canal;
    racine = trouver_racine(rag, k);
    dimension = image_give_dim(rag->img);
    for (canal = 0; canal < dimension; canal++) {
        double moyenne = 0.0;
        if (rag->m[racine].M0 > 0) {
            moyenne = rag->m[racine].M1[canal] / (double)rag->m[racine].M0;
        }
        if (moyenne < 0.0) moyenne = 0.0;
        if (moyenne > 255.0) moyenne = 255.0;
        couleur[canal] = (int)(moyenne + 0.5);
    }
    for (canal = dimension; canal < 3; canal++) couleur[canal] = 0;
}

int RAG_donner_nb_blocs(RAG rag) { return rag->nb_blocs; }
int RAG_donner_nb_colonnes(RAG rag) { return rag->nb_colonnes; }
int RAG_donner_nb_lignes(RAG rag) { return rag->nb_lignes; }
image RAG_donner_image(RAG rag) { return rag->img; }
long double RAG_donner_erreur_partition(RAG rag) { return rag->erreur_partition; }

void RAG_liberer(RAG rag) {
    int i;
    if (rag == NULL) return;
    if (rag->voisins != NULL) {
        for (i = 0; i < rag->nb_blocs; i++) {
            liberer_liste(rag->voisins[i]);
        }
        free(rag->voisins);
    }
    free(rag->m);
    free(rag->pere);
    free(rag);
}
