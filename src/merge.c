#include <stdio.h>
#include <stdlib.h>

#include "merge.h"
#include "moments.h"

/*
 * effectuer_fusions :
 * Fusionne iterativement les deux regions les plus proches tant que le cout
 * minimal ne depasse pas le seuil. Le seuil est compare a l'augmentation de
 * l'erreur quadratique (critere de Ward) :
 *   delta = (M0i*M0j)/(M0i+M0j) * ||mu_i - mu_j||^2
 * (somme sur les canaux).
 */
void effectuer_fusions(RAG rag, double seuil)
{
    int b1 = -1;
    int b2 = -1;
    double cout;

    if (rag == NULL) return;

    for (;;) {
        cout = RAG_donner_regions_proches(rag, &b1, &b2);
        if (b1 < 0 || b2 < 0) {
            /* plus de regions adjacentes fusionnables */
            break;
        }
        if (cout > seuil) {
            break;
        }
        RAG_fusionner_regions(rag, b1, b2);
    }
}

/*
 * creer_image_sortie :
 * Construit une image de sortie ou chaque bloc est rempli avec la couleur
 * moyenne de sa region racine.
 */
image creer_image_sortie(RAG rag)
{
    image entree = RAG_donner_image(rag);
    int largeur = image_give_largeur(entree);
    int hauteur = image_give_hauteur(entree);
    int dimension = image_give_dim(entree);
    int n = RAG_donner_nb_colonnes(rag);
    int m = RAG_donner_nb_lignes(rag);
    image sortie;
    int i;

    sortie = FAIRE_image();
    image_initialize(sortie, dimension, largeur, hauteur);

    for (i = 0; i < n * m; i++) {
        int ligne = i / n;
        int colonne = i % n;
        int largeur_bloc = largeur / n;
        int hauteur_bloc = hauteur / m;
        int x0 = colonne * largeur_bloc;
        int y0 = ligne * hauteur_bloc;
        int x1 = (colonne == n - 1) ? largeur : (colonne + 1) * largeur_bloc;
        int y1 = (ligne == m - 1) ? hauteur : (ligne + 1) * hauteur_bloc;
        int couleur[3];
        int x, y;

        RAG_donner_couleur_moyenne(rag, i, couleur);

        for (y = y0; y < y1; y++) {
            for (x = x0; x < x1; x++) {
                Point p;
                /* image_move_to attend COORDX=colonne, COORDY=ligne */
                COORDX(p) = x;
                COORDY(p) = y;
                image_move_to(sortie, &p);
                image_ecrire_pixel(sortie, couleur);
            }
        }
    }

    return sortie;
}
