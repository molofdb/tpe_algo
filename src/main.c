#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include <image.h>

#include "RAG.h"
#include "merge.h"

static void afficher_usage(const char *prog)
{
    fprintf(stderr, "Usage: %s <image.ppm|pgm> <nb_colonnes> <nb_lignes> <seuil> [sortie.ppm]\n", prog);
    fprintf(stderr, "  nb_colonnes : nombre de blocs par ligne (n)\n");
    fprintf(stderr, "  nb_lignes   : nombre de blocs par colonne (m)\n");
    fprintf(stderr, "  seuil       : cout de fusion maximal (augmentation d'erreur quadratique)\n");
    fprintf(stderr, "  sortie      : fichier de sortie (defaut : flux PPM/PGM sur stdout)\n");
}

int main(int argc, char *argv[])
{
    image img;
    image sortie_img;
    RAG rag;
    int nb_colonnes, nb_lignes;
    double seuil;
    const char *fichier_sortie = NULL;
    int err;
    clock_t t0, t1, t2, t3;

    if (argc < 5 || argc > 6) {
        afficher_usage(argv[0]);
        return 1;
    }

    nb_colonnes = atoi(argv[2]);
    nb_lignes = atoi(argv[3]);
    seuil = atof(argv[4]);
    if (argc == 6) fichier_sortie = argv[5];

    if (nb_colonnes <= 0 || nb_lignes <= 0) {
        fprintf(stderr, "nb_colonnes et nb_lignes doivent etre > 0\n");
        return 1;
    }

    img = FAIRE_image();
    err = image_charger(img, argv[1]);
    if (err < 0) {
        fprintf(stderr, "Echec du chargement de l'image '%s' (erreur %d)\n", argv[1], err);
        DEFAIRE_image(img);
        return 1;
    }

    fprintf(stderr, "Image: %dx%d, dim=%d\n", image_give_largeur(img), image_give_hauteur(img), image_give_dim(img));
    fprintf(stderr, "Blocs: %d x %d = %d, seuil=%g\n", nb_colonnes, nb_lignes, nb_colonnes * nb_lignes, seuil);

    t0 = clock();
    rag = creer_RAG(img, nb_colonnes, nb_lignes);
    t1 = clock();

    effectuer_fusions(rag, seuil);
    t2 = clock();

    RAG_normaliser_parents(rag);
    sortie_img = creer_image_sortie(rag);
    t3 = clock();

    fprintf(stderr, "creer_RAG: %.3fs\n", (double)(t1 - t0) / (double)CLOCKS_PER_SEC);
    fprintf(stderr, "effectuer_fusions: %.3fs\n", (double)(t2 - t1) / (double)CLOCKS_PER_SEC);
    fprintf(stderr, "sortie: %.3fs\n", (double)(t3 - t2) / (double)CLOCKS_PER_SEC);

    if (fichier_sortie != NULL) {
        image_sauvegarder(sortie_img, (char *)fichier_sortie);
        fprintf(stderr, "Sauvegarde: %s\n", fichier_sortie);
    } else {
        image_to_stream(sortie_img, stdout);
    }

    DEFAIRE_image(sortie_img);
    RAG_liberer(rag);
    DEFAIRE_image(img);

    return 0;
}
