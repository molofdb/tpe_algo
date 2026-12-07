#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include <image.h>

#include "moments.h"
#include "RAG.h"
#include "merge.h"

static int tests_executes = 0;
static int tests_echoues = 0;

#define VERIFIER(cond, msg) do { \
    tests_executes++; \
    if (!(cond)) { \
        fprintf(stderr, "ECHEC: %s\n", msg); \
        tests_echoues++; \
    } else { \
        printf("OK: %s\n", msg); \
    } \
} while(0)

#define VERIFIER_DOUBLE(attendu, obtenu, eps, msg) do { \
    tests_executes++; \
    if (fabs((attendu) - (obtenu)) > (eps)) { \
        fprintf(stderr, "ECHEC: %s (attendu=%.6f obtenu=%.6f)\n", msg, (double)(attendu), (double)(obtenu)); \
        tests_echoues++; \
    } else { \
        printf("OK: %s\n", msg); \
    } \
} while(0)

static image creer_image_niveaux_de_gris(int largeur, int hauteur, const int *pixels)
{
    image img = FAIRE_image();
    int x, y;
    image_initialize(img, 1, largeur, hauteur);
    for (y = 0; y < hauteur; y++) {
        for (x = 0; x < largeur; x++) {
            Point p;
            int valeur[3];
            COORDX(p) = x;
            COORDY(p) = y;
            image_move_to(img, &p);
            valeur[0] = pixels[y * largeur + x];
            valeur[1] = 0;
            valeur[2] = 0;
            image_ecrire_pixel(img, valeur);
        }
    }
    return img;
}

static void test_moments_bloc_entier(void)
{
    /* Image 2x2 : 10,20,30,40 => M0=4, M1=100, M2=3000 */
    const int pixels[4] = {10, 20, 30, 40};
    image img = creer_image_niveaux_de_gris(2, 2, pixels);
    int M0 = 0;
    double M1[3] = {0, 0, 0};
    double M2[3] = {0, 0, 0};

    calculer_moments(img, 0, 1, 1, &M0, M1, M2);

    VERIFIER(M0 == 4, "moments bloc entier: M0");
    VERIFIER_DOUBLE(100.0, M1[0], 1e-6, "moments bloc entier: M1");
    VERIFIER_DOUBLE(3000.0, M2[0], 1e-6, "moments bloc entier: M2");

    DEFAIRE_image(img);
}

static void test_moments_quatre_blocs(void)
{
    /* Image 2x2 decoupee en 2x2 blocs (1 pixel par bloc) */
    const int pixels[4] = {10, 20, 30, 40};
    image img = creer_image_niveaux_de_gris(2, 2, pixels);
    int M0 = 0;
    double M1[3] = {0, 0, 0};
    double M2[3] = {0, 0, 0};

    calculer_moments(img, 0, 2, 2, &M0, M1, M2); /* haut-gauche = 10 */
    VERIFIER(M0 == 1 && M1[0] == 10.0 && M2[0] == 100.0, "moments bloc 0 (1 pixel)");

    calculer_moments(img, 1, 2, 2, &M0, M1, M2); /* haut-droite = 20 */
    VERIFIER(M0 == 1 && M1[0] == 20.0 && M2[0] == 400.0, "moments bloc 1 (1 pixel)");

    calculer_moments(img, 2, 2, 2, &M0, M1, M2); /* bas-gauche = 30 */
    VERIFIER(M0 == 1 && M1[0] == 30.0 && M2[0] == 900.0, "moments bloc 2 (1 pixel)");

    calculer_moments(img, 3, 2, 2, &M0, M1, M2); /* bas-droite = 40 */
    VERIFIER(M0 == 1 && M1[0] == 40.0 && M2[0] == 1600.0, "moments bloc 3 (1 pixel)");

    DEFAIRE_image(img);
}

static void test_creation_rag(void)
{
    /* 2x2 blocs => 4 blocs, voisins initiaux: 0->{1,2}, 1->{3}, 2->{3}, 3->{} */
    const int pixels[4] = {10, 20, 30, 40};
    image img = creer_image_niveaux_de_gris(2, 2, pixels);
    RAG rag = creer_RAG(img, 2, 2);
    int nb;
    int i;

    VERIFIER(RAG_donner_nb_blocs(rag) == 4, "creation RAG: nb blocs");
    VERIFIER(RAG_donner_nb_colonnes(rag) == 2, "creation RAG: nb colonnes");
    VERIFIER(RAG_donner_nb_lignes(rag) == 2, "creation RAG: nb lignes");

    /* Verifie les peres initiaux (identite) */
    for (i = 0; i < 4; i++) {
        /* la couleur moyenne d'un bloc racine doit etre la valeur du pixel */
    }
    /* On verifie indirectement via la couleur moyenne de chaque bloc racine */
    {
        int couleur[3];
        RAG_donner_couleur_moyenne(rag, 0, couleur);
        VERIFIER(couleur[0] == 10, "creation RAG: couleur moyenne bloc 0");
        RAG_donner_couleur_moyenne(rag, 3, couleur);
        VERIFIER(couleur[0] == 40, "creation RAG: couleur moyenne bloc 3");
    }

    /* Verifie qu'il y a bien des voisins en cherchant la meilleure fusion */
    {
        int b1 = -1, b2 = -1;
        double cout = RAG_donner_regions_proches(rag, &b1, &b2);
        nb = (b1 >= 0 && b2 >= 0);
        VERIFIER(nb, "creation RAG: regions adjacentes trouvees");
        VERIFIER(cout >= 0.0, "creation RAG: cout non negatif");
    }

    RAG_liberer(rag);
    DEFAIRE_image(img);
}

static void test_fusion_et_moyenne(void)
{
    /*
     * 2 blocs cote a cote (2x1 blocs sur une image 2x1) avec valeurs 10 et 30.
     * Apres fusion, la moyenne doit etre 20.
     */
    const int pixels[2] = {10, 30};
    image img = creer_image_niveaux_de_gris(2, 1, pixels);
    RAG rag = creer_RAG(img, 2, 1);
    int b1 = -1, b2 = -1;
    double cout;
    int couleur[3];

    cout = RAG_donner_regions_proches(rag, &b1, &b2);
    VERIFIER(b1 == 0 && b2 == 1, "fusion: paire la plus proche (0,1)");
    /* cout = (1*1)/(1+1) * (10-30)^2 = 0.5 * 400 = 200 */
    VERIFIER_DOUBLE(200.0, cout, 1e-6, "fusion: cout de Ward attendu");

    RAG_fusionner_regions(rag, b1, b2);
    RAG_normaliser_parents(rag);
    RAG_donner_couleur_moyenne(rag, 0, couleur);
    VERIFIER(couleur[0] == 20, "fusion: couleur moyenne apres fusion");
    RAG_donner_couleur_moyenne(rag, 1, couleur);
    VERIFIER(couleur[0] == 20, "fusion: bloc fusionne pointe vers meme moyenne");

    RAG_liberer(rag);
    DEFAIRE_image(img);
}

static void test_effectuer_fusions_seuil(void)
{
    /*
     * 2x1 blocs, valeurs 10 et 30, cout=200.
     * seuil 100 => pas de fusion. seuil 300 => fusion.
     */
    const int pixels_a[2] = {10, 30};
    image img_a = creer_image_niveaux_de_gris(2, 1, pixels_a);
    RAG rag_a = creer_RAG(img_a, 2, 1);
    int couleur[3];

    effectuer_fusions(rag_a, 100.0);
    RAG_normaliser_parents(rag_a);
    RAG_donner_couleur_moyenne(rag_a, 0, couleur);
    VERIFIER(couleur[0] == 10, "seuil bas: bloc 0 non fusionne");
    RAG_donner_couleur_moyenne(rag_a, 1, couleur);
    VERIFIER(couleur[0] == 30, "seuil bas: bloc 1 non fusionne");
    RAG_liberer(rag_a);
    DEFAIRE_image(img_a);

    {
        const int pixels_b[2] = {10, 30};
        image img_b = creer_image_niveaux_de_gris(2, 1, pixels_b);
        RAG rag_b = creer_RAG(img_b, 2, 1);
        effectuer_fusions(rag_b, 300.0);
        RAG_normaliser_parents(rag_b);
        RAG_donner_couleur_moyenne(rag_b, 0, couleur);
        VERIFIER(couleur[0] == 20, "seuil haut: blocs fusionnes (moyenne)");
        RAG_liberer(rag_b);
        DEFAIRE_image(img_b);
    }
}

int main(void)
{
    printf("Lancement des tests unitaires...\n");

    test_moments_bloc_entier();
    test_moments_quatre_blocs();
    test_creation_rag();
    test_fusion_et_moyenne();
    test_effectuer_fusions_seuil();

    printf("\nTests executes: %d\n", tests_executes);
    printf("Tests echoues: %d\n", tests_echoues);

    if (tests_echoues != 0) {
        return 1;
    }
    printf("Tous les tests sont passes.\n");
    return 0;
}
