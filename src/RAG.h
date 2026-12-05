#ifndef RAG_H
#define RAG_H

#include <image.h>

typedef struct RAG *RAG; /* a mettre dans RAG.h */

struct moments {
    int M0;
    double M1[3];
    double M2[3];
};

typedef struct cellule *cellule;
typedef struct moments *moments;

struct cellule {
    int block;
    cellule next;
};

struct RAG {
    int nb_blocks;   /* number of blocks (n*m) */
    int nb_rows;     /* m */
    int nb_cols;     /* n */
    image img;
    long double erreur_partition; /* cumulative squared error of partition */
    moments m;       /* array of size nb_blocks */
    int *father;     /* array of size nb_blocks */
    cellule *neighbors; /* array of size nb_blocks */
};

extern RAG create_RAG(image img, int n, int m);
extern double RAG_give_closest_region(RAG rag, int *b1, int *b2);
extern void RAG_merge_region(RAG rag, int i, int j);
extern void RAG_normalize_parents(RAG rag);
extern void RAG_give_mean_color(RAG rag, int k, int *color);
extern int  RAG_give_nb_blocks(RAG rag);
extern int  RAG_give_nb_cols(RAG rag);
extern int  RAG_give_nb_rows(RAG rag);
extern image RAG_give_image(RAG rag);
extern long double RAG_give_erreur_partition(RAG rag);
extern void RAG_free(RAG rag);

#endif
