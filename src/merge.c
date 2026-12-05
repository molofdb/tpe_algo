#include <stdio.h>
#include <stdlib.h>

#include "merge.h"
#include "moments.h"

/*
 * perform_merge:
 * Iteratively merges the two closest regions until the minimum fusion cost
 * exceeds the given threshold. The threshold is compared to the Ward-like
 * quadratic error increase:
 *   delta = (M0i*M0j)/(M0i+M0j) * ||mu_i - mu_j||^2
 * (sum over channels). This directly measures the increase of squared error.
 */
void perform_merge(RAG rag, double threshold)
{
    int b1 = -1;
    int b2 = -1;
    double cost;

    if (rag == NULL) return;

    for (;;) {
        cost = RAG_give_closest_region(rag, &b1, &b2);
        if (b1 < 0 || b2 < 0) {
            /* no more mergeable adjacent regions */
            break;
        }
        if (cost > threshold) {
            break;
        }
        RAG_merge_region(rag, b1, b2);
    }
}

/*
 * create_output_image:
 * Builds an output image where each block is filled with the mean color of
 * its root region.
 */
image create_output_image(RAG rag)
{
    image input = RAG_give_image(rag);
    int L = image_give_largeur(input);
    int H = image_give_hauteur(input);
    int dim = image_give_dim(input);
    int n = RAG_give_nb_cols(rag);
    int m = RAG_give_nb_rows(rag);
    image out;
    int i;

    out = FAIRE_image();
    image_initialize(out, dim, L, H);

    for (i = 0; i < n * m; i++) {
        int row = i / n;
        int col = i % n;
        int bw = L / n;
        int bh = H / m;
        int x0 = col * bw;
        int y0 = row * bh;
        int x1 = (col == n - 1) ? L : (col + 1) * bw;
        int y1 = (row == m - 1) ? H : (row + 1) * bh;
        int color[3];
        int x, y;

        RAG_give_mean_color(rag, i, color);

        for (y = y0; y < y1; y++) {
            for (x = x0; x < x1; x++) {
                Point p;
                /* image_move_to expects COORDX=column, COORDY=row */
                COORDX(p) = x;
                COORDY(p) = y;
                image_move_to(out, &p);
                image_ecrire_pixel(out, color);
            }
        }
    }

    return out;
}
