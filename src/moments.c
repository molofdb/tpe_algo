#include <stdio.h>
#include <stdlib.h>

#include "moments.h"

/*
 * Block numbering (0-based):
 * blocks are numbered left-to-right, top-to-bottom.
 * block p (0-based) is at row = p / n, col = p % n, where n is the number
 * of blocks per line (columns) and m the number of block rows.
 *
 * Neighbors of p (when they exist):
 *   above: p - n   (row > 0)
 *   below: p + n   (row < m-1)
 *   left:  p - 1   (col > 0)
 *   right: p + 1   (col < n-1)
 *
 * Pixel coordinates (top-left of block p):
 *   block width  bw = L / n, block height bh = H / m
 *   (x0, y0) = (col * bw, row * bh)
 * The last column/row absorbs the remainder so the whole image is covered.
 *
 * NOTE on image_get_pixel(img, i, j): in this module's implementation the
 * first argument is the row (i, 0..Hauteur-1) and the second the column
 * (j, 0..Largeur-1).
 */

void give_moments(image img, int block, int n, int m,
                  int *M0, double *M1, double *M2)
{
    int L = image_give_largeur(img);
    int H = image_give_hauteur(img);
    int dim = image_give_dim(img);
    int row, col;
    int x0, y0, x1, y1;
    int x, y, k;
    int bw, bh;

    if (n <= 0 || m <= 0 || img == NULL) {
        if (M0) *M0 = 0;
        if (M1) { M1[0] = M1[1] = M1[2] = 0.0; }
        if (M2) { M2[0] = M2[1] = M2[2] = 0.0; }
        return;
    }

    row = block / n;
    col = block % n;

    bw = L / n;
    bh = H / m;

    x0 = col * bw;
    y0 = row * bh;
    /* last column/row takes the remainder */
    x1 = (col == n - 1) ? L : (col + 1) * bw;
    y1 = (row == m - 1) ? H : (row + 1) * bh;

    *M0 = 0;
    M1[0] = M1[1] = M1[2] = 0.0;
    M2[0] = M2[1] = M2[2] = 0.0;

    for (y = y0; y < y1; y++) {
        for (x = x0; x < x1; x++) {
            /* image_get_pixel expects (row, col) = (y, x) */
            int *pix = image_get_pixel(img, y, x);
            (*M0)++;
            for (k = 0; k < dim; k++) {
                double v = (double)pix[k];
                M1[k] += v;
                M2[k] += v * v;
            }
        }
    }
    /* For grayscale (dim==1) M1[1],M1[2],M2[1],M2[2] stay 0. */
}
