#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

#include "RAG.h"
#include "moments.h"

static cellule cellule_create(int block, cellule next) {
    cellule c = (cellule)malloc(sizeof(struct cellule));
    if (c == NULL) {
        fprintf(stderr, "malloc failed\n");
        exit(1);
    }
    c->block = block;
    c->next = next;
    return c;
}

static void list_free(cellule c) {
    while (c != NULL) {
        cellule n = c->next;
        free(c);
        c = n;
    }
}

/* Insert v into a sorted list (ascending) if not already present. */
static cellule list_insert_sorted_unique(cellule head, int v) {
    cellule prev;
    cellule cur;
    if (head == NULL || v < head->block) {
        if (head != NULL && head->block == v) return head;
        return cellule_create(v, head);
    }
    if (head->block == v) return head;
    prev = head;
    cur = head->next;
    while (cur != NULL && cur->block < v) {
        prev = cur;
        cur = cur->next;
    }
    if (cur != NULL && cur->block == v) return head;
    prev->next = cellule_create(v, cur);
    return head;
}

/*
 * Build a sorted unique list from two lists, excluding exclude1/exclude2.
 * Resolves elements through father[] (roots) so stale entries don't pollute.
 * Consumes (frees) nodes from both lists.
 */
static cellule merge_neighbor_lists(RAG rag, cellule a, cellule b, int exclude1, int exclude2) {
    cellule result = NULL;
    cellule rest = a;
    int pass = 0;
    /* process both lists */
    for (pass = 0; pass < 2; pass++) {
        rest = (pass == 0) ? a : b;
        while (rest != NULL) {
            cellule take = rest;
            int v = take->block;
            rest = rest->next;
            /* resolve to root in case of stale entry */
            while (rag->father[v] != v) v = rag->father[v];
            if (v == exclude1 || v == exclude2) {
                free(take);
                continue;
            }
            /* insert into result sorted unique */
            /* reuse take node? easier to just insert value and free take */
            free(take);
            result = list_insert_sorted_unique(result, v);
        }
    }
    return result;
}

static int find_root(RAG rag, int i) {
    while (rag->father[i] != i) {
        i = rag->father[i];
    }
    return i;
}

RAG create_RAG(image img, int n, int m) {
    int nb = n * m;
    int i;
    RAG rag;

    rag = (RAG)malloc(sizeof(struct RAG));
    if (rag == NULL) {
        fprintf(stderr, "malloc failed\n");
        exit(1);
    }
    rag->nb_blocks = nb;
    rag->nb_cols = n;
    rag->nb_rows = m;
    rag->img = img;
    rag->erreur_partition = 0.0L;

    rag->m = (moments)malloc(sizeof(struct moments) * (size_t)nb);
    rag->father = (int *)malloc(sizeof(int) * (size_t)nb);
    rag->neighbors = (cellule *)malloc(sizeof(cellule) * (size_t)nb);
    if (rag->m == NULL || rag->father == NULL || rag->neighbors == NULL) {
        fprintf(stderr, "malloc failed\n");
        exit(1);
    }

    for (i = 0; i < nb; i++) {
        int row = i / n;
        int col = i % n;
        int M0 = 0;
        double M1[3] = {0.0, 0.0, 0.0};
        double M2[3] = {0.0, 0.0, 0.0};
        give_moments(img, i, n, m, &M0, M1, M2);
        rag->m[i].M0 = M0;
        rag->m[i].M1[0] = M1[0]; rag->m[i].M1[1] = M1[1]; rag->m[i].M1[2] = M1[2];
        rag->m[i].M2[0] = M2[0]; rag->m[i].M2[1] = M2[1]; rag->m[i].M2[2] = M2[2];
        rag->father[i] = i;
        rag->neighbors[i] = NULL;

        /* store only neighbors with index > i (right and below) */
        if (col < n - 1) {
            rag->neighbors[i] = list_insert_sorted_unique(rag->neighbors[i], i + 1);
        }
        if (row < m - 1) {
            rag->neighbors[i] = list_insert_sorted_unique(rag->neighbors[i], i + n);
        }
    }

    /* initial partition error: sum (M2 - M1^2/M0) over blocks and channels */
    for (i = 0; i < nb; i++) {
        int k;
        int dim = image_give_dim(img);
        for (k = 0; k < dim; k++) {
            double mu = (rag->m[i].M0 > 0) ? (rag->m[i].M1[k] / (double)rag->m[i].M0) : 0.0;
            rag->erreur_partition += (long double)(rag->m[i].M2[k] - (double)rag->m[i].M0 * mu * mu);
        }
    }

    return rag;
}

static double fusion_cost(RAG rag, int i, int j) {
    /* cost = (M0i*M0j)/(M0i+M0j) * ||mu_i - mu_j||^2 */
    double m0i = (double)rag->m[i].M0;
    double m0j = (double)rag->m[j].M0;
    double denom = m0i + m0j;
    double factor;
    double dist2 = 0.0;
    int k;
    int dim = image_give_dim(rag->img);

    if (denom == 0.0) return 0.0;
    factor = (m0i * m0j) / denom;
    for (k = 0; k < dim; k++) {
        double mui = rag->m[i].M1[k] / m0i;
        double muj = rag->m[j].M1[k] / m0j;
        double d = mui - muj;
        dist2 += d * d;
    }
    return factor * dist2;
}

double RAG_give_closest_region(RAG rag, int *b1, int *b2) {
    int i;
    double best = DBL_MAX;
    int best_i = -1;
    int best_j = -1;

    for (i = 0; i < rag->nb_blocks; i++) {
        cellule prev = NULL;
        cellule cur;

        if (rag->father[i] != i) continue;

        cur = rag->neighbors[i];
        while (cur != NULL) {
            int root = find_root(rag, cur->block);

            /* Replace neighbor by its father/root before cost computation (per spec). */
            cur->block = root;

            if (root == i) {
                /* self-adjacency: remove */
                cellule tmp = cur;
                if (prev == NULL) {
                    rag->neighbors[i] = cur->next;
                    cur = rag->neighbors[i];
                } else {
                    prev->next = cur->next;
                    cur = prev->next;
                }
                free(tmp);
                continue;
            }

            /* Remove duplicate roots in this list (can appear after lazy updates). */
            {
                cellule scan = rag->neighbors[i];
                int seen = 0;
                while (scan != cur) {
                    if (scan->block == root) { seen = 1; break; }
                    scan = scan->next;
                }
                if (seen) {
                    cellule tmp = cur;
                    if (prev == NULL) {
                        rag->neighbors[i] = cur->next;
                        cur = rag->neighbors[i];
                    } else {
                        prev->next = cur->next;
                        cur = prev->next;
                    }
                    free(tmp);
                    continue;
                }
            }

            /* Evaluate pair once: only when i is the smaller index to avoid double counting. */
            if (i < root) {
                double cost = fusion_cost(rag, i, root);
                if (cost < best) {
                    best = cost;
                    best_i = i;
                    best_j = root;
                }
            } else {
                /* root < i: evaluate here because the other side may not list i. */
                double cost = fusion_cost(rag, root, i);
                if (cost < best) {
                    best = cost;
                    best_i = root;
                    best_j = i;
                }
            }

            prev = cur;
            cur = cur->next;
        }
    }

    if (b1) *b1 = best_i;
    if (b2) *b2 = best_j;
    return best;
}

void RAG_merge_region(RAG rag, int i, int j) {
    int k;
    int keep, drop;
    cellule li;
    cellule lj;

    if (i < 0 || i >= rag->nb_blocks || j < 0 || j >= rag->nb_blocks) return;
    if (i == j) return;

    /* ensure we work on roots */
    i = find_root(rag, i);
    j = find_root(rag, j);
    if (i == j) return;

    /* keep the larger index as parent (matches PDF example: father[21]=22) */
    if (i < j) { keep = j; drop = i; }
    else { keep = i; drop = j; }

    /* update moments on keep */
    rag->m[keep].M0 += rag->m[drop].M0;
    for (k = 0; k < 3; k++) {
        rag->m[keep].M1[k] += rag->m[drop].M1[k];
        rag->m[keep].M2[k] += rag->m[drop].M2[k];
    }

    /* father of drop points to keep */
    rag->father[drop] = keep;

    /* merge neighbor lists: N_keep = (N_keep U N_drop) - {keep, drop} */
    li = rag->neighbors[drop];
    lj = rag->neighbors[keep];
    rag->neighbors[drop] = NULL;
    rag->neighbors[keep] = merge_neighbor_lists(rag, li, lj, keep, drop);
}

void RAG_normalize_parents(RAG rag) {
    int i;
    /* Backward pass: replace parent[i] by parent[parent[i]].
     * Because merges always set father[drop] = keep with keep > drop, a backward
     * pass guarantees that parent[parent[i]] is already fully resolved. */
    for (i = rag->nb_blocks - 1; i >= 0; i--) {
        if (rag->father[i] != i) {
            rag->father[i] = rag->father[rag->father[i]];
        }
    }
    /* Safety pass for full compression */
    for (i = rag->nb_blocks - 1; i >= 0; i--) {
        while (rag->father[i] != rag->father[rag->father[i]]) {
            rag->father[i] = rag->father[rag->father[i]];
        }
    }
}

void RAG_give_mean_color(RAG rag, int k, int *color) {
    int root;
    int dim;
    int c;
    root = find_root(rag, k);
    dim = image_give_dim(rag->img);
    for (c = 0; c < dim; c++) {
        double mu = 0.0;
        if (rag->m[root].M0 > 0) {
            mu = rag->m[root].M1[c] / (double)rag->m[root].M0;
        }
        if (mu < 0.0) mu = 0.0;
        if (mu > 255.0) mu = 255.0;
        color[c] = (int)(mu + 0.5);
    }
    for (c = dim; c < 3; c++) color[c] = 0;
}

int RAG_give_nb_blocks(RAG rag) { return rag->nb_blocks; }
int RAG_give_nb_cols(RAG rag) { return rag->nb_cols; }
int RAG_give_nb_rows(RAG rag) { return rag->nb_rows; }
image RAG_give_image(RAG rag) { return rag->img; }
long double RAG_give_erreur_partition(RAG rag) { return rag->erreur_partition; }

void RAG_free(RAG rag) {
    int i;
    if (rag == NULL) return;
    if (rag->neighbors != NULL) {
        for (i = 0; i < rag->nb_blocks; i++) {
            list_free(rag->neighbors[i]);
        }
        free(rag->neighbors);
    }
    free(rag->m);
    free(rag->father);
    free(rag);
}
