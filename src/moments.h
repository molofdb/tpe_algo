#ifndef MOMENTS_H
#define MOMENTS_H

#include <image.h>

/*
 * Calcule les moments d'ordre 0,1,2 des pixels du block "block".
 * n : nombre de blocks par ligne (colonnes de la partition)
 * m : nombre de blocks par colonne (lignes de la partition)
 * M0 : nombre de pixels dans le block
 * M1 : somme des intensites/couleurs (taille 3, index 0 utilise en gris)
 * M2 : somme des carres des intensites/couleurs (taille 3)
 */
extern void give_moments(image img, int block, int n, int m,
                         int *M0, double *M1, double *M2);

#endif
