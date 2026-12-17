#include <stdio.h>                                                              
#include <stdlib.h>                                                             
#include <string.h>                                                             
#include "slu_ddefs.h"                                                          
#include "superlu.h"  

int solve_superlu(int n, int *ia, int *ja, double *a, double *b, double *x){

    SuperMatrix A, B, L, U; // les matrices "enveloppe" qui contiennent toute l'information (en pointeur)

    superlu_options_t options;                                                  /* IA */
    SuperLUStat_t stat;                                                         /* IA */
    int *permut_col, *permut_lign;           //pointeurs vers les tableaux qui encodent les permutations 
    int_t info; // infos sur comment s'est passé la procédure
    permut_col = malloc(n*sizeof(int));
    permut_lign = malloc(n*sizeof(int));

    //test des malloc
    if(permut_col == 0 || permut_lign==0){
        printf("ERREUR de mémoire\n");
        free(permut_col), free(permut_lign);
        return 1; 
    }
     memcpy(x, b, n * sizeof(double));     /* IA */
                                           
    /* A en stockage par lignes (SLU_NR), réels double (SLU_D), générale (SLU_GE) */ /* IA */
    dCreate_CompRow_Matrix(&A, n, n, ia[n], a, ja, ia, SLU_NR, SLU_D, SLU_GE);  /* IA */
    /* B : vecteur colonne (n x 1), dense, qui pointe vers x */                 /* IA */
    dCreate_Dense_Matrix(&B, n, 1, x, n, SLU_DN, SLU_D, SLU_GE);                /* IA */

    set_default_options(&options);                                              /* IA */
    StatInit(&stat);                                                            /* IA */

    /* factorisation LU + résolution */                                         /* IA */
    dgssv(&options, &A, permut_col, permut_lign, &L, &U, &B, &stat, &info);              /* IA */

    /* libération (A et B ne possèdent pas les tableaux ia, ja, a, x) */        /* IA */
    Destroy_SuperMatrix_Store(&A);                                              /* IA */
    Destroy_SuperMatrix_Store(&B);                                              /* IA */
    Destroy_SuperNode_Matrix(&L);                                               /* IA */
    Destroy_CompCol_Matrix(&U);                                                 /* IA */
    StatFree(&stat);                                                            /* IA */
    free(permut_lign); free(permut_col);                                                 /* IA */

    // test d'info pour voir si tout s'est bien passé
    if(info!=0){
        printf("\nERREUR : la factorisation n'a pas fonctionné info = %d", info);
        return 1; 

    }
    return 0;

}