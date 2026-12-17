#include <stdio.h>
#include <stdlib.h>
#include "prob.h"
#include <math.h> // pour le NAN

// la structure du main : 
void plot(int mx, double *x){
    int k = (mx-1)/6; 
    int my = k*5+1;
    double h = 6.0/(mx-1);
    double T; 
    int num = 0;
    FILE *data = fopen("data.txt", "w"); 

    if (data == NULL) {
        printf("Erreur lors de l'ouverture du fichier data.txt\n");
        return;
    }
    for(int iy = 0; iy < my; iy++ ){    
        for(int ix = 0; ix < mx; ix++){
            if (type(mx, ix, iy) == PIECE){
                T = x[num];
                num++;
            }
            else if(type(mx, ix, iy) == PORTE){
                T = 20.0;
            }
            else if (type(mx, ix, iy) == FENETRE){
                T = 0.0;
            }
            else{
                T = NAN;
            }
            fprintf(data, "%g %g %g\n", ix*h, iy*h, T);
        }
        fprintf(data, "\n");
    }
    fclose(data);
    FILE *cmd = fopen("cmd.txt","w");
    if (cmd == NULL) {
        printf("Erreur lors de l'ouverture du fichier cmd.txt\n");
        return;
    }
    FILE *carte = fopen("carte.txt","w") ;
     if (carte == NULL) {
        printf("Erreur lors de l'ouverture du fichier carte.txt\n");
        return;
    }
    fprintf(cmd,
"set pm3d depthorder\n"
"set xyplane at 0\n"
"set xlabel 'x [m]'\n"
"set ylabel 'y [m]'\n"
"set zlabel 'T [°C]'\n"
"set view equal xy\n"
"set view 50, 220\n"
"splot 'data.txt' using 1:2:3 with pm3d notitle \n");
    fclose(cmd);
    system("gnuplot -persistent cmd.txt");
    fprintf(carte, "set view map\n"                     // IA
"set size ratio -1\n"                 // IA
"set xlabel 'x [m]'  \n"                //IA    
"set ylabel 'y [m]'     \n"             //IA    
"set cblabel 'T [°C]'   \n"             //IA
"set contour base       \n"             //IA    
"set cntrparam levels incremental 1,2,19\n"     //IA
"unset clabel\n"                        //IA
//"set cbrange [0:30]\n"
"splot 'data.txt' using 1:2:3 with pm3d notitle, 'data.txt' using 1:2:3 with lines nosurface lc 'black' notitle\n");          //IA

fclose(carte);
system("gnuplot -persistent carte.txt");

/*
Pour vérifier que la solution respecte les condition aux bords : 
il y a les CB de dirichlet (fenêtre et portes) qui disent que la temp au mur et aux fenêtres doit être constante (0°C et 20°C),
=> vérifiable facilement avec les couleurs sur le graphe 

Il y a les CB de Neumann (les murs doivent ne pas transférer de chaleur, ∂T/∂n = 0) :
=> on doit pas avoir de variations perpendiculairement aux murs => on trace les lignes isothermes et on vérifier qu'elles sont 
perpendicualires aux murs en parallèles aux fenetres et porte. 

l'affichage des isothermes se fait automatiquement :
set view map                        IA
set size ratio -1                   IA
set xlabel 'x [m]'                  IA    
set ylabel 'y [m]'                  IA    
set cblabel 'T [°C]'                IA
set contour base                    IA    
set cntrparam levels incremental 1,2,19     IA
unset clabel                        IA
splot 'data.txt' using 1:2:3 with pm3d notitle, 'data.txt' using 1:2:3 with lines nosurface lc 'black' notitle          IA

voir dans Temp_map_surface l'affichage des isothermes sur la carte des températures. on voit bien que CB sont respectées. 
*/
} 