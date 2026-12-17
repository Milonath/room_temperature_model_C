

# librairies de SuiteSparse
L1 = SuiteSparse/UMFPACK/Lib/libumfpack.a
L2 = SuiteSparse/CHOLMOD/Lib/libcholmod.a 
L3 = SuiteSparse/AMD/Lib/libamd.a 
L4 = SuiteSparse/CAMD/Lib/libcamd.a  
L5 = SuiteSparse/COLAMD/Lib/libcolamd.a 
L6 = SuiteSparse/CCOLAMD/Lib/libccolamd.a 
L7 = SuiteSparse/metis-4.0/libmetis.a
L8 = SuiteSparse/SuiteSparse_config/libsuitesparseconfig.a
# SuperLU (Mac/Homebrew). Sous Linux : sudo apt install libsuperlu-dev, puis SLU_INC = -I/usr/include/superlu et SLU_LIB = (vide)
SLU_INC = -I/opt/homebrew/opt/superlu/include 
SLU_LIB = -L/opt/homebrew/opt/superlu/lib

LIB = $(L1) $(L2) $(L3) $(L4) $(L5) $(L6) $(L7) $(L8) -lm -lblas -llapack $(SLU_LIB) -lsuperlu

COPT = -O3 -Wall

default: main

clean: 
	rm -f *.o 
	rm -f main

main: main.c prob.o time.o umfpack.o residu.o plot.o rho.o stats.o superlu.o
	cc $(COPT) $^ -o $@ $(LIB)

umfpack.o: umfpack.c
	cc $(COPT) -c $< -o $@ -ISuiteSparse/UMFPACK/Include \
  -ISuiteSparse/SuiteSparse_config  -ISuiteSparse/AMD/Include

%.o: %.c
	cc $(COPT) -c $< -o $@

superlu.o: superlu.c
	cc $(COPT) -c $< -o $@ $(SLU_INC)