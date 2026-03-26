build:
	gfortran -c constants.f90
	gfortran -c utils.f90
	gfortran -c isotope.f90
	gfortran -c composition.f90
	gfortran -c chain_file_handler.f90
	gfortran -c chain.f90
	gfortran -c decay_matrix_manip.f90
	gfortran -c tests.f90
	gfortran constants.o utils.o isotope.o composition.o chain.o chain_file_handler.o decay_matrix_manip.o tests.o main.f90 -o test

clean:
	rm *.o
	rm *.mod
	rm test
