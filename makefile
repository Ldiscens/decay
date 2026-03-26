build:
	gfortran -c constants.f90
	gfortran -c utils.f90
	gfortran -c isotope.f90
	gfortran -c composition.f90
	gfortran -c tests.f90
	gfortran constants.o utils.o isotope.o composition.o tests.o main.f90 -o test

clean:
	rm *.o
	rm *.mod
	rm test
