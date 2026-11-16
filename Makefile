#*************************************************************************#
#                                                                         #
#  Program: Makefile                                                      #
#  Version: 2.0                                                           #
#  By: Mette Olufsen                                                      #
#  Date: 14. Jan. 1997                                                    #
#                                                                         # 
#  A makefile that ensures that all modules are linked together in the    #
#  right order.                                                           #
#*************************************************************************#

# FOR TYPICAL MAC
CXX=/opt/homebrew/bin/g++-15
#CXXFLAGS=-O2 -g -Wall -D_REENTRANT -mmacosx-version-min=15.0
CXXFLAGS=-g -O0 -Wall -D_REENTRANT -mmacosx-version-min=15.0

# FOR TYPICAL MAC (one or the other)
FC=/opt/homebrew/bin/gfortran-15
FFLAGS=-O2 -g -Wall -mmacosx-version-min=15.0
FLIBS=-lgfortran -lquadmath

LIBS=$(FLIBS) -lm

LDFLAGS=-O2

OBJS1=tools.o junction.o sor06.o arteries.o
OBJS2=impedance_sub.o impedance_init_sub.o root_imp.o f90_tools.o

MAIN=sor06

all: $(MAIN)

$(MAIN): $(OBJS1) $(OBJS2) 
	$(CXX) -o $(MAIN) $(LDFLAGS) $(OBJS1) $(OBJS2) $(LIBS)
	
sor06.o: sor06.c sor06.h
	$(CXX) -c $(CXXFLAGS) sor06.c

junction.o: junction.c junction.h arteries.h tools.h
	$(CXX) -c $(CXXFLAGS) junction.c
	
arteries.o: arteries.c arteries.h junction.h tools.h sor06.h
	$(CXX) -c $(CXXFLAGS) arteries.c
	
tools.o: tools.c tools.h
	$(CXX) -c $(CXXFLAGS) tools.c
		
root_imp.o: root_imp.f90 f90_tools.o
	$(FC) -c $(FFLAGS) root_imp.f90
	
f90_tools.o: f90_tools.f90
	$(FC) -c $(FFLAGS) f90_tools.f90
	
impedance_sub.o: impedance_sub.f90 f90_tools.o root_imp.o
	$(FC) -c $(FFLAGS) impedance_sub.f90
	
impedance_init_sub.o: impedance_init_sub.f90 f90_tools.o root_imp.o
	$(FC) -c $(FFLAGS) impedance_init_sub.f90
	
clean:
	-rm -f $(MAIN) *.o *.mod STnetwork* Zhat*
	
veryclean: clean
	-rm $(MAIN) a.out *.2d *~ STnetwork* *.txt Qin.dat 
