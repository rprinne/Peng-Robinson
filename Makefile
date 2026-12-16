FC = gfortran

CFLAGS = -O3

SOURCES = cubic.f90 constants.f90 pr_iterator.f90 pr.f90 main.f90
OBJECTS = $(subst .f90,.o,$(SOURCES))

PROGRAM = PR

$(PROGRAM): $(OBJECTS)
	$(FC) $(CFLAGS) -o $@ $^

%.o %.mod: %.f90
	$(FC) $(CFLAGS) -c -o $*.o $<
	@touch $@

pr_iterator.f90: constants.f90 cubic.f90
pr.f90: constants.f90 cubic.f90
main.f90: constants.f90 pr.f90

.PHONY: clean
clean:
	rm -rf *.o *.mod $(PROGRAM)