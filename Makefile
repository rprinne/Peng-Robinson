FC = gfortran
CFLAGS = -O3 -Jobj

SOURCES = src/cubic.f90 src/constants.f90 src/pr_functions.f90 src/pr_iterator.f90 src/pr.f90 src/main.f90
OBJECTS = $(patsubst src/%.f90,obj/%.o,$(SOURCES))

PROGRAM = PR

$(PROGRAM): $(OBJECTS)
	$(FC) $(CFLAGS) -o $@ $^

obj/%.o: src/%.f90 | obj
	$(FC) $(CFLAGS) -c -o $@ $<

obj:
	mkdir -p obj

obj/pr_functions: obj/constants.f90
obj/pr_iterator.f90: obj/constants.f90 obj/cubic.f90 obj/pr_functions
obj/pr.f90: obj/constants.f90 obj/cubic.f90 obj/pr_functions
obj/main.f90: obj/constants.f90 obj/pr.f90

.PHONY: clean
clean:
	rm -rf obj $(PROGRAM)