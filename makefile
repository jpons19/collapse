# macro definitions

F77 = gfortran -O
#F77 = f77 -O
NAME = nscollapse

BASE = /Users/jose/HYDRO/COLLAPSE
OBJD = $(BASE)/obj
SRCD = $(BASE)/src
EXEC = $(BASE)/rlseos

VPATH = $(OBJD):$(SRCD)

OBJS =	main.o avance.o courant.o output.o source.o rlnlx.o fluxes.o \
	getvf.o bounds.o modin.o metric.o eos.o \
	captures.o advecnu.o lseos_v2.6.o

$(NAME) : $(OBJS)
	@echo building executable
	cd $(OBJD); $(F77) -o $(EXEC) $(OBJS)

.f.o:
	@echo building $*.o
	cd $(OBJD); $(F77) -c $<

clean  :
	rm -f obj/*.o  rlseos



