CFLAGS= -c -g -p -Wimplicit -I.

OBJ=strsubs.o sortit.o vsubs.o statsubs.o linsubs.o getpars.o xsearch.o gauss.o gds.o

all: libnick.a

.PHONY: clean clobber

libnick.a:	$(OBJ)
	ar -r libnick.a $(OBJ)

clean:  
	rm -f *.o
	rm -f core

clobber:   clean
	rm  -f  libnick.a 
