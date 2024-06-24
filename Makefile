HOMEL=$(PWD)    
BIN=$(HOMEL)//bin
IDIR=-I.   -Inicksrc


ND = nicksrc
NLIB = $(ND)/libnick.a


override LDLIBS +=  -lm -lgsl -lblas  -lncurses -lz $(NLIB)
override CFLAGS += -c -g -p  -Wimplicit  $(IDIR)  

## Harvard O2 
override CFLAGS += -I/n/app/openblas/0.2.19/include -I/n/app/gsl/2.3/include
override LDFLAGS += -g -L/n/app/openblas/0.2.19/lib -L/n/app/gsl/2.3/lib/ 


override CFLAGS += -g -pg -DHAVE_CONFIG_H -Wimplicit-int -g -pg -D_IOLIB=2

PROGS = histmake damagescore pullit multimerge merge_transpose transpose convertf mergeit geno_single  grabpars nickhash fxtract

all: $(ND) $(PROGS) script

.PHONY: clean clobber $(ND) script

$(ND):
	$(MAKE) -C $(ND) 

script:
	$(MAKE) -C script

TOP = ../bin 

histmake:  histmake.o popsubs.o admutils.o faidx.o razf.o cigsubs.o $(NLIB)
damagescore:  damagescore.o popsubs.o admutils.o faidx.o razf.o pmdsubs.o cigsubs.o mcio.o geno.o $(NLIB)
pullit:  pullit.o popsubs.o mcio.o admutils.o pmd.o faidx.o razf.o geno.o cigsubs.o $(NLIB)
multimerge: multimerge.o mcio.o admutils.o egsubs.o geno.o $(NLIB)
merge_transpose: merge_transpose.o geno.o
transpose: transpose.o geno.o
geno_single: geno_single.o geno.o
grabpars:	grabpars.o
nickhash:  nickhash.o admutils.o faidx.o razf.o cigsubs.o  $(NLIB)
## h2d.o exclude.o

convertf: convertf.o mcio.o admutils.o egsubs.o h2d.o exclude.o geno.o
mergeit: mergeit.o mcio.o admutils.o egsubs.o h2d.o exclude.o geno.o
mtcount:  mtcount.o popsubs.o admutils.o faidx.o razf.o


clean:
	$(MAKE) -C $(ND) clean
	rm -f *.o 

clobber: clean
	$(MAKE) -C $(ND) clobber
	rm -f $(PROGS)

install:	all fxtract
	cp $(PROGS) $(TOP)
	cp -r script $(TOP) 

uninstall:
	rm -f $(TOP)/*

