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

PROGS = histmake damagescore pullit multimerge merge_transpose transpose convertf mergeit geno_single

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
## h2d.o exclude.o

convertf: convertf.o mcio.o admutils.o egsubs.o h2d.o exclude.o geno.o
qdam:  qdam.o popsubs.o admutils.o faidx.o razf.o  pmdsubs.o 
qpull:  qpull.o popsubs.o mcio.o admutils.o pmd.o faidx.o razf.o
xhist1: xhist1.o  
mtcount:  mtcount.o popsubs.o admutils.o faidx.o razf.o

##################################################
easylite: easylite.o  mcio.o egsubs.o admutils.o  ldsubs.o  badpairs.o qpsubs.o regsubs.o h2d.o
qqconvertf: qqconvertf.o mcio.o admutils.o egsubs.o h2d.o exclude.o
hetest:   hetest.o mcio.o admutils.o egsubs.o h2d.o exclude.o
hudson4:   hudson4.o mcio.o admutils.o egsubs.o h2d.o exclude.o

testfit:   testfit.o gslopt.o 


mergeprob: mergeprob.o mcio.o admutils.o egsubs.o h2d.o exclude.o

mergeit: mergeit.o mcio.o admutils.o egsubs.o h2d.o exclude.o geno.o
cpulldown: cpulldown.o mcio.o admutils.o $(sam_OBJ) 
cpoly: cpoly.o mcio.o admutils.o $(sam_OBJ) 
cascertain: cascertain.o mcio.o admutils.o $(sam_OBJ) 
qpdslow:      qpdslow.o mcio.o admutils.o qpsubs.o egsubs.o regsubs.o
f4prob:      f4prob.o mcio.o admutils.o  qpsubs.o regsubs.o egsubs.o f4emsubs.o poly.o eigsubs.o eigx.o
f4prob2:     f4prob2.o mcio.o admutils.o  qpsubs.o regsubs.o egsubs.o f4subs.o poly.o eigsubs.o eigx.o
qqprob2:     qqprob2.o mcio.o admutils.o  qpsubs.o regsubs.o egsubs.o qqsubs.o poly.o eigsubs.o eigx.o
f4em:      f4em.o  ldsubs.o  
oldf4em:      oldf4em.o  ldsubs.o  
baseprog:      baseprog.o mcio.o admutils.o badpairs.o qpsubs.o egsubs.o regsubs.o
countquad:      countquad.o mcio.o admutils.o badpairs.o qpsubs.o egsubs.o regsubs.o
fastls:        fastls.o mcio.o admutils.o  qpsubs.o egsubs.o regsubs.o
cntmonox:      cntmonox.o mcio.o admutils.o badpairs.o qpsubs.o egsubs.o regsubs.o
prob2vcf:      prob2vcf.o mcio.o admutils.o badpairs.o qpsubs.o egsubs.o regsubs.o
qpf4sp:		qpf4sp.o qpsubs.o mcio.o ldsubs.o admutils.o  egsubs.o regsubs.o
qpf3sp:		qpf3sp.o qpsubs.o mcio.o ldsubs.o admutils.o  egsubs.o regsubs.o
qpadmsp:	qpadmsp.o qpsubs.o mcio.o ldsubs.o admutils.o  f4rank.o egsubs.o regsubs.o eigsubs.o eigx.o


pulldown:  pulldown.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)
newpulldown:  newpulldown.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)
yfasta:  yfasta.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)
mkymask:  mkymask.o admutils.o $(sam_OBJ)
qqpulldown:  qqpulldown.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)
qqnewpulldown:  qqnewpulldown.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)
pullfilter:  pullfilter.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)

pullad:  pullad.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)
qqpullad:  qqpullad.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)
pullad320:  pullad320.o popsubs.o mcio.o admutils.o pmd.o $(sam_OBJ)

pullthresh:  pullthresh.o  
buildpost:  buildpost.o  

regvec:     regvec.o  regsubs.o

clean:
	$(MAKE) -C $(ND) clean
	rm -f *.o 

clobber: clean
	$(MAKE) -C $(ND) clobber
	rm -f $(PROGS)

install:	all 
	cp $(PROGS) $(TOP)

uninstall:
	rm -f $(TOP)/*

