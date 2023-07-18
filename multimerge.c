#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>

#include <nicklib.h>
#include <getpars.h>
#include <globals.h>
#include <xsearch.h>

#include "admutils.h"
#include "mcio.h"
#include "mcmcpars.h"
#include "egsubs.h"
#include "exclude.h"

int maxsnpnum = 1000 ; 
int maxindnum = 500 ; 


#define WVERSION   "100"



#define MAXFL  50
#define MAXSTR  512

extern int packmode;

char *trashdir = "/var/tmp";
extern int verbose;
int qtmode = NO;
Indiv **indivmarkers;
SNP **snpmarkers;
int numsnps, numindivs;

char *genotypename = NULL;
char *snpname = NULL;
char *genooutfilename = NULL;
char *indoutfilename = NULL;
char *indivname = NULL;
char *badsnpname = NULL;
char *goodsnpname = NULL;
char *badpairsname = NULL;
char *markername = NULL;
char *idname = NULL;
char *mergelistname = NULL ;

char **biglist ; 

char *outputname = NULL;
FILE *ofile;

double fakespacing = 0.0;

char unknowngender = 'U';

void readcommands (int argc, char **argv);
void dophyscheck (SNP ** snpm, int numsnps);
int loadxlist(char *fname, char **names, int *plen, int xtype) ;  

Indiv **bigindivs = NULL ; 
SNP **bigsnps = NULL ; 

void setbig(char **inames, char **snames, int ilen, int slen) ;

 typedef struct { 
   int index ; 
   int xtype ; 
 } XITEM ; 

int
main (int argc, char **argv)
{

  int i, j, k, g;
  SNP *cupt;
  Indiv *indx;
  char **inames, **snames, **stemnames ; 
  int numstem ; 
  numsnps = numindivs = 0 ; 
  char ss[MAXSTR], *sx ; 
  int rlen ;
  double y ;

  readcommands(argc, argv) ;

  ZALLOC(inames, maxindnum, char *) ;
  ZALLOC(snames, maxsnpnum, char *) ;

  if (mergelistname == NULL) fatalx("no mergelistname!\n") ;
  numstem = numlines(mergelistname) ; 
  ZALLOC(stemnames, numstem, char *) ; 
  numstem = getss(stemnames, mergelistname) ;
  printstrings(stemnames, numstem) ;
  for (i=0; i<numstem; ++i) { 
   sx = stemnames[i] ; 

   strcpy(ss, sx) ; strcat(ss, ".ind") ; inames[i] = strdup(ss) ; 
   strcpy(ss, sx) ; strcat(ss, ".snp") ; snames[i] = strdup(ss) ; 


  }
  printnl() ;
  printstrings(inames, numstem) ; 
  printnl() ;
  printstrings(snames, numstem) ; 
 
  ZALLOC(biglist, maxsnpnum  + maxindnum, char *) ;  

  setbig(inames, snames, numstem, numstem) ;  

  ZALLOC (bigindivs, numindivs, Indiv *);

  for (i = 0; i < numindivs; i++) {
    ZALLOC (bigindivs[i], 1, Indiv);
  }
  clearind (bigindivs, numindivs);

  ZALLOC (bigsnps, numsnps, SNP *);

  for (i = 0; i < numsnps; i++) {
    ZALLOC (bigsnps[i], 1, SNP);
    clearsnp (bigsnps[i]) ;
  }
 
  y = (double) (numindivs * 2) / (8 * (double) sizeof (char));
  rlen = nnint (ceil (y));
  
  setpack(rlen, numsnps) ;

  printf ("##end of run\n");
  return 0;
}

void setbig(char **inames, char **snames, int ilen, int slen) 
{
  char *fname ; 
  FILE *fff ;
  char **indnames,  **snpnames ; 
  int k, xilen = 0, xslen = 0 ; 

	// xtype 1 for Indiv 2 for SNP

  int tlen, thlen ; 

  tlen = maxindnum + maxsnpnum ; 
  thlen = 2*tlen ;
  xhinit(tlen) ; 
  ZALLOC(indnames, maxindnum, char *) ; 
  ZALLOC(snpnames, maxsnpnum, char *) ; 
  
  ZALLOC(biglist, tlen, char *) ;

  xslen = xilen = 0 ;
  for (k=0; k<ilen; ++k) { 
   fname = inames[k] ; 
   loadxlist(fname, indnames, &xilen, 1) ; 
   printnl() ; 
  }
  numindivs = xilen ;
  for (k=0; k<slen; ++k) { 
   fname = snames[k] ; 
   numsnps = loadxlist(fname, snpnames, &xslen, 2) ; 
   printnl() ; 
  }
  printstrings(snpnames, xslen) ; 
  numsnps = xslen ;



 return  ;



}
int loadxlist(char *fname, char **names, int *plen, int xtype) 
{ 
   int blen, len, nraw, n, k, t, x  ; 
   XITEM xitem, *xpt ;
   char **lnames, *sx ; 
   ENTRY zentry, *zpt ; 

   nraw  = numlines(fname) ; 
   ZALLOC(lnames, nraw, char *) ;
   n = getss(lnames, fname) ;

   zpt = &zentry ;
   xpt = &xitem ; 
   xpt -> xtype = xtype ;
   blen = len = *plen ; 
   if (xtype == 1) blen += maxsnpnum ;  

   for (k=0; k<n; ++k) { 
    sx = lnames[k] ;  
    xpt -> index = len ;      
    zentry.key = sx ;  
    zentry.data = xpt ; 
    if (xlookup(sx, FIND) < 0) { ;  
     xstore(sx, blen) ;  
     names[len] = strdup(sx) ;
     biglist[blen] = strdup(sx) ;
     ++len ;
     ++blen ; 
    }
//  printf("zzz\n") ; 
//  dumpxs() ;
   }

   *plen = len ;
   freeup(lnames, nraw) ;
   return len ; 

}

void
readcommands (int argc, char **argv)
{
  int i, haploid = 0;
  char *parname = NULL;
  phandle *ph;
  char str[5000];
  char *tempname;
  int n;

  while ((i = getopt (argc, argv, "p:vV")) != -1) {

    switch (i) {

    case 'p':
      parname = strdup (optarg);
      break;

    case 'v':
      printf ("version: %s\n", WVERSION);
      break;

    case 'V':
      verbose = YES;
      break;

    case '?':
      printf ("Usage: bad params.... \n");
      fatalx ("bad params\n");
    }
  }


  pcheck (parname, 'p');
  printf ("parameter file: %s\n", parname);
  ph = openpars (parname);
  dostrsub (ph);

/**
DIR2:  /fg/nfiles/admixdata/ms2
SSSS:  DIR2/outfiles 
genotypename: DIR2/autos_ccshad_fakes
eglistname:    DIR2/eurlist  
output:        eurout
*/
  getint (ph, "packmode:", &packmode);  // controls internals 

  getstring (ph, "mergelist:", &mergelistname);
  getstring (ph, "mergelistname:", &mergelistname);
  getint (ph, "maxsnpnum:", &maxsnpnum);
  getint (ph, "maxindnum:", &maxindnum);
  writepars (ph);
  closepars (ph);

}

void
dophyscheck (SNP ** snpm, int numsnps)
{
// catch places where physpos genpos are in opposite order
  SNP *cupt, *cuptold;
  int i;

  for (i = 0; i < numsnps; i++) {
    cupt = snpm[i];
    if (i == 0)
      cuptold = cupt;
    if (cupt->isfake)
      continue;
    if (cupt->ignore)
      continue;
    if (cupt->chrom == cuptold->chrom) {
      if (cupt->physpos < cuptold->physpos) {
        printf ("physcheck %20s %15s %12.3f %12.3f %13.0f %13.0f\n",
                cuptold->ID, cupt->ID,
                cuptold->genpos, cupt->genpos,
                cuptold->physpos, cupt->physpos);
      }
    }
    cuptold = cupt;
  }
}
