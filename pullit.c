#include <stdio.h>



#include <string.h>
#include <unistd.h>
#include <math.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>

#include <nicklib.h>
#include <globals.h>
#include <mcmcpars.h>
#include <getpars.h>
#include <nicksam.h>

#include "faidx.h"
#include "admutils.h"
#include "mcio.h"  
#include "pmd.h"  
#include "popsubs.h" 
#include "cigsubs.h"  

#define WVERSION   "600"   
#define MAXL 150 
#define MINL 8 

// printcount added
// meandepth added
// depth > 100 counted as 100
// rgonly added
// single-stranded UDG added
// badrgname added 
// rgcount added
// printbadrgs added 
// printrghit  added
// rgmiss count added
// singlebam mode added (bamname:   sampname:) 
// snp alleles must be set valid
// readdepth added (big output file) ;
// qmmode added (hard check for damage)
// maxfullpops  1000 
// very long reads trapped 
// qmmode 3, 4 added
// -r  flag (-d flag) added :: replay mode from logfile
// qmmode 3 bugfix
// MAXPOPS 5000
// code cleaned for O2
//imprefnew db format (4 fields) upward compatible
// massive changes for adaptmode
// multiple groups supported
// rgsplit added  
// outbam added
// samtools path
// contamination estimate (Kay's idea) 
// doprintc
// doprinth removed
// reads past last position on array now get code -166 in calccount
// zcontamcat added + chromosomal jackknife estimate of contamination
// maxlen, minlen added
// useeprob (default NO) 
// killcpg added
// adaptthresh  (DR idea) 
// cpgonly added
// pubcigar added 
// rvcount, zcount added   99 => clip -> different place 
// verbosedip added ; 
// support for ispair 
// reverted to old code for pmd_pontus1
// mustcover added
// updated nicksrc;  cksnpdup added 
// cadj processing 

#define MAXFL  50   
#define MAXSSS  8192
#define MAXPOPS 5000
#define MAXRG 50000 

int pulldownmode = YES ; 
int printtable = NO ;
int prahist = YES ;
char **rglist ; 
int *rgpops, numrg ;

char *rgcatsname = NULL ;
int numrgcats = 1, numrgc = 0 ;  
char **rgclist = NULL ; 
int *rgcats = NULL ; 
int hasrggroup = YES ;
int *bglen ;
    
char **iublist = NULL ; 
int flipstrand = NO ;  // debug/test only
int tdebug = NO ;
int useeprob = NO ; 
int killcpg = NO ;
int cpgonly = NO ;
double adaptthresh = 0.01 ;
int usedamage = NO ;
int bqclip = 999 ;  

int *threshlo, *threshhi, *quallo ;
char *iubpops = NULL ;
int numiub = 0 ;
int majmode = NO ;
int jmode = NO ;
int qmmode = 0 ;  // 1 => UDG treated, 2 => UDG untreated
int printcount = NO ;
int printmemory = NO ;
int printthreshtable = NO ; 
int rgsplit = NO ;
int contaminationestimate = NO ;
int doprintc = NO ;
int minlen = MINL ;
int maxlen = MAXL ; 
int  readkodehist = YES ;  
int pubcigar = NO ; 
int bkode, *bklist  ; 
int verbosedip = NO ;
int printsymscore = YES ;
int indelsonly = NO ;
void printrkh() ;   
int basewindow = 0 ;

char **spaneltags, **spanels ; 
int  numpanels = 0 ;
char *snppanellistname = NULL ;

char *tempfilename = NULL ;
int deletetemp = YES ; 

KINFO **khlist, **kbhlist ; 

int khlen = 0 ; 
int kbhlen = 0 ;  

char *cadjustname = NULL ;
int undersample = YES ;  // only relevant if cadjname active 

int ultima = NO ;


int pullmode = YES ;  // for pmd
int nghgood , nghbad ; 

char *iubfile = "/home/np29/tables/hetfap.dblist" ;
char *dbfile = NULL ;
char *samxtra = NULL ;
char *readbam = NULL ; 
char *defstring = "default" ; // for threshtable 
char *bamname = NULL, *sampname = NULL, *newsampname = NULL  ;
char *readdepthname = NULL ;
int  singlebam = YES ;
int sampindex = -1 ;
int maxread = -1 ; 
char xregname[10], yregname[10] ;

char *polyref[1] ;  // poly seq name
char *polystring  = NULL; 
int  polylen ;
int polymask = NO ;   // not needed here
int ***zcount= NULL ; 
int **rvcount= NULL ;  // rvcount by MQ

char *parname = NULL ;
char *outparname = NULL ;
char *outthreshtable = NULL ;
char *oldlogfilename = NULL ; 

char *samtoolspath="/home/np29/o2bin/samtools" ; 

char *adapthist = NULL ;
char *rggroupname = NULL ; 
int  adaptmode = NO ;
double maxeeprob = .001 ; 
int necat = 6 ;
int numsnpvalids ; 
int ismale = NO  ; 


HISTS ***bighistlist  = NULL;  
HISTS ***bighistlistu  = NULL;  
HISTS ***bigh  = NULL; 

HISTS **bighist ;  

int  *bghlen, bighistlen ;

HISTINFO **histinfo  = NULL;  
HISTINFO **histinfou  = NULL;  
HISTINFO **hinfo  = NULL;  

int *****htable  = NULL; 
int *****htableu  = NULL; 
int *****htab  = NULL; 

int tcount = 0 ;

int rgonly = NO ; // yes prints rg group and quits
int keepdup = NO ; //checkread

double pontus_p = 0.3 ; 
double pontus_c = 0.01 ; 
double pontus_pi = 0.001 ; 

double pmdlo = -999 ;
double pmdhi = 999 ;

double errsum = 0, errnum = 1.0e-8 ; 

long numsurprise = 0 ;

char *udgmode = NULL ;
int udgtype = -1 ;
int paircheck = NO ;
int mustcover = YES ; 

extern enum outputmodetype outputmode  ;
extern int checksizemode ;
char *omode = "eigenstrat" ;
extern int packmode ;            //!< flag - input {is not,is} in packed mode
extern char *packgenos ;         //!< packed genotype data (packit.h)
extern char *packepath ;
extern long packlen;             //!< allocated size of packgenos data space
extern long rlen;                //!< number of bytes in packgenos space that each SNP's data occupies

char *trashdir = "/var/tmp" ;
extern int verbose  ;
int qtmode = NO ;
Indiv **indivmarkers;
SNP **snpmarkers ;
int numsnps, numindivs ; 
int rgmiss = 0 ;

char  *genotypename = NULL ;
char  *snpname = NULL ;

char *indoutfilename = NULL ;
char *snpoutfilename = NULL ;
char  *genooutfilename = NULL ;
char  *proboutfilename = NULL ;

char  *indivname = NULL ;

int checkmode = NO ;

char **samplist ; 
int nsamps ;

int minchrom = 1 ;
int maxchrom = 97 ;
int xchrom = -1 ;

char *reffasta = NULL ;

char *outputname = NULL ;
FILE *ofile ;

double fakespacing = 0.0 ;
char  unknowngender = 'U' ;

char *regname = NULL ;
char **iublist ;
char *regstring ; 
char *snpmark = NULL ; 
int reglen ;
int pmdthresh = NO ;

char *poplistname = NULL ;
char **poplist ;
char **rawpoplist ;
char **fullpoplist ;

char *badrgname = NULL ; 
char **badrglist ; 
int nbadrg = 0 ;

int npops=0, nfpops = 0 ; 
int seed = 0  ; 

int badg = 0, goodg = 0 ; 
long nrecout = 0 ; 

char *fasta ;

char *histfilename = NULL ;
char histf2[MAXSTR] ;
char *ref[1] ;  // ref seq name

READ  **readlist, *readpt, *readptx, *rpt ; 

THRESH *popthresh, *pthresh, *ppthresh ;
char *threshtable = NULL ;

int pquant = 10000 ;  // quantize error prob for output
double ypquant ;
int *perrhist, *pcovhist ;   
int maxmq, maxbq, nump, readedge = 10  ;
int **zcontamcat, ***chromcontamcat ;

  double pmdquant = 0.1 ;  
  int **pmdhist ; 
  double pmdqlo, pmdqhi ; 
  int npmdhist ;

char *outbam = NULL ;
int  onlygoodout = NO ;
int cest[4] ; 

int hd1, hd2, hd3, hd4 ;

void readcommands(int argc, char **argv) ;
long setgenoblank (SNP **snpmarkers, int numsnps, int numindivs)   ;
int readfa1(char *faname, char **pfasta, int *flen) ;
char *myfai_fetch(faidx_t *fai, char *reg, int  *plen) ;
int  mksamplist(char **samplist, Indiv **indivmarkers, int numindivs) ;
void loadreg(char *reg) ;   
void mkpop (char **rawpops, char **pops, int n) ;
void calccount(int ***countarr, double ***errstack, int firstsnp, int lastsnp) ;
void fixreg(int lo, int hi) ;
void  readthresh(char *threshtable, int npops) ;
void  cleanthresh(THRESH *pthresh)  ;
int getgtc(char cseq, char ccc[2])  ;
int getgt(int *aa) ;
int okdepth(int depth, THRESH *pthresh)  ;
int stripindivs(Indiv **indivmarkers, int numindivs) ;

void randomname(char **name) ; 
char *prntfile(char *iname, char *tagstring)  ;
int gtfile(char *bigname, char *outname, char *tagstring)  ;
int getfalist(char **poplist, int npops, char *dbfile, char **iublist)  ;
int checkread(READ *readpt)  ;
int setrgcat(int *rgcat, char **rglist, int numrg, char *rggroupname) ;
int getrgcat(int *rgcatlist, char **rglist, int numrg, char *rggroup)  ;
void makergcats(char *rrr, char *bamname)  ;
void zalh(int hd1, int hd2, int hd3, int hd4, int ncats)  ;
void zalhu(int hd1, int hd2, int hd3, int hd4, int ncats)  ;
int readhist(int maxmq, int maxbq, int nump, char *histname, HISTINFO **hinfos, int ***** htable, int numrgcats) ;
void clearhists(HISTS *hpt)  ;

void printc(int *perrhist, int *pcovhist, int n) ;
void long2hists(HISTS *hpt, long *a, int ncols)  ; 
void hists2long(HISTS *hpt, long *a)  ; 
void writerc(char *buff, int ret) ; 
int getgadapt(SNP *cupt)  ;
void printhistx(int ultmode) ; 

void closesam(char *inbam, char *outbam)  ;
void outbhdr(char *inbam, char *outbam)  ;
int addcest(int *cest, READ *readpt)  ;
int calccest(char *str, int *cest) ; 
double z2x2dev (double *a, double *dev) ;
void jackcontam(int **chromcontam) ;
void printahist(SNP **snpm, int nsnps) ;  
void printzcount() ;
int  getadaptinfo(HISTINFO ***phist, char *iname, int ultmode)  ;
void alloccadj(int ncat, int nedge)  ;
void loadcadj(double ****adjfac,  char *cadjname)  ;
int loadpanels(char *listname, char **spaneltags, char **spanels, SNP **snpmarkers, int numsnps) ;

double ****adjfac = NULL ;
 
FILE *samstream, *samout ;
void clearkh(KINFO *kpt)  ; 
void addkhist(int kode, int val)  ;
void addkbhist(int kode, int val)  ;
void printkinfo(KINFO **kh, int len)  ; 
int callsam()  ;
void printmem(char *str) ;

double maxeprob(HISTS *hpt, int r1, int r2)  ;
double eprob(HISTS *hpt, int r1, int r2)  ;

void printcover(char *tag, int *ccount)  ;
void calccover(SNP **snpmarkers, int numsnps, int panel, int *ccount) ;

int main(int argc, char **argv)
{

  int i, j, jj, k, d, kk, g, t, tt, ccheck, x, scheck ; 
  int pos, isnp, jsnp, gval ;
  SNP *cupt ;
  Indiv *indx ;
  char *refname = "Href" ;

  int numvind, nignore, numrisks = 1 ;
  int chrom, lastchrom = -1 ;  
  int firstsnp, rlen, mlen  ;
  int lastsnp, lensnp, oldlensnp  ; 
  int ***countarr, depth ;
  double  ***errstack ;
  char ss[MAXSTR] ;
  int numreads = 1 ;
  int *dsum, *dnum, *dcover ;
  int *rgcount ;
  int isok, t1, t2 ; 
  double meandepth, ymem ;
  FILE *readdfff = NULL, *fjunk ;
  char cc ;
  long lr, tr ; 
  int rcat ; 
  int nrows, ncols, n ; 
  int nsplit ; 
  char *spt[MAXFF] ;
  int adaptlines ;
  char *tsampname, *tbamname ;
  double **xx ;  
  char *polyname = "polymask" ;
  double y1, y2 ;
  int gadapt ;  
  int *ahist ;  
  int ccount[3] ; 
  pmdqlo = -5 ; 
  pmdqhi = 5 ; 
  npmdhist = (pmdqhi-pmdqlo) / pmdquant ; 
  ++npmdhist ;  
  pmdhist = initarray_2Dint(npmdhist, npmdhist, 0) ;


  ofile = stdout; 
  packmode = YES ;
  settersemode(YES) ;

  printf("executable: %s\n", argv[0]) ; 
  printf("version: %s\n", WVERSION) ; 
  printnl() ;

  readcommands(argc, argv) ;

  histfilename = adapthist ;
  if (histfilename == NULL) fatalx("no histfile!\n") ;

  if (fabs(pmdhi) < 100) usedamage = YES ; 
  if (fabs(pmdlo) < 100) usedamage = YES ; 


  if (usedamage == NO) { 
   pmdlo = -1000 ;
   pmdhi =  1000 ;
   printf("pmdscore not used!\n") ;
  }
  setomode(&outputmode, omode) ;
  if (cpgonly) killcpg = NO ;

  ZALLOC(khlist, 1000, KINFO *) ; 
  for (i=0; i<1000; ++i) { 
   ZALLOC(khlist[i], 1, KINFO) ; 
   clearkh(khlist[i]) ;
  }

  ZALLOC(bklist, 100, int) ; 
  ZALLOC(kbhlist, 100, KINFO *) ; 
  for (i=0; i<100; ++i) { 
   ZALLOC(kbhlist[i], 1, KINFO) ; 
   clearkh(kbhlist[i]) ;
  }

  nghgood = nghbad = 0 ;
  nump = readedge ;

  if (basewindow > 0) { 
   t = basewindow % 2 ; 
   if (t==0) ++basewindow ;  // force odd
  }


  cputime(0) ;
  calcmem(0) ;

  if (oldlogfilename != NULL) { 
    randomname(&outparname) ; 
    randomname(&outthreshtable) ;
//    printf("%s :: %s\n", outparname, outthreshtable) ; 
    t = gtfile(oldlogfilename, outparname, "paramfile") ;
    if (t<0) fatalx("failure to make parname from oldlogfile\n") ;
    t = gtfile(oldlogfilename, outthreshtable, "threshtable") ;
    if (t<0) fatalx("failure to make threshtable from oldlogfile\n") ;
    sprintf(ss, "%s -p %s -d %s", argv[0], outparname, outthreshtable) ;
    system(ss) ;
    return 0 ;
  }

  printnl() ;
  if (threshtable == NULL) fatalx("no threshtable\n") ;
  if (outputname != NULL) openit(outputname, &ofile, "w") ;

  if (bamname == NULL) fatalx("no bamname!\n") ;
  t = openit_trap(bamname, &fjunk, "r") ; 
  if (t==NO) fatalx("failed to open %s\n", bamname) ;
  fclose(fjunk) ;

  if (majmode) printf("majmode set\n") ;
  if (adapthist != NULL) adaptmode = YES ; 

  if (seed == 0) seed = filehash(parname) ; 
  SRAND(seed) ; 
  printf("seed: %d\n", seed) ;

  printf("adapthtresh: %10.4f\n", adaptthresh) ; 
  if (reffasta != NULL) printf("reference fasta: %s\n", reffasta) ;

  if (numchrom<0) numchrom = 22 ;  
  if (numchrom != 22)  printf("numchrom: %d\n", numchrom) ;
  sprintf(xregname, "%d", numchrom+1) ;  
  sprintf(yregname, "%d", numchrom+2) ;  

  prntfile(parname, "paramfile") ;
  if (printthreshtable) prntfile(threshtable, "threshtable") ;

  if (readdepthname != NULL)  openit(readdepthname, &readdfff, "w") ;

  if (snpname == NULL) fatalx("no snpname!\n") ;
  if (indivname == NULL) fatalx("no indivname!\n") ;

  numsnps = 
    getsnps(snpname, &snpmarkers, fakespacing,  NULL, &nignore, numrisks) ;

  fflush(stdout) ;

  if (snppanellistname != NULL) { 
   numpanels = numlines(snppanellistname) ; 
   ZALLOC(spanels, numpanels, char *) ;
   ZALLOC(spaneltags, numpanels, char *) ;
   numpanels = loadpanels(snppanellistname, spaneltags, spanels, snpmarkers, numsnps) ; 
  }

  t = 0 ;
  for (isnp = 0 ; isnp < numsnps; ++isnp) { 

   cupt = snpmarkers[isnp]  ; 
   cupt -> score = 1.0e12 ; //min erate 
   cupt -> weight = 1000 ;
   cupt -> esum = 0 ;
   cupt -> cbest = 'N' ;
   chrom = cupt -> chrom ;
   cupt -> tagnumber = 1000*1000*1000 ;  // used for pcovhist
   ccheck = YES ;
   if (chrom < minchrom) ccheck = NO  ;
   if (chrom > maxchrom) ccheck = NO  ;
   if ((xchrom>0) && (chrom != xchrom)) ccheck = NO  ;
   if (ccheck == NO)   { 
    cupt -> ignore = YES ;
    continue ;
   }
   ++t ;
  }
  numsnpvalids = t ; 
  printf("number of valid snps: %d\n", t) ;
  fflush(stdout) ;
  

  for (isnp = 0; isnp < numsnps ; ++isnp) { 
   cupt = snpmarkers[isnp]  ; 
   if (cupt -> ignore) continue ;
   isok = YES ;
   if (base2num(cupt -> alleles[0]) < 0) isok = NO ;
   if (base2num(cupt -> alleles[1]) < 0) isok = NO ;
   if (!isok) { 
    printf("funny allele.  snp %s dropped\n", cupt -> ID) ;
    cupt -> ignore = YES ;
   }
  }

// fakespacing 0.0 (default)

  numindivs = getindivs(indivname, &indivmarkers) ;
  ZALLOC(samplist, numindivs, char *) ;
  if (sampname != NULL) { 
    sampindex = -1 ;
    for (k=0; k<numindivs; ++k) { 
      indx = indivmarkers[k] ; 
      t = strcmp(sampname, indx -> ID) ; 
      if (t!=0) indx -> ignore = YES ; 
      if (t==0) sampindex = k ; 
    }
    if (sampindex < 0) fatalx("sampname %s not found in .ind file\n", sampname) ;
   }
   

  numsnps = rmsnps (snpmarkers, numsnps, NULL);
  numindivs = rmindivs (snpmarkers, numsnps, indivmarkers, numindivs);

  if (sampname != NULL) {
    sampindex = indindex(indivmarkers, numindivs, sampname) ; 
    indx = indivmarkers[sampindex] ; 
    if (indx -> gender == 'M') { 
     ismale = YES; // used for X, Y 
     printf("sample %s is male\n") ; 
    }
  }
  if (newsampname != NULL) strcpy(indx -> ID, newsampname) ;
  nsamps = mksamplist(samplist, indivmarkers, numindivs) ;
  poplist = samplist ;
  if ((singlebam) && (sampname == NULL)) fatalx("singlebam set but no sampname\n") ; 
  if ((singlebam) && (nsamps>1)) fatalx("singlebam set but nsamps > 1\n") ;
  if ((bamname == NULL) && (sampname != NULL)) fatalx("sampname set but not bamname\n") ; 

  
  printf("numsnps: %d  numindivs:  %d\n", numsnps, numindivs) ;
  fflush(stdout) ;

  if (reffasta != NULL) {   
   ref[0] = strdup(reffasta) ;
  }
  else {
   getfalist(&refname, 1, iubfile, ref) ;  // ref[0] is now reference fasta ;  
   reffasta = strdup(ref[0]) ;
  }

 printf("reference: %s\n", ref[0]) ; 

/**
   if (polymask) {
    getfalist(&polyname, 1, iubfile, polyref) ;  // ref[0] is now reference fasta ;  
    printf("polymask: %s\n", polyref[0]) ; 
   }
*/

  if (poplistname == NULL) poplistname = strdup(indivname) ;

   npops = numlines(poplistname) ;
   ZALLOC(poplist, npops, char *) ;
   ZALLOC(rawpoplist, npops, char *) ;
   ZALLOC(fullpoplist, MAXPOPS, char *) ;
   if (sampname == NULL) {
    npops = loadlist(rawpoplist, poplistname) ;
   }
   else {
    rawpoplist[0] = strdup(samplist[0]) ; 
    npops = 1 ;
   }

   mkpop(rawpoplist, poplist, npops) ;
   nfpops = mkfullpoplist(fullpoplist, NULL, rawpoplist, npops) ;

   ZALLOC(dsum, numindivs, int) ;
   ZALLOC(dnum, numindivs, int) ;
   ZALLOC(dcover, numindivs, int) ;

// must fix indivmarkers for missings.
  ZALLOC(popthresh, npops, THRESH) ;

  readthresh(threshtable, npops) ;
  ppthresh = &popthresh[0] ;  
 for (k=0; k<npops; ++k) {
    pthresh = &popthresh[k] ;
     printf("poplist: %2d %15s %3d %3d   %3d %3d",
        k, poplist[k], pthresh -> lomapthresh, pthresh -> himapthresh,
        pthresh -> quallo,  pthresh -> qualhi) ;
        printf("  %3d %3d", pthresh -> lobasedepth,  pthresh -> hibasedepth) ;
        printf("  %3d %3d", pthresh -> skiplength,  pthresh -> ispair) ;
        printnl() ;
  }


  if (udgtype >= 0) pmdthresh = YES ; 
 
  if (pmdthresh) clearpmdhist(npops) ;

  setgenoblank (snpmarkers,  numsnps,  numindivs)   ;

  ZALLOC(rglist, MAXRG, char *) ;
  ZALLOC(rgpops, MAXRG, int) ;

  nbadrg = 0 ;
  if (badrgname != NULL) { 
   nbadrg = numlines(badrgname) ; 
   ZALLOC(badrglist, nbadrg, char *) ; 
   nbadrg = loadlist(badrglist, badrgname) ;
  }

    ypquant = 1.0 / (double) pquant ; 
    ZALLOC(perrhist, pquant, int) ; 
    ZALLOC(pcovhist, pquant, int) ; 

   numrg = 0 ;
   ZALLOC(rgcount, npops, int) ;
   

  if (rgsplit) {  
   rgcatsname = mytemp("rggroups") ; 
   if (bamname == NULL) fatalx("no bamname!\n") ;
   makergcats(rgcatsname, bamname) ;
  }


  numrgcats = 1 ;  
  if (rgcatsname != NULL) {  
   t = numlines(rgcatsname) ;  
   ZALLOC(rgclist, t, char *) ; 
   ZALLOC(rgcats, t, int) ;  
   xx = initarray_2Ddouble(1, t, -1) ; 
   numrgc = getxxnames(&rgclist, xx, t, 1, rgcatsname) ;
   fixit(rgcats, xx[0], numrgc) ; 
   free2D(&xx, 1) ; 
   ivmaxmin(rgcats, numrgc, &numrgcats, NULL) ;  
   ++numrgcats ;  
   printnl() ; 
   printf("rgcats: %d\n", numrgcats) ;  
   hasrggroup = YES ;
   for (k=0; k< numrgc; ++k) { 
     printf("%30s %3d\n", rgclist[k], rgcats[k]) ;
   }
   printnl() ; 
  }
  else hasrggroup = NO ;



    numrgcats = getadaptinfo(&histinfo, adapthist, 0) ;          

    if (ultima) { 
     mkfname2(histf2, histfilename) ;
     getadaptinfo(&histinfou, histf2, 1) ;          
 //  enuf("for now!\n") ; 
   }


    if (cadjustname != NULL) { 
     alloccadj(numrgcats, readedge) ;
     loadcadj(adjfac, cadjustname) ; 
    }

   if (contaminationestimate) { 
    zcontamcat = initarray_2Dint(numrgcats, 4, 0) ;
    ZALLOC(chromcontamcat, numrgcats, int **) ; 
    for (k=0; k< numrgcats; ++k) {  
     chromcontamcat[k] = initarray_2Dint(numchrom+1, 4, 0) ;
    }
   }


   printf("maxmq: %d ", maxmq) ;
   printf("maxbq: %d ", maxbq) ;
   printnl() ;

   ivzero(cest, 4) ;  

   printhistx(0) ;

   if (ultima) printhistx(1) ;


  ivzero(bklist, 100) ; 

  if (rgonly) { 
   printf("##end of pullit(rgonly)\n") ;
   return 0 ;
  }

  countarr = NULL; lensnp = -1 ;
  errstack = NULL ;

  numreads = 2 ;
  ZALLOC(readlist, numreads, READ *) ; 
  ZALLOC(readlist[0], 1, READ) ; 
  readpt = readlist[0] ;
  cleanread(readpt) ;
  ZALLOC(readlist[1], 1, READ) ; 
  readptx = readlist[1] ;
  cleanread(readptx) ;
  readptx -> parent = readpt ;

   if (xchrom > 0) minchrom = maxchrom = xchrom ; 


  scheck = numsnps ; 

  for (isnp = 0 ; isnp < numsnps; ++isnp) { 
   cupt = snpmarkers[isnp]  ; 
   chrom = cupt -> chrom ;
   ccheck = YES ;
   if (chrom < minchrom) ccheck = NO  ;
   if (chrom > maxchrom) ccheck = NO  ;
   if ((xchrom>0) && (chrom != xchrom)) ccheck = NO  ;
   if (ccheck == NO)   { 
    cupt -> ignore = YES ;
    continue ;
   }
   if (chrom == lastchrom) continue ;
   lastchrom = chrom ;
    sprintf(ss, "%d", chrom) ;
    loadreg(ss) ;
    firstsnp = lastsnp = isnp ;
    for (jsnp = isnp; jsnp < numsnps; ++jsnp) { 
     cupt = snpmarkers[jsnp]  ; 
     if (chrom != cupt -> chrom) break ;
     lastsnp = jsnp ;
    }
    if (countarr != NULL) { 
     for (k=0; k<lensnp; ++k) { 
      free2Dint(&countarr[k], numindivs) ;
      free2D(&errstack[k], numindivs) ;
     }
     free(countarr) ;
     free(errstack) ;
    }

    lensnp = lastsnp - firstsnp + 1 ;  
    fixreg(firstsnp, lastsnp) ;  // lower case except on target/calcc

    ZALLOC(countarr, lensnp, int **) ; 
    ZALLOC(errstack, lensnp, double **) ; 
    for (k=0; k<lensnp; ++k) { 
     countarr[k] = initarray_2Dint(numindivs, 2, 0) ;
     errstack[k] = initarray_2Ddouble(numindivs, 2, 0) ;
    }

    calccount(countarr, errstack, firstsnp, lastsnp) ; // important work here 

    fflush(stdout) ;


    for (k=0; k<lensnp; ++k) { 
     if (readdepthname == NULL) break ;
     cupt = snpmarkers[firstsnp+k] ;
     for (j=0; j<numindivs; ++j) {
       indx = indivmarkers[j] ; 
       fprintf(readdfff, "%s ", cupt -> ID) ;
       fprintf(readdfff, "%d ", cupt -> chrom) ;
       fprintf(readdfff, "%12.0f ", cupt -> physpos) ;
       fprintf(readdfff, "%c ", cupt -> alleles[0]) ;
       fprintf(readdfff, "%c ", cupt -> alleles[1]) ;
       fprintf(readdfff, ":: ") ; 
       fprintf(readdfff, "%s ", indx -> ID) ; 
       fprintf(readdfff, "%2d ", countarr[k][j][0]) ;
       fprintf(readdfff, "%2d", countarr[k][j][1]) ;
       fprintf(readdfff, "\n") ;
     }
     fflush(readdfff) ;
    }

    for (k=0; k<lensnp; ++k) { 
     cupt = snpmarkers[firstsnp+k] ;
//    if (cupt -> ignore) continue ;
     for (j=0; j<numindivs; ++j) {
      d = intsum(countarr[k][j], 2) ;
      d = MIN(d, 100) ;
      cupt -> bcount[0] += 1 ; 
      if (d>0) cupt -> bcount[1] += 1 ;
      cupt -> bcount[2] += d ;
            
      pthresh = &popthresh[j] ;
      dsum[j] += d ;
      dnum[j] += 1 ;
      if (d>0) dcover[j] += 1 ; 
      x = -1 ;
      g = getgt(countarr[k][j]) ; 
      if (g == 2) x = 0 ;  // count allele 
      if (g == 0) x = 1 ;  // alt allele
      cupt -> aftrue = -1 ;
      if (x >= 0) { 
       cupt -> aftrue = errstack[k][j][x]  ;
       errsum += cupt -> aftrue ;
       errnum += 1 ;
      }
      
      putgtypes(cupt, j, g) ;
      if (g<0) ++badg ; 
      else ++goodg ; 
     }
    }

    printf("chrom %d processed\n", chrom) ;
    fflush(stdout) ;
    printmem("chromx") ;
  }

  if (pmdthresh) { 
    printpmdhist(npops) ;
    destroypmdhist() ;
  }

 for (j=0; j<numindivs; ++j) {
   indx = indivmarkers[j] ; 
   if (indx -> ignore) continue ;
   printf("%20s ", indx -> ID) ;
   printf("%20s ", indx -> egroup) ;
   if (dnum[j] == 0) meandepth = 0 ;
   else meandepth = (double) dsum[j] / (double) dnum[j] ;
   printf("mean depth: %12.6f coverage: %d\n", meandepth, dcover[j]) ; 
 }
  
 if (numrg>0) {
  printbadrgs() ;
  printrghit() ;
  if (rgmiss>0) printf("*** reads with no RG group: %d\n", rgmiss) ; 
 }


 if (adaptmode) { 
  printf("surprise: (reads not in adapthist table): %12ld\n", numsurprise) ;
  printnl() ;
 }
  
 getnumreads(&lr, &tr) ;  
 printf("## total reads: %ld  long reads: %ld\n", tr, lr) ;
  

  if (readdepthname != NULL) { 
   fclose(readdfff) ;
  }

  printnl() ;
  printf("coverage report (autosomes):\n") ;  
  calccover(snpmarkers, numsnps, 999, ccount) ;
  printcover("overall", ccount) ;

  for (k = 0 ; k < numpanels; ++k) {
   calccover(snpmarkers, numsnps, k, ccount) ;
   printcover(spaneltags[k], ccount) ;
  }
  printnl() ;


  closesam(bamname, outbam) ; 

  outfiles(snpoutfilename, indoutfilename, genooutfilename, 
   snpmarkers, indivmarkers, numsnps, numindivs, -1, NO) ;


  for (rcat=0; rcat <numrgcats; ++rcat) { 
   bighist = bighistlist[rcat] ;

  for (i=0; i<numsnps; i++) { 
   cupt = snpmarkers[i] ;
   if (cupt -> ignore) continue ; 
   t = cupt -> tagnumber ; 
   if (t>=pquant) continue ;
   ++pcovhist[t] ; 
  }
  printc(perrhist, pcovhist, pquant) ; 
 }

 if (contaminationestimate) { 
  if (numrgcats>1) { 
   for (k=0; k<numrgcats; ++k) { 
    sprintf(ss, "rgcat: %d ", k) ; 
    calccest(ss, zcontamcat[k]) ; 
    jackcontam(chromcontamcat[k]) ;
   }
  }

   if (numrgcats == 1)  jackcontam(chromcontamcat[0]) ;
   calccest("overall: ", cest) ; 
  }


 if (prahist) printahist(snpmarkers, numsnps) ; 
 printzcount()  ; 

 printrkh() ; 

  printf("valid genotypes %d invalids %d , mean error probability %10.4f\n", goodg, badg, errsum/errnum) ;

  printnl() ;
  ymem = calcmem(1)/1.0e6 ; 
  printf("##end of pullitx: %12.3f seconds cpu %12.3f Mbytes in use\n", cputime(1), ymem) ;

  return 0 ;
}

void printzcount() 
{
 int x0, x1, r, t, c0, c1 ;  
 double y, tot ;

 if (rvcount == NULL) return ; 

 for (x0=0; x0<=hd1; ++x0) {
   c0 = rvcount[x0][0] ; 
   c1 = rvcount[x0][1] ; 
   t = c0 +c1 ; 
   if (t==0) continue ; 
   y = (double) c0 / (double) t ; 
   printf("rvcount: %3d ", x0)  ; 
   printf(" :: %12d %12d", c0, c1) ;  
   printf(" %9.3f ", y) ; 
   printnl() ;
 } 

 if (zcount == NULL) return ; 
 for (x0=0; x0<=99; ++x0) {
  for (x1=0; x1<=99; ++x1) {

   c0 = zcount[x0][x1][0] ; 
   c1 = zcount[x0][x1][1] ; 
   t = c0 +c1 ; 
   if (t==0) continue ; 
   y = (double) c0 / (double) t ; 
   printf("zcount: %3d %3d ", x0, x1)  ; 
   printf(" :: %12d %12d", c0, c1) ;  
   printf(" %9.3f ", y) ; 
   printnl() ;

 }} 

}

void printahist(SNP **snpm, int nsnps) 
{  

 int x, hix, k, *ahist, t ; 
 double y ;
 SNP *cupt ;
 int nhist = 1000; 
 double yhist ; 
  
 yhist = (double) nhist ; 

 ZALLOC(ahist, nhist+1, int) ;

 for (k=0; k<nsnps; ++k) { 
   cupt = snpm[k] ;
   if (cupt -> ignore) continue ;
   y = cupt -> weight ;
   if (y>100) continue ; 
   if (y<0) fatalx("ahist bug\n") ;
   if (y>1) fatalx("ahist bug\n") ;
   y = floor(yhist*y) ;
   x = nnint(y) ;
   ++ahist[x] ; 
 }

 printf("ahist sum: %d\n", intsum(ahist, nhist)) ; 
 hix = nhist ;

 for (x=nhist; x >= 0; --x) { 
  if (ahist[x] >0) { 
    hix = x ; 
    break ;
  }
 }
 printf("%20s %12s %9s\n", "", "error", "count") ; 
 for (x=0 ; x<=hix; ++x) { 
   if (x>0) ahist[x] += ahist[x-1] ; 
   y = (double) x / yhist ; 
    printf("%20s %12.6f %9d\n", "ahist coverage:", y, ahist[x]) ;
 }


 free(ahist) ;

}

int okdepth(int depth, THRESH *pthresh)  
{
  if (depth<=0) return NO ;
//  if (adaptmode) return YES ; // no check
  if (depth <  pthresh -> lobasedepth) return NO ;
  if (depth >  pthresh -> hibasedepth) return NO ;
  return YES   ;


}
int getgtc(char cseq, char ccc[2]) 
{
  char cc ; 
  int seq, a1, a2 ; 

  seq = base2num(cseq) ;
  a1 = base2num(ccc[0]) ;
  a2 = base2num(ccc[1]) ;

  if (seq == a1) return 2 ; 
  if (seq == a2) return 0 ; 

  return -1 ;

}

int getgt(int *aa) 
{
  int depth ; 
  double pref ;

  depth = intsum(aa, 2) ;
  if (depth==0) return -1 ;

  if (aa[0]==aa[1]) return 2*ranmod(2) ;

  if (majmode==YES) { 
   if(aa[0] > aa[1]) return 2 ; 
   return 0 ;
  }

  if (aa[0]==0) return 0 ;
  if (aa[1]==0) return 2 ;

  pref = (double) aa[0] / (double) depth ; 
  if (prob1(pref)==YES) return 2 ; 
  return 0 ;
}

void fixreg(int lo, int hi) 
// reference set lowercase except on target snps
{
   char *treg = NULL ;
   int k, len, pos, t, ta, tb ;
   SNP *cupt ; 
   char ca, cb ; 

// lower case used to mask bases not in snpname
   mklower(regstring) ;
   len = strlen(regstring) ;


   for (k=lo; k<=hi; ++k) { 
    cupt = snpmarkers[k] ; 
    pos = cupt  -> physpos ;
    if (pos <= 0) continue ;
    if (pos > len) continue ;
     ca = cupt -> alleles[0] ; 
     cb = cupt -> alleles[1] ; 
     ta = base2num(ca) ;
     tb = base2num(cb) ;
     if ((ta<0) || (tb<0)) { 
      printf("*** warning *** bad alleles for SNP %s\n", cupt -> ID) ; 
      continue ;
     }

    t = qcpg2(pos, regstring, len, ca, cb) ; 
    if (killcpg && (t==YES)) continue ; 
    if (cpgonly && (t==NO)) continue ; 
// SNP is in effect killed  

    regstring[pos-1] = toupper(regstring[pos-1]) ;
   }

/**
   if (polymask) { 
    for (k=0; k<reglen; ++k) {  
     t = 2  ;
     if (polystring[k] == '1') t = 1 ; 
     if (polystring[k] == '0') t = 0 ; 
     if ((t==1) && (islower(regstring[k])))  regstring[k] = '?' ; 
    }
   }  
*/

}
void readcommands(int argc, char **argv) 

{
  int i,haploid=0;
  phandle *ph ;
  char str[5000]  ;
  char *tempname ;
  int n ;

  while ((i = getopt (argc, argv, "d:r:p:cvVs")) != -1) {

    switch (i)
      {

      case 'd':
	threshtable = strdup(optarg) ;
	break;

      case 'p':
	parname = strdup(optarg) ;
	break;

      case 'v':
	printf("version: %s\n", WVERSION) ; 
	break; 

      case 'c':
	checkmode = YES ;
	break; 


      case 'V':
	verbose = YES ;
	break; 

      case 's':
	seed = seednum() ;  // random seed;  No exact replay 
	break;

      case 'r':
	oldlogfilename = strdup(optarg) ;
	break;


      case '?':
	printf ("Usage: bad params.... \n") ;
	fatalx("bad params\n") ;
      }
  }

  if (oldlogfilename != NULL) return ; 
         
   if (parname == NULL) { 
    printf("no -p flag\n") ;
    exit(1) ;
   } 
   printf("parameter file: %s\n", parname) ;
   ph = openpars(parname) ;
   dostrsub(ph) ;

   getstring(ph, "snpname:", &snpname) ;
   getstring(ph, "indivname:", &indivname) ;
   getstring(ph, "indoutfilename:", &indoutfilename) ;
   getstring(ph, "indivoutname:", &indoutfilename) ; /* changed 11/02/06 */
   getstring(ph, "snpoutfilename:", &snpoutfilename) ;
   getstring(ph, "snpoutname:", &snpoutfilename) ; /* changed 11/02/06 */
   getstring(ph, "genooutfilename:", &genooutfilename) ; 
   getstring(ph, "proboutfilename:", &proboutfilename) ; 
   getstring(ph, "genotypeoutname:", &genooutfilename) ; /* changed 11/02/06 */
   getstring(ph, "probtypeoutname:", &proboutfilename) ;
   getstring(ph, "outputformat:", &omode) ;  
   getstring(ph, "bamname:", &bamname) ;  
   getstring(ph, "cramname:", &bamname) ;  
   getstring(ph, "sampname:", &sampname) ;  
   getstring(ph, "newsampname:", &newsampname) ;  
   getstring(ph, "cadjustname:", &cadjustname) ;
   getstring(ph, "cadjname:", &cadjustname) ;

   getint(ph, "minchrom:", &minchrom) ;
   getint(ph, "maxchrom:", &maxchrom) ;
   getint(ph, "chrom:", &xchrom) ;
   getint(ph, "majmode:", &majmode) ;
   getint(ph, "qmmode:", &qmmode) ;
   getint(ph, "printcount:", &printcount) ;
   getint(ph, "rgonly:", &rgonly) ;
   getint(ph, "flipstrand:", &flipstrand) ;
   getint(ph, "maxread:", &maxread) ;
   getint(ph, "seed:", &seed) ;
   getint(ph, "jmode:", &jmode) ;
   getint(ph, "numchrom:", &numchrom) ;
   getint(ph, "printc:", &doprintc) ;
   getint(ph, "printcount:", &doprintc) ;
   getint(ph, "printmemory:", &printmemory) ;
   getint(ph, "doprintc:", &doprintc) ;
   getint(ph, "minlen:", &minlen) ;
   getint(ph, "maxlen:", &maxlen) ;
   getint(ph, "minlength:", &minlen) ;
   getint(ph, "maxlength:", &maxlen) ;
   getint(ph, "verbosedip:", &verbosedip) ;
   getint(ph, "printsymscore:", &printsymscore) ;
   getint(ph, "printahist:", &prahist) ;
   getint(ph, "usedamage:", &usedamage) ;
   getint(ph, "deletetemp:", &deletetemp) ;
   getstring(ph, "tempfilename:", &tempfilename) ;

   getint(ph, "keepdup:", &keepdup) ;
   getint(ph, "mustcover:", &mustcover) ; // read must cover some SNP
   getint(ph, "undersample:", &undersample) ; // cadj 
   getint(ph, "ultima:", &ultima) ; 
   getint(ph, "indelaware:", &ultima) ;
   getint(ph, "indelsonly:", &indelsonly) ; // cadj 
   getint(ph, "bqclip:", &bqclip) ;
   getint(ph, "basewindow:", &basewindow) ;


   getdbl(ph, "pmdlo:", &pmdlo) ;
   getdbl(ph, "pmdhi:", &pmdhi) ;

   getstring(ph, "udgmode:", &udgmode) ;  // + 1/2 -
   getstring(ph, "udgtype:", &udgmode) ;  // + 1/2 -
   getstring(ph, "dbhetfa:", &iubfile) ;
   getstring(ph, "readbam:", &readbam) ;
   getstring(ph, "samtools:", &samtoolspath) ;
   getstring(ph, "samtoolspath:", &samtoolspath) ;
   getstring(ph, "badrgname:", &badrgname) ;
   if (threshtable == NULL) getstring(ph, "threshtable:", &threshtable) ;
   getstring(ph, "defstring:", &defstring) ;
   getstring(ph, "readdepthname:", &readdepthname) ;
   getstring(ph, "ref:", &reffasta) ;  

   getstring(ph, "histfilename:", &adapthist) ; 
   getint(ph, "printthreshtable:", &printthreshtable) ;

   getstring(ph, "rgcats:", &rgcatsname) ;
   getstring(ph, "rgcatsname:", &rgcatsname) ;
   getlongstring(ph, "samxtra:", &samxtra) ;
   getint(ph, "readedge:", &readedge) ;
// getint(ph, "polymask:", &polymask) ;
   getint(ph, "rgsplit:", &rgsplit) ;
   getstring(ph, "outbam:", &outbam) ;
   getint(ph, "onlygoodout:", &onlygoodout) ;
   getint(ph, "contaminationestimate:", &contaminationestimate) ;
   getint(ph, "readkodehist:", &readkodehist) ;
   getint(ph, "useeprob:", &useeprob) ;
   getint(ph, "killcpg:", &killcpg) ;
   getint(ph, "cpgonly:", &cpgonly) ;
   getdbl(ph, "adaptthresh:", &adaptthresh) ;
   getint(ph, "pubcigar:", &pubcigar) ;
   getstring(ph, "snppanellistname:", &snppanellistname) ;
   getstring(ph, "snppanellist:", &snppanellistname) ;
   getstring(ph, "snppanels:", &snppanellistname) ;
   getstring(ph, "panellistname:", &snppanellistname) ;


   writepars(ph) ;
   closepars(ph) ;

}
long setgenoblank (SNP **snpmarkers, int numsnps, int numindivs)   
{
  double y ;
  char *pbuff ;
  long ngenos = 0 ; 
  int j, k ; 
  SNP *cupt ;
  // rlen is number of bytes needed to store each SNP's genotype data

  y = (double) (numindivs * 2) / (8 * (double) sizeof (char)) ;   
  rlen = nnint(ceil(y)) ;
  packlen = rlen*numsnps ;
  packmode = YES ;
  ZALLOC(packgenos, packlen, char) ;
  pbuff = packgenos ;
  clearepath(packgenos) ;

  for (j=0; j<numsnps; ++j) { 

         cupt = snpmarkers[j] ;
         ZALLOC(cupt -> gtypes, 1, int) ;
         cupt -> pbuff = pbuff ;  
         pbuff += rlen ;
        cupt -> ngtypes = numindivs ;
        for (k=0; k<numindivs; ++k) {
          putgtypes(cupt, k, -1) ;      // initialize all individuals to "missing data"
          ++ngenos ;
        }
    }
    return ngenos ;
}

int readfa1(char *faname, char **pfasta, int *flen) 
{

 faidx_t *fai ;
 int k, len, t ;
 char *ttfasta ;
 char ssreg[20] ;
 int ntry = 0, itry ;
 
 if (pfasta != NULL) freestring(pfasta) ;

 *flen = 0 ;
 *pfasta = NULL ;

  if (faname  == NULL) { 
   return  0;
  }
  fai = fai_load(faname) ;
  strcpy(ssreg, regname) ;

  t = strcmp(regname, xregname) ; if (t==0) strcpy(ssreg, "X") ;
  t = strcmp(regname, yregname) ; if (t==0) strcpy(ssreg, "Y") ;

  ttfasta = myfai_fetch(fai, ssreg, &len) ;
  *flen = len ;
  if (ttfasta == NULL) { 
   printf ("***warning: no hetfa for %s :: %s\n", faname, ssreg) ;
   return len ;
  }
  *pfasta = strdup(ttfasta) ;
  freestring(&ttfasta) ;
  fai_destroy(fai) ;
  return len ;

}

char *myfai_fetch(faidx_t *fai, char *reg, int  *plen)
{
  char *treg, *s ;
  treg = strdup(reg) ;

  if (fai==NULL) fatalx("(my_fai_fetch): fai NULL\n") ;

  s = fai_fetch(fai, treg, plen) ;
  if (*plen > 0) {
    free(treg) ;
    return s ;
  }
  free(treg) ;
  return NULL ;
}

void clearfainfo(FATYPE *fapt, int mode)
{

 if (mode==1) {
   freestring(&fapt->faname) ;
   freestring(&fapt->alias) ;
   freestring(&fapt->famask) ;
   fapt -> fai = fapt -> faimask =  NULL ;
 }
 freestring(&fapt -> rstring) ;
 freestring(&fapt -> mstring) ;
 freestring(&fapt -> regname) ;
 fapt -> lopos = fapt -> hipos = -1 ;
 fapt -> len = 0 ;
 fapt -> mlen = 0 ;
 fapt -> rlen = 0 ;

}

void printfapt(FATYPE *fapt)
{
  int k, np = 0, mlen = fapt -> mlen   ;
  char cc ;

  printf("fapt: %s %s\n",  fapt->faname, fapt->alias) ;
  printf("%x %d %d n", fapt -> fai, fapt -> lopos, fapt -> hipos) ;
  printf("len: %d rlen: %d\n", fapt -> len, fapt -> rlen) ;
  printf("mask: %s %d\n", fapt -> famask, fapt -> mlen) ;
  printnl() ;

  fflush(stdout) ;
}
           
int  mksamplist(char **samplist, Indiv **indivmarkers, int numindivs) 
{
  int k, n=0 ;
  Indiv *indx ;

  for (k=0; k<numindivs; ++k) { 
    indx = indivmarkers[k] ;
    if (indx -> ignore) continue ;
    samplist[n] = strdup(indx -> ID) ;
    ++n ;
  }
  return n ;

}
int grabreference(char *reg, int pos, int len, char *refstring)  
{

   char sss[1000] ;
   int t, k, lenx ;

   t = 1 ;
   if (regname != NULL) t = strcmpreg(reg, regname) ;
   if (t!=0) {
    printf("(grabref) loadreg called %s %s\n", reg, regname) ;
    loadreg(reg) ; 
   }
   lenx = MIN(len, reglen-pos+1) ; 
   if (lenx>999) fatalx("bad length\n") ;
   strncpy(sss, regstring + pos-1, lenx) ;
   for (k=0; k<len-lenx; ++k) { 
    sss[k+lenx] ='?' ;
   }
   sss[len] = CNULL ;
   strcpy(refstring, sss) ;
   return 1 ;
}


void loadreg(char *reg) 
{
  int treglen ;
  int aa[4], t, k ;
  char *faname ;
  char *rreg ; 

   rreg = strdup(reg) ;

   freestring(&regname) ; 
   freestring(&regstring) ; 
 
   regname = strdup(rreg) ;
   faname = ref[0] ;

   readfa1(faname, &regstring, &reglen) ;
   printf("+++ reg %s loaded;  length %d\n", rreg, reglen) ;
   if (reglen <= 0) fatalx(" %s fails to load\n", rreg) ;

/**
   if (polymask) {
    faname = polyref[0] ;
    readfa1(faname, &polystring, &polylen) ;
    printf("+++ polymask %s loaded;  length %d\n", rreg, polylen) ;
    if (polylen <= 0) fatalx(" %s fails to load\n", rreg) ;
    reglen = MIN(reglen, polylen) ;
   }
*/

   free(rreg) ;

}

void mkpop (char **rawpops, char **pops, int n) 
{
  char *spt[MAXFF], *sx  ;
  int k, nsplit ;
 
  for (k=0; k<n; ++k) { 
    freestring(&pops[k]) ;
    nsplit = splitupx(rawpops[k], spt, MAXFF, ':') ;
    sx = spt[0] ;
    pops[k] = strdup(sx) ; 
    freeup(spt, nsplit) ;
  }
}

int callsam() 
{
 char sss[MAXSSS] ;
 char fff[MAXSSS] ; 
 char rrr[MAXSSS] ; 
 int t, k, n, nr=0, kk ;
 char *ff ;
 static int ncall = 0 ; 

 if (regname == NULL) fatalx("regname:  compulsory\n") ;
 ++ncall ; 


 sprintf(rrr, "%s", regname) ;
 t = strcmp(regname, xregname) ; if (t==0) strcpy(rrr, "X") ;
 t = strcmp(regname, yregname) ; if (t==0) strcpy(rrr, "Y") ;
  
 if (bamname == NULL) fatalx("no bamname\n") ;

   if (samxtra == NULL) {
    sprintf(sss, "%s view %s %s ", samtoolspath, bamname, rrr) ;
   }
   else { 
    sprintf(sss, "%s view \"%s\" %s %s ", samtoolspath, samxtra, bamname, rrr) ;
   }
   n = 1 ;


 fflush(stdout) ;

 fprintf(stderr, "popen %s\n", sss) ;
 samstream = popen(sss, "r") ;
// fprintf(stderr, "%s\n", "popen return\n") ;
 
 return n ;
}

double eprob(HISTS *hpt, int r1, int r2) 
{
// We observe r2;  truth either r1 or r2 with equal prior;  return prob of error 
 double ya, yb ; 

 ya = hpt -> hist[4*r2+r2] + 1 ; 
 yb = hpt -> hist[4*r1+r2] + 1 ;

 return yb/(ya+yb) ;

};

double maxeprob(HISTS *hpt, int r1, int r2) 
{

 double y1, y2 ; 

 y1 = eprob(hpt, r1, r2) ;
 y2 = eprob(hpt, r2, r1) ;

 return MAX(y1, y2) ;

}

void printhistx(int ultmode)
{

 HISTS **bighist ;  
 HISTS *hpt ; 
 HISTINFO *hinfo ;
 HISTINFO **hhinfo ;
 int  *****htab ;

 int k, a1, a2, a3, x, r, c, t, b1, b2   ; 
 int maxmq, maxbq, maxx ; 
 int bighistlen ;
 double y ;

  if (printsymscore == NO) return ; 
  if (ultmode == 0) { 
   if (indelsonly) return ;
   hhinfo = histinfo ;
   bigh = bighistlist ; 
   htab = htable ;
  }
  printf("histx ultmode:: %d\n", ultmode) ;

  if (ultmode == 1) { 
   hhinfo = histinfou ;
   bigh = bighistlistu ; 
   htab = htableu ;
  }

  for (k=0; k<numrgcats; ++k) { 
   hinfo = hhinfo[k] ; 
   bighist = bigh[k] ; 

   maxmq = hinfo -> maxmq ; 
   maxbq = hinfo -> maxbq ; 
   maxx = 2*nump  ; 
   bighistlen = hinfo -> bighistlen ; 

    printf("%10s: %3s %3s ", "",  "MQ", "BQ") ; 
    printf("%3s %3s ", "str", "pos") ;
    printf("%c/%c ", 'R', 'C') ;
    printf("%12s", "errprob") ;
    printf(" :: %6s %6s ", "(r,c)", "(r,r)") ;
    printf(" ; %6s %6s ", "(c,r)", "(c,c)") ;
    printnl() ;  
 
   for (a1=0; a1<=maxmq; ++a1) { 
    for (a2=0; a2<=maxbq; ++a2) { 
     for (a3=0; a3 < 2; ++a3) { 
      for (x=0; x <= maxx; ++x) { 
      t = htab[a1][a2][a3][x][k]  ; 
      if (t<0) continue ;
      hpt = bighist[t] ;
      for (r=0; r<4; ++r) { 
       for (c=r+1; c<4; ++c) { 
         y = maxeprob(hpt, r, c) ;
         printf("%10s: %3d %3d ", "symscore:", a1, a2) ; 
         printf("%3d %3d ", a3, atop(x, nump)) ; 
         printf("%c %c ", num2base(r), num2base(c)) ;
         printf("%12.6f", y) ;
         b1 = hpt -> hist[4*r+c] ;
         b2 = hpt -> hist[4*r+r] ;
         printf(" :: %6d %6d ", b1, b2) ;
         b1 = hpt -> hist[4*c+r] ;
         b2 = hpt -> hist[4*c+c] ;
         printf(" ; %6d %6d ", b1, b2) ;
         if (y<adaptthresh) printf(" *** ") ;
         if (numrgcats>1)  printf(" :: %3d", k) ;
         printnl() ;
       }

      }} 

   }}} 
   
  }

}

int xcopy(double ****adjfac, int rcat, int ss, int aa, int cc) 
{

  double y ; 
  int z ; 


  if (adjfac == NULL) return 1 ;  // no adjustment applied
  y = adjfac[rcat][ss][aa][cc] ;
  if (fabs(y-1.0) < 0.001) return 1 ;
  if (y<1.0) { 
   if (prob1(y)) return 1 ;
   return 0  ;
  }
// oversample case
  z = nnint(ranpoiss(y-1.0)) ; 

  return 1 + z ; 

}

int isgoodhist(READ *readpt, int i, SNP *cupt, char cseq, int kktype)
/** 
 dangerous bend;  i is base 0 pp base 1;  a (0..2*nump) 
*/  

{

 int mq, bq, s, pp, a, rcat, nump, t, j, tt, tsnp ;
 double ww[3] ; 
 HISTINFO *hinfo ;

 HISTS **bighist ;  
 HISTS *hpt ; 
 int *****htab ;

 int ultmode ;


 static long surprise = 0 ;
 static long bugprint = 0 ;
 int kquant ; 
 int tmq, tbq, abspp ; 
 double yadjust, y, y1, y2 ; 
 double wscore[4], wtemp[4]  ;  
 int c, r, r1, r2 ; 
 int ncopy = 1 ;
 int balt ;
 
 ultmode = readpt -> isfix ;  
 rcat =  readpt -> rgcat ;     
 if (rcat < 0) {    
  printf("bad read!\n") ; 
  printread(readpt) ;
  fatalx("(isgoodhist) exiting\n") ;
 }

 c = base2num(cseq) ; 
 if (c<0) {
  bkode = -1 ; 
  return 0 ; 
 }
 r1 = base2num(cupt -> alleles[0]) ;
 r2 = base2num(cupt -> alleles[1]) ;

 balt = -1 ;  
 if (c==r1) balt = r2 ;
 if (c==r2) balt = r1 ;

 if (ultmode == 0) { 
  hinfo = histinfo[rcat] ; 
  bighist = bighistlist[rcat] ; 
  htab = htable ;
 }

 if (ultmode == 1) { 
  hinfo = histinfou[rcat] ; 
  bighist = bighistlistu[rcat] ; 
  htab = htableu ;
 }


 nump = hinfo -> nump ;

 mq = readpt -> mapq ; 
 bq = readpt -> iqual[i] ;  

 mq = MIN(mq,maxmq) ; 
 bq = MIN(bq,maxbq) ; 

 s = readpt -> strand ;
 
 j = readpt -> readlen - (i+1)  ; 
 if (i<j) { 
  pp = i+1 ;  
 }
 else { 
  pp = -(j+1) ; 
 } 
 abspp = abs(pp) ;
 if (abspp > nump) pp = 99 ; 
 a = ptoa(pp, nump) ;

 t = htab[mq][bq][s][a][rcat] ; 
 if (t<0) {
  ++surprise ;
  if (surprise<1000) printf("zzsurprise! %d %d %d %d %d %d\n", mq, bq, s, pp, a, rcat) ;
  ++numsurprise ; 
  bkode = -2 ; 

  return 0 ; 
 }
// need to revisit prob calculation

 hpt = bighist[t] ;

 for (r=0; r<4; ++r) { 
  wscore[r] = hpt -> hist[4*r + c]   + 1 ; 
 }

 if (balt < 0)  {
  bkode = -3 ; 
  return 0 ; 
 }


 if (adaptthresh >= 0)  {  
    y = maxeprob(hpt, r1, r2) ; 
    ++tcount ;
    cupt -> weight = MIN(cupt -> weight, y) ;
    if (y > adaptthresh) {
     bkode = -4 ;
     return 0 ; 
    }
   ncopy = xcopy(adjfac, rcat, s, a, c) ;
   if (ncopy == 0) { 
    bkode = -5 ;
    return 0 ;
   } 
 }

 cupt -> aftrue = eprob(hpt, balt, c) ;  
 bkode = 1 ; 
 return ncopy ;  

}

int isgood(READ *readpt, int i)  
{
 int q, t, skip ;
 char c ; 
 int x0, x1, tt, nprint = 0 ;


 c  = readpt -> seq[i] ;

 pthresh = &popthresh[readpt -> ipop] ;

 if (goodqualp(readpt, i, pthresh) == NO) return NO ;

 skip = pthresh -> skiplength ;
 if (skip <= 0) return YES ;
 if (i<skip) return NO ;
 t = readpt -> readlen - (i+1) ;
 if (t<skip) return NO ;

 return YES  ;
}

void ecat (char *cc, int x, int strand)
{
   char dd[3] ;

   switch (x)  {
    case 0:  strcpy(dd, "AC") ;  break ;
    case 1:  strcpy(dd, "AG") ;  break ;
    case 2:  strcpy(dd, "AT") ;  break ;
    case 3:  strcpy(dd, "CG") ;  break ;
    case 4:  strcpy(dd, "TC") ;  break ;
    case 5:  strcpy(dd, "TG") ;  break ;
    default: fatalx("(ecat) overflow :: %d\n", x) ;
   }
   if (strand == 1) {
    dd[0] = revchar(dd[0]) ;
    dd[1] = revchar(dd[1]) ;
   }
   strcpy(cc, dd) ;

}

int cctype(char ca, char cb) 
{ 

 static int t2ab[6], ab2t[16] ;  
 static long ncall = 0   ;      
 char cc[3] ;

 int a, b, t, aa, bb, k, kk  ; 
 
 ++ncall ; 
 if (ncall == 1) { 
  ivclear(ab2t, -1, 16) ; 
  for (t=0; t<necat; ++t) { 
   ecat(cc, t, 0) ; 
   a = base2num(cc[0]) ;
   b = base2num(cc[1]) ;
    t2ab[t] = 4*a + b ;
    ab2t[4*a+b] = t ;
    ab2t[4*b+a] = t ;
  }
 }

  a = base2num(ca) ; 
  b = base2num(cb) ; 
  if ((a<0) || (b<0)) return -1 ; 

  t = ab2t[4*a+b] ; 
  return t ; 

}


int countsam(int ***countarr, double *** errstack, int *postable, int firstsnp, int lastsnp)   
{
  char ss[MAXSTR] ;
  static int n=0 ;
  int nn=0, nprint = 0, ret, lensnp, nraw = 0  ;
  int maxprint = 100 ;
  int ipop, refmatch, k, x, pp, t, tt, qq, tsnp ;
  int lastpos, pos, ntri = 0, nread = 0   ;
  char cseq, ca, cb ;
  SNP *cupt ;
  int chrom ; 
  int kktype, rgcat, mq ; 
  static long badrg = 0 ;
  double y1, y2, yy1, yy2 ; 
  int t1, t2, x0, x1 ;
  int nnew = 0 ; 
  int scheck ;
  double ypmd ;
  long pcigar = 0 ;
  long numcestg, numcestb  ; 
  int www[40], *cestc ; 
  int rcat, rckode ; 
  static long nbug = 0 ; 
  int ppp, aaa, sss ;  
  static long nxread = 0, nrgood = 0  ; 
  int isdel = NO ;
  int xbreak = NO ;
  int zret ;

  ivzero(www, 40) ;
  cestc = www+20 ;
  numcestg = numcestb = 0 ; 
  lensnp = lastsnp - firstsnp + 1 ;
  lastpos = postable[lensnp-1] ;

   scheck = numsnps ; 
   cupt = snpmarkers[firstsnp] ;
   chrom = cupt -> chrom ;

   if (rvcount == NULL) { 
     rvcount = initarray_2Dint(hd1+1, 2, 0) ;
   }

//  printf("zztabs %x %x\n", htable, htableu) ;
    for (;;) {

     readpt = readlist[0] ;  
     readptx = readlist[1] ; 

     if (htable == htableu) fatalx("zzquit1!\n") ;


     if ((maxread >0) && (nn >= maxread)) {
      printf("maxread hit!!\n") ;
      break ;
     }
     ret = getreadfnorg(readpt, samstream) ;
      ++nxread ; 
      verbose = NO ;
      ++nn ;
     if (ret == -99) break ;
     if (ret == -98) break ;


     isdel = isindel(readpt -> cigar) ;
  
     bigh = bighistlist ; 
     hinfo = histinfo ;
     htab  = htable ;

    if ((isdel == NO) && indelsonly) { 
      ret = readpt -> rckode = -13 ; 
    } 


     if (ultima)  { 
       zret = fixindels(readpt, readptx) ; 
       if (zret<0) ret = readpt -> rckode = -14 ;
       readptx -> parent = readpt ;  // 
       readpt = readptx ;
       readpt -> isfix = YES ;
       if (isdel) {
        bigh = bighistlistu ;
        hinfo = histinfou ;
        htab = htableu ;
       }
     } 

    fixbase(readpt, basewindow) ;

    ivclip(readpt -> iqual, readpt -> iqual, -999, bqclip, readpt -> readlen) ;
    if (bigh == NULL) fatalx("bad bug(bigh)\n")   ;  

     ++nraw ;
     if (ret == -33) { 
      ++rgmiss ;
     }

     pos = readpt -> pos ;
     if (pos > lastpos) {
      ret = -66 ; 
//    printf("zzpos > lastpos %d %d\n", pos, lastpos) ; 
//    printread(readpt) ;
      break ; 
     }

     rgcat = t = readpt -> rgcat =  0 ; 
     if (hasrggroup) rgcat = t = readpt -> rgcat = getrgcat(rgcats, rgclist, numrgc, readpt -> rgstring) ;
     
     if (t<0) {
      if (badrg < 100) printf("zzwarn: %s\n", readpt -> rgstring) ; 
      ++badrg ; 
      ret = -8 ; 
     }

     if (ret > 0) { 
      rckode = readpt -> rckode ; 
      if (rckode < -900) readpt -> rckode = rckode = checkread(readpt) ;
      if (rckode < 0) ret = rckode ; 
      if (keepdup && (rckode == -7)) ret = 2 ;
     }

     if ((ultima == NO) && isdel) {
      ret = -1 ;
     }
         
     if (ret<0) { 
       writerc(readpt -> readbuff, ret) ;
       continue ;
     } 

     if (flipstrand) readpt -> strand = 1 - readpt -> strand ;


     if (verbose) printf("zz %d\n", ret) ;
     ipop = readpt -> ipop ;
     ++nread ; 
      
     ypmd = readpt -> pmdscore ; 
     if (usedamage) addpmdhist(ipop, readpt -> pmdscore) ;

     ret = readpt -> rckode ;
     if (usedamage) {
      if ((ret>0) && (ypmd <= pmdlo)) readpt -> rckode = ret = -4 ;
      if ((ret>0) && (ypmd >  pmdhi)) readpt -> rckode = ret = -4 ;
     }

    if ((ret>0) && (mustcover == YES) && (findupper(readpt -> refseq) == NULL)) {
     ret = -5 ;
    }
  
     rpt = readpt -> parent ; 
     writerc(rpt -> readbuff, ret) ;
     if (ret < 0) continue ; 

     mq = MIN(readpt -> mapq, hd1)  ; 
     for (k=0; k < readpt -> readlen ; ++k) { 
      pp = readpt -> pos + k ;
      if (verbose) printf("zzk %d %x \n", pp, readpt -> refseq[k], readpt -> seq[k], topheap()) ;
      if (islower(readpt -> refseq[k])) continue ;
// not target
      cseq = toupper(readpt -> seq[k]) ;        
      if (base2num(cseq) < 0) {
       ++bklist[6] ;  
       continue ; 
      }

      tsnp = binsearch(postable, lensnp, pp) ; 
      if (tsnp<0) { 
       ++bklist[7] ;  
       continue ; 
      }

      cupt = snpmarkers[firstsnp + tsnp] ;

      ca = cupt -> alleles[0] ; 
      cb = cupt -> alleles[1] ; 
      kktype = cctype(ca, cb) ; 
      if (kktype < 0) fatalx("bad SNP: %s\n", cupt -> ID) ;

      refmatch = -1 ;
      if (ca  == cseq) refmatch = 0 ;
      if (cb == cseq) refmatch = 1 ;
      if (refmatch < 0) { 
       ++ntri ; 
       if (ntri >= 0 ) continue ;
        printf("triallelic: %20s %12d %12.0f %c %c %c\n", 
        cupt -> ID, pp, cupt -> physpos, cupt -> alleles[0], cupt -> alleles[1], cseq) ;
        printread(readpt) ;
        fflush(stdout) ;
        continue ; 
      }

      verbose = NO ; 

      bkode = 1 ; 
      tt = 1 ;
      tt = isgoodhist(readpt, k,  cupt, cseq, kktype) ;
      if (tt>=1) ++nghgood ; else ++nghbad ; 
      fflush(stdout) ;
      addkbhist(bkode, 1) ;

      verbose = NO ;  
      if (tt<=0) continue ;


      x = countarr[tsnp][ipop][refmatch]   ;
      if (x==0) errstack[tsnp][ipop][refmatch] = cupt -> aftrue ;  // defensive programming
      countarr[tsnp][ipop][refmatch] += tt;   
      x = countarr[tsnp][ipop][refmatch]   ;
      t2 = ranmod(x) ; 
      if (t2==0) errstack[tsnp][ipop][refmatch] = cupt -> aftrue ; 
// standard trick to randomlu pick item in list 
      ++rvcount[mq][refmatch] ; 
     }
    }

   pclose(samstream) ;
   printf("triallelic: %d\n", ntri) ;
   printf("rawreads: %d\n", nraw) ;

   if (nraw==0) printf("*** no data... database problem? ***\n") ;
   fflush(stdout) ;

   return nn ;
}

void closesam(char *inbam, char *outbam) 
{

  char ss[MAXSTR];
  char *tmpname ; 

  if (outbam == NULL) return ; 

  pclose(samout) ;

  sprintf(ss, "%s index %s\n", samtoolspath, outbam) ; 
  system(ss) ; 

  printf("outbam: %ld records written\n", nrecout) ;
}
  

void outchdr(char *inbam, char *outbam) 
{
  char ss0[MAXSTR], ss2[MAXSTR] ;
  char *tmpname ; 

 if (reffasta == NULL) fatalx("(outchdr) no reffasta!\n") ;
 sprintf(ss2, "%s view - -C -T %s -o %s", samtoolspath, reffasta, outbam) ;
 printf("outchdr: %s\n", ss2) ;
 samout = popen(ss2, "w") ;
  if (tempfilename == NULL) {
   tmpname = mytemp("bamhdr") ; 
  }   
  else tmpname = tempfilename ; 

 sprintf(ss0, "%s view -H %s >%s", samtoolspath, inbam, tmpname) ;
 system(ss0) ; 
 copyfs(tmpname, samout) ; 
 if (deletetemp) ridfile(tmpname) ;
// freestring(&tmpname) ;  

}

void outbhdr(char *inbam, char *outbam) 
{
  char ss0[MAXSTR], ss2[MAXSTR] ;
  char *tmpname ; 

 if (isitcram(outbam)) {
   if (isitcram(inbam) == NO) printf("*** BAM input CRAM output.  histogram mau be dubious\n") ;
   outchdr(inbam, outbam) ;
   return ;
 }
 sprintf(ss2, "%s view - -b  -o %s", samtoolspath, outbam) ;
 samout = popen(ss2, "w") ;
  if (tempfilename == NULL) {
   tmpname = mytemp("bamhdr") ; 
  }   
  else tmpname = tempfilename ; 

 sprintf(ss0, "%s view -H %s >%s", samtoolspath, inbam, tmpname) ;
 system(ss0) ; 
 copyfs(tmpname, samout) ; 
 if (deletetemp) ridfile(tmpname) ;
// freestring(&tmpname) ;  

}



void calccount(int ***countarr, double *** errstack, int firstsnp, int lastsnp) 
{
  int lensnp, k, n, x ; 
  int *postable  ; 
  SNP *cupt ;
  static int ncall = 0  ;  

  ++ncall ;  
  if ((ncall==1) && (outbam != NULL)) { 
   outbhdr(bamname, outbam) ; 
  }
  

  lensnp = lastsnp - firstsnp + 1 ;
  ZALLOC(postable, lensnp, int) ;
  for (k=0; k < lensnp; ++k) { 
   cupt = snpmarkers[firstsnp+k] ; 
   postable[k] = nnint(cupt -> physpos) ;
  }
  callsam() ;
  n = countsam(countarr, errstack, postable, firstsnp, lastsnp) ; 
  printf("reg: %s  reads: %d\n", regname, n) ;
  fflush(stdout) ; 

  for (k=0; k < lensnp; ++k) { 
   if (printcount == NO) break ;
   cupt = snpmarkers[firstsnp+k] ; 
   printf("count: %s %9.0f ", cupt -> ID, cupt -> physpos) ;
   for (x=0; x<npops; ++x) { 
     printf("  %d %d",  countarr[k][x][0], countarr[k][x][1]) ;
   }
   printnl() ;
 }
  free(postable) ;
}

int grabqline(char *threshtable, char *qline)  
{
  FILE *fff ;
  char line[MAXSSS+1], c ;
  char *spt[MAXFF], *sx ;
  int nsplit,  t, k, isqline=0  ;

 if (threshtable == NULL) return -1 ; 
 openit(threshtable, &fff, "r") ;
 while (fgets(line, MAXSSS, fff) != NULL)  {
   nsplit = splitup(line, spt, MAXFF) ;
   if (nsplit == 0) continue ;
   sx = spt[0] ; 
   if (sx[0] == '#')  {  
    freeup(spt, nsplit) ;
    continue ;
   }

  sx = spt[0] ;
  t = strcmp(sx, defstring) ; 
  if (t==0) { 
   strcpy(qline, line) ;
   isqline = 1 ;   
  }
  freeup(spt, nsplit) ;
 }

 fclose(fff) ;
 return isqline ;



}

void  readthresh(char *threshtable, int npops) 
{
  FILE *fff ;
  char line[MAXSSS+1], c, qline[MAXSSS+1] ;
  char *spt[MAXFF], *sx, *qpt[MAXFF]  ;
  char **pp ;
  int nsplit,  t, k, isqline  ;

 if (threshtable == NULL) return ; 

 for (k=0; k<npops; ++k) {
  pthresh = &popthresh[k] ;
  cleanthresh(pthresh) ;
 }

 isqline = grabqline(threshtable, qline) ;
 openit(threshtable, &fff, "r") ;
 line[MAXSSS] = '\0' ;
 while (fgets(line, MAXSSS, fff) != NULL)  {
   nsplit = splitup(line, spt, MAXFF) ;
   if (nsplit == 0) continue ;
   sx = spt[0] ; 
   if (sx[0] == '#')  {  
    freeup(spt, nsplit) ;
    continue ;
   }

  sx = spt[0] ;
  k = indxstring(poplist, npops, sx) ;
  if (k<0) continue ; 
  pthresh = &popthresh[k] ;

   t = 1 ;
   pthresh -> lomapthresh = atoi(spt[t]); ++t ;
   pthresh -> himapthresh = atoi(spt[t]); ++t ;
   pthresh -> quallo = atoi(spt[t]); ++t ;
   pthresh -> qualhi = atoi(spt[t]); ++t ;
   pthresh -> lobasedepth = atoi(spt[t]); ++t ;
   pthresh -> hibasedepth = atoi(spt[t]); ++t ;
   pthresh -> skiplength = atoi(spt[t]); ++t ;
   pthresh -> ispair = atoi(spt[t]); ++t ;
   pthresh -> setthresh = YES ;
   freeup(spt, nsplit) ;
  } 
  fclose(fff) ;
  for (k=0; k<npops; ++k) { 
   if (isqline == NO) break ;
   pthresh = &popthresh[k] ;
   if (pthresh -> setthresh) continue ;
   nsplit = splitup(qline, spt, MAXFF) ;
   if (nsplit == 0) continue ;
   t = 1 ;
   pthresh -> lomapthresh = atoi(spt[t]); ++t ;
   pthresh -> himapthresh = atoi(spt[t]); ++t ;
   pthresh -> quallo = atoi(spt[t]); ++t ;
   pthresh -> qualhi = atoi(spt[t]); ++t ;
   pthresh -> lobasedepth = atoi(spt[t]); ++t ;
   pthresh -> hibasedepth = atoi(spt[t]); ++t ;
   pthresh -> skiplength = atoi(spt[t]); ++t ;
   pthresh -> ispair = atoi(spt[t]); ++t ;
   pthresh -> setthresh = YES ;
   printf("default thresholds set for %s (using %s)\n", poplist[k], defstring) ;
   freeup(spt, nsplit) ;
  }
  printf("threshtable: %s loaded\n", threshtable) ;
}
void  cleanthresh(THRESH *pthresh) 
{
  FILE *fff ;
  char line[MAXSSS+1], c ;
  char *spt[MAXFF], *sx  ;
  char **pp ;
  int nsplit,  t, k  ;

 if (threshtable == NULL) return ; 
 openit(threshtable, &fff, "r") ;
 line[MAXSSS] = '\0' ;
 while (fgets(line, MAXSSS, fff) != NULL)  {
   nsplit = splitup(line, spt, MAXFF) ;
   if (nsplit == 0) continue ;
   sx = spt[0] ; 
   if (sx[0] == '#')  {  
    freeup(spt, nsplit) ;
    continue ;
   }

  sx = spt[0] ;
  k = indxstring(poplist, npops, sx) ;
  if (k<0) continue ; 
  pthresh = &popthresh[k] ;

   pthresh -> lomapthresh =  0 ; 
   pthresh -> himapthresh =  0 ; 
   pthresh -> quallo =  0 ; 
   pthresh -> qualhi = 999 ; 
   pthresh -> lobasedepth =  0 ; 
   pthresh -> hibasedepth = 999 ; 
   pthresh -> skiplength =  0 ; 
   pthresh -> ispair =  0 ; 
   pthresh -> setthresh = NO ;
   pthresh -> pmdlo  = -1000 ;
   pthresh -> pmdhi  = 1000 ;
   freeup(spt, nsplit) ;
  } 

  fclose(fff) ;
}


int stripindivs(Indiv **indivmarkers, int numindivs)   
{
  // squeeze out ignore
  // No genotypes
  int n = 0, g, i, k ;
  int x ; 
  Indiv *indx ;

  // n is index of next unused array element 

  for (k=0; k<numindivs; ++k) {  
    if (indivmarkers[k] -> ignore == YES)  continue ;       // don't store
    if (n==k) {                                             // if no ignored found yet, 
     ++n ;                                                  //   next unused is next element
     continue ;                                             //   and no need to copy
    }

    // copy k -> n 
    indx = indivmarkers[n] ;                     // if kth element is not ignored, put it 
    indivmarkers[n] = indivmarkers[k] ;          //   into next unused element
    indx -> idnum = n ;
    ++n ;
  }

  return n ;

}
int gtfile(char *bigname, char *outname, char *tagstring) 
{
  char line[MAXSSS+1] ;
  char ss[MAXSTR] ; 
  FILE *fff, *ggg ;  
  int t, n, x=0 ; 

  sprintf(ss, "##start:%s\n", tagstring) ; 
  n = strlen(ss) ;

  openit(bigname, &fff, "r") ;
  openit(outname, &ggg, "w") ;

  while (fgets(line, MAXSSS, fff) != NULL)  {
   t = strncmp(line, ss, n) ; 
   if (t==0) {  
    if (x==1) { 
     fclose(ggg) ; 
     fclose(fff) ;
     return 0 ;
    }
    sprintf(ss, "##end:%s\n", tagstring) ; 
    n = strlen(ss) ;
    x = 1 ; 
    continue ;
   }
   if (x==1) fprintf(ggg, "%s", line) ; 
  }
  return -1 ;
}


char *prntfile(char *iname,  char *tagstring)  
{
 char ss[MAXSTR] ;
 
 printf("##start:%s\n", tagstring) ; 
 fflush(stdout) ; 

 sprintf(ss, "cat < %s ", iname) ;
 system (ss) ;
 printf("##end:%s\n", tagstring) ; 

}

void randomname(char **ans) 
{
  char name[128] ;  
  int pid ; 
  static int ncall = 0 ;

  ++ncall ;
  pid = getpid() ; 
  sprintf(name, "/tmp/rrr:%d:%d", pid, ncall) ;

  *ans = strdup(name) ; 

}


int
setrgcat(int *rgcat, char **rglist, int numrg, char *rggroupname) 
{

  FILE *fff ;
  char line[MAXSSS+1], c ;
  char *spt[MAXFF], *sx  ;
  int nsplit,  t, k  ;
  int ncat = 0 ;

  ivzero(rgcat, numrg) ;  
  if (rggroupname == NULL) return ncat ; 


 openit(rggroupname, &fff, "r") ;
 line[MAXSSS] = '\0' ;
 while (fgets(line, MAXSSS, fff) != NULL)  {
   subcolon(line) ;
   nsplit = splitup(line, spt, MAXFF) ;
   if (nsplit == 0) continue ;
   sx = spt[0] ; 
   if (sx[0] == '#')  {  
    freeup(spt, nsplit) ;
    continue ;
   }

  for (k=0; k<nsplit; ++k)  {
   sx = spt[k] ;
   t = indxstring(rglist, numrg, sx) ;
   if (t<0) { 
     printf("*** warning: rggroup %s not found in RG list\n", sx) ; 
     continue ; 
   }
   rgcat[t] = ncat ;
  }
   freeup(spt, nsplit) ;
   ++ncat ;  
 }
 return ncat ;
}

int rgnum(long *dd, int n) 
{
  if (n==20) return 0 ;
  return (int) dd[n-1] ;

} 

void zalh(int hd1, int hd2, int hd3, int hd4, int ncats)  
{
    int a1, a2, a3 ;  
    ZALLOC(htable, hd1, int ****) ;  
    for (a1=0; a1<hd1; ++a1) { 
     ZALLOC(htable[a1], hd2, int ***) ;  
     for (a2=0; a2<hd2; ++a2)  { 
      ZALLOC(htable[a1][a2], hd3, int **) ;  
      for (a3=0; a3<hd3; ++a3)  { 
        htable[a1][a2][a3] = initarray_2Dint(hd4, ncats, -1) ;
     } 
    }
  }
}

void zalhu(int hd1, int hd2, int hd3, int hd4, int ncats)  
{
    int a1, a2, a3 ;  
    ZALLOC(htableu, hd1, int ****) ;  
    for (a1=0; a1<hd1; ++a1) { 
     ZALLOC(htableu[a1], hd2, int ***) ;  
     for (a2=0; a2<hd2; ++a2)  { 
      ZALLOC(htableu[a1][a2], hd3, int **) ;  
      for (a3=0; a3<hd3; ++a3)  { 
        htableu[a1][a2][a3] = initarray_2Dint(hd4, ncats, -1) ;
     } 
    }
  }
}


void clearhists(HISTS *hpt) 
{
 hpt -> mq = hpt -> bq = hpt -> strand = -1 ; 
 hpt -> pp = -9999 ;   
 hpt -> ignore = NO ;
 hpt -> hitcount = 0 ;
}

void printimatz(int *a, int n) 
// slighltly fancy print (-1 -> *) 
// no newline  
{
 char c = '*' ; 
 int i ; 

 printf("  ") ;
 for (i=0; i<n; ++i) { 
  if (a[i] >= 0) printf("%3d", a[i]) ; 
  else printf("%3s", "*") ;
 }
}
void printc(int *perrhist, int *pcovhist, int n) 
{
// cumulative dist. 
  int j, maxn; 
  double y1, y2 ; 

  if (doprintc == NO) return ; 
  maxn = 0 ;
  for (j = 1; j<n; ++j) { 
   if (perrhist[j] > 0) maxn = j ; 
   perrhist[j] += perrhist[j-1] ; 
   pcovhist[j] += pcovhist[j-1] ; 
  }

  printf("%3s", "## ") ;
  printf("%17s ", "errorprob") ;
  printf("%9s ", "mean depth") ; 
  printf("%9s ", "coverage") ; 
  printnl() ;
  for (j=0; j<=maxn; ++j) { 
   y1 = ((double) j) * ypquant ; 
   printf("printc: %12.6f ", y1) ; 
   y2 = perrhist[j] / (double) numsnpvalids ;  
   printf("%9.3f ", y2) ; 
   y2 = pcovhist[j] ;
   printf("%9.0f ", y2) ; 
   printnl() ;
  }

}
  
void long2hists(HISTS *hpt, long *a, int ncols) 
{
  double ww[6] ;  
  long *aa ; 
  int k ;

  hpt -> mq = a[0] ; 
  hpt -> bq = a[1] ; 
  hpt -> strand = a[2] ; 
  hpt -> pp = a[3] ; 

  aa = a+4 ;
  for (k=0; k<16; ++k) { 
   hpt -> hist[k] = aa[k] ;   
  }

}

void hists2long(HISTS *hpt, long *a) 
{
  double ww[6] ; 
  int k ;
  a[0] = hpt -> mq  ;
  a[1] = hpt -> bq  ;
  a[2] = hpt -> strand  ;
  a[3] = hpt -> pp  ;

  for (k=0; k<16; ++k) { 
   a[k] = hpt -> hist[k]  ;   
  }


}
void printrkh() 
{
 int a ;  
 long tot = 0, x ;

 if (readkodehist == NO) return ; 

 printnl() ;
 printnl() ;
 printf("Histogram of base return codes\n") ;
 printkinfo(kbhlist, kbhlen) ;
 printnl() ;
 printnl() ;
 printnl() ;
 printf("Histogram of read return codes\n") ; 
 printkinfo(khlist, khlen)  ; 
 printnl() ;


}


void writerc(char *buff, int ret) 
{
/**
      -197, "rgstring unknown"
      -166,"Read past last position in SNP array"
      -155, "excessively long read"
      -133, "No RG group but should be "
      -97, "rgstring unknown"
      -66,"Read past last position in SNP array"
      -55, "excessively long read"
      -33, "No RG group but should be "
      -23, "Missing histogram"   
      -14, "Cigar has unsupported character I/D at end"
      -13, "No indel (indelonly set)"
      -12, "Paired read set but not pair"
      -11, "rgstring in badrglist"
      -10, "Read length too long" 
      -9, "Read length too short" 
      -8, "RG group not in list"
      -7, "Duplicate read"
      -6, "No damage score and usedamage: YES"
      -5, "No pulldown SNP covered by read"
      -4, "PMD score out of range"
      -3, "MQ out of range"
      -1, "Cigar string => indels"
      -2, "Bad read length" 
      1, "Read OK" 
      2, "Duplicate read bui keepdup set" 
*/

     if (ret > -400) addkhist(ret, 1) ;

     if ((ret>0) && (outbam != NULL)) {
       fprintf(samout, "%s\n", buff) ;
       ++nrecout ; 
//     if (nrecout <= 20) printf("zzbuff: %s\n", buff) ;
     }
     return ; 
}

int getgadapt(SNP *cupt)  
{
  double wprob[4], ww[3] ; 
  double dipprior[3] , dpost[3], ymax  ; 
  int  dip ; 
  int gadapt ; 

  if (cupt -> scount == 0) return -1 ;  
  
  vclear(dipprior, 1, 3) ; 
  dipprior[1] = 0.01 ; 
  bal1(dipprior, 3) ;

  copyarr(cupt -> dipscore, ww, 3) ; 
  vlog(dipprior, dipprior, 3) ; 
  vvp(ww, ww, dipprior, 3) ;  
  vmaxmin(ww, 3, &ymax, NULL) ;
  vsp(ww, ww, -ymax, 3) ;  
  vexp(ww, ww, 3) ; 

  if (ismale && (cupt -> chrom > numchrom)) ww[1] = 0 ; 
  bal1(ww, 3) ;  // posterior diploid distribution 

  gadapt = dip = randis(ww, 3) ; 
  if (dip == 1) gadapt = 2 * ranmod(2) ;  
  
  return gadapt ; 

}


int calccest(char *ss, int *cest) 
{

  double dest[4], z ;  

  if (intsum(cest,4) <= 0) return 0 ; 
  floatit(dest, cest, 4) ; 
  printnl() ;
  printf("contamination analysis :: %s\n", ss) ;
  printimat(cest, 2, 2) ;
  printnl() ;
  z = z2x2(dest) ; 
  printf("%s Z:  %9.3f\n", ss, z) ; 

  return 1 ; 

}


int addcest(int *cest, READ *readpt)  
// count deamination (match, mismatch) at 5' 3' ends of read; Kay Pruefer's idea
// return code index into 2x2 if we bump cest else -1 
// removed (failed idea) test second, penultimate for match 

{
  int rcat ; 
  int k, r, c, t, t1, t2, ja, jb  ;
  int mq, x1, x2, maxmq, maxbq  ; 
  char *contbases, rc, cc, rd, cd, ca, cb ; 
  HISTINFO *hinfo ; 

  if (contaminationestimate == NO) return -1 ;
  if (adaptmode == NO) return -2 ; 

  rcat =  readpt -> rgcat ;     

  hinfo = histinfo[rcat] ; 
  maxmq = hinfo -> maxmq -1 ; 
  maxbq = hinfo -> maxbq -1 ; 

  mq = readpt -> mapq ; 
 if (readpt -> mapq < maxmq) return -3 ;

  contbases = hinfo -> deaminbases ; 
  if (readpt -> strand == 1) contbases += 2 ; 
  
  
  k = 0;  
  x1 = readpt -> iqual[k] ; 
  if (x1 < maxbq) return -4 ;
  rd = contbases[0] ;

  cd = '!' ; 
  if (rd == 'C') cd = 'T' ; 
  if (rd == 'G') cd = 'A' ; 

  rd = tolower(rd) ; 
  rc = readpt -> refseq[k] ; 
  rc = tolower(rc) ; 

  if (rd != rc) return -5 ; 

  cc = readpt -> seq[k] ; 
  cc = tolower(cc) ; 
  cd = tolower(cd) ; 

  t1 = -1 ; 
  if (cc == rd) t1 = 0 ; 
  if (cc == cd) t1 = 1 ; 
  if (t1<0) return -6 ; 

  k = readpt -> readlen-1 ; 
  x2 = readpt -> iqual[k] ; 
  if (x2 < maxbq) return -7 ;
  rd = contbases[1] ;

  cd = '!' ; 
  if (rd == 'C') cd = 'T' ; 
  if (rd == 'G') cd = 'A' ; 

  rd = tolower(rd) ; 
  rc = readpt -> refseq[k] ; 
  if (rd != rc) return -8 ; 

  cc = readpt -> seq[k] ; 
  cc = tolower(cc) ; 
  cd = tolower(cd) ; 

  t2 = -1 ; 
  if (cc == rd) t2 = 0 ; 
  if (cc == cd) t2 = 1 ; 
  if (t2<0) return -9 ; 

  t = 2*t1 + t2 ; 

  ++cest[t] ; 

 return t ; 
 

}


#define EPS2 1.0e-12

double
z2x2dev (double *a, double *dfrac)
/* a is 2 rows 2 columns.  contingency z-score */
{
  double *rsum, *csum, ee, tot = 0, chsq = 0, y, dev00, z;
  int i, j, k, m = 2, n = 2;

  ZALLOC (rsum, m, double);
  ZALLOC (csum, n, double);

  *dfrac = 0 ; 
  for (i = 0; i < m; i++)
    {
      for (j = 0; j < n; j++)
        {
          k = i * n + j;
          rsum[i] += a[k];
          csum[j] += a[k];
          tot += a[k];
        }
    }
  if (tot < 0.001)
    fatalx ("(z2x2dev) no data\n");
  for (i = 0; i < m; i++)
    {
      for (j = 0; j < n; j++)
        {
          k = i * n + j;
          ee = rsum[i] * csum[j] / tot;
          if (ee < EPS2)
            {
              printf ("(z2x2dev) bad conchi\n");
              printmat (a, m, n);
              fatalx ("(conchi) zero row or column sum\n");
            }
          y = a[k] - ee;

          if (k == 0) { 
          dev00 = y;
           if (verbose) {  
            printf("zz2x exp: %9.3f obs: %9.3f\n", ee, a[0]) ;
           } 
          }

          chsq += (y * y) / ee;
        }
    }
  z = sqrt (chsq + 1.0e-12);
  if (dev00 < 0.0)
    z = -z;
  free (rsum);
  free (csum);
  y = dev00 / (a[0] + EPS2) ; 
  *dfrac = y ; 
  return z;
}

void pubcest(double est, double jest, double sig)
{


 printf("contamination estimate: %12.6f +/- %12.6f", jest, sig) ;
// printf("  cmean: %12.6f", est) ;
 printf("  Z: %9.3f", jest/(sig+1.0e-8)) ;
 printnl() ; 

}

void
jackcontam(int **chromcontam) 
{ 
  double z2[4], **zjack ; 
  double mean, jest, jsig, *wjack, *jmean, y ; 
  int k, nok ; 

  zjack = initarray_2Ddouble(numchrom+1, 4, 0) ;
  vzero(z2, 4) ;  

  ZALLOC(wjack, numchrom+1, double) ; 
  ZALLOC(jmean, numchrom+1, double) ; 

  for (k=1; k<= numchrom; ++k) { 
    floatit(zjack[k], chromcontam[k], 4) ; 
    wjack[k] = zjack[k][0] ;  
    vvp(z2, z2, zjack[k], 4)  ; 
  }
//  verbose = YES ; 
  y = asum(z2, 4) ; 

  if (y<=100.0) { //  arbitrary treshold 
    printf("(jackcontam) very low counts: %6.0f.  Analysis not done\n", y) ;
    free2D(&zjack, numchrom+1) ; 
    free(wjack) ; 
    free(jmean) ; 
    return ; 
  }
  z2x2dev(z2, &mean) ;  
//  verbose = NO ;
  nok = 0 ; 
  for (k=1; k<= numchrom; ++k) { 
    vvm(zjack[k], z2, zjack[k], 4) ; 
    y = asum(zjack[k], 4) ;
    if (y<10.0) {  // arbitrary 
     wjack[k] = 0.0 ; 
     continue ; 
    }
    ++nok ; 
    z2x2dev(zjack[k], &jmean[k]) ;  
  }

  if (nok < 5) {
    printf("jackcontam) not enough data\n") ; 
  }
 
  if (nok>=5) {
   weightjack(&jest, &jsig,  mean, jmean, wjack, numchrom+1)  ;
   pubcest(mean, jest, jsig) ;
  }

  free2D(&zjack, numchrom+1) ; 
  free(wjack) ; 
  free(jmean) ; 

  return ; 

}

//  should probably be in file histinfo.c 
int  getadaptinfo(HISTINFO ***phist, char *iname, int ultmode)  
{

  char ss[MAXSTR] ; 
  int n ; 
  int nrows, ncols ;    
  int  a, b, j, k, x, aa, bb, bx, kk, s, t, pp, pp99, px, jj, tnum ; 
  int a1, a2, a3, a4 ;  
  int  b0, b1, b2, b3, b4, uu[4] ;  
  int maxx, len, r, c, bqlen  ; 
  double y, y1, y2, y3, y4 ; 
  int mq, bq, kill[4] ; 
  long j2[2][16],lx, ls[4], ltot, lll ;
  double xs[4], ydiag ;
  double ynum, yden ;
  double *bcqprob ; 
  double time1, time2 ; 
  char *bamtemp ;


  long **data ; 
  double **xx ;  
 
  HISTINFO *hipt ;
int  getadaptinfo(HISTINFO ***phist, char *iname, int ultmode)  
{

  char ss[MAXSTR] ; 
  int n ; 
  int nrows, ncols ;    
  int  a, b, j, k, x, aa, bb, bx, kk, s, t, pp, pp99, px, jj, tnum ; 
  int a1, a2, a3, a4 ;  
  int  b0, b1, b2, b3, b4, uu[4] ;  
  int maxx, len, r, c, bqlen  ; 
  double y, y1, y2, y3, y4 ; 
  int mq, bq, kill[4] ; 
  long j2[2][16],lx, ls[4], ltot, lll ;
  double xs[4], ydiag ;
  double ynum, yden ;
  double *bcqprob ; 
  double time1, time2 ; 
  char *bamtemp ;


  long **data ; 
  double **xx ;  
 
  HISTINFO *hipt ;
  static HISTINFO **histinfo ; 


  int nsplit, maxff=30 ; 
  char *spt[10] ;
  
  long *ww, *w1, *w2  ;
  HISTS *histpt, *h1pt, *h2pt, *hpt, *hpx ; 
  int ***** htab ; 


  printmem("getadapt") ;
  if (iname == NULL) return -1 ;
  time1 = cputime(1) ;
  n = getfline(ss, iname, MAXSTR) ; 

  nrows = numlines(iname) ;  
  ncols = numcolsq(iname)  ; 

  if (ncols <= 0) fatalx("histfilename: %s appears empty!\n", iname) ;

  xx = initarray_2Ddouble(ncols, nrows, 0) ; 
  nrows = getxxq(xx, nrows, ncols, iname) ;  

  data = initarray_2Dlong(nrows, ncols, 0) ; 
  for (a=0; a<nrows; ++a) { 
   for (b=0; b < ncols; ++b) { 
    data[a][b] = lrint(xx[b][a]) ;
   }
  }
  printf("## %s :: %s\n", iname, ss) ;
  free2D(&xx, ncols) ;

  maxmq = 50, bq = 50, nump = 10 ; // nump is number of special cols at start and end of read
  sampname = strdup("???") ;  
  bamtemp  = strdup("???") ; 
  numrgcats = 1 ;

  nsplit = splitup(ss, spt, maxff) ;  
  t = strcmp(spt[0], "###globals") ;
  if (t==0) {
   maxmq = atoi(spt[1]) ;
   maxbq = atoi(spt[2]) ;
   nump = atoi(spt[4]) ; 
   sampname = strdup(spt[6]) ;
   bamtemp = strdup(spt[8]) ;
   if (ncols>20) numrgcats = atoi(spt[nsplit-1]) ;
  }
  else { 
   printf ("header missing! (defaults applied)") ;
  } 

  if (bamname == NULL) bamname = strdup(bamtemp) ;

  printf("numrgcats: %d\n", numrgcats) ;  
  maxx = 2*nump ; 
  hd1 = maxmq + 1 ; 
  hd2 = maxbq + 1 ;
  hd3 = 2 ;  
  hd4 = maxx+1  ;
  if (ultmode == 0) {
   printmem("zalh") ;
   zalh(hd1, hd2, hd3, hd4, numrgcats) ;  
   printmem("zalhx") ;
   htab = htable ;
  }
  if (ultmode == 1) {
   zalhu(hd1, hd2, hd3, hd4, numrgcats) ;  
   htab = htableu ;
  }

  printf("hd dimensions %d %d %d %d\n", hd1, hd2, hd3, hd4) ;
  fflush(stdout) ;

   ZALLOC(histinfo, numrgcats, HISTINFO *) ;

   for (k=0; k<numrgcats; ++k) {
    ZALLOC(histinfo[k], 1, HISTINFO) ;
    hipt = histinfo[k] ; 
    hipt -> maxmq = hipt -> maxbq = -1 ;
    hipt -> nump = nump ;
    hipt -> sampname = strdup(sampname) ; 
    hipt -> bamname = strdup(bamname) ; 
    hipt -> bighistlen = 0 ;
    hipt -> rgcat = k ; 
    hipt -> isfix = ultmode ;
   }



    bighistlen = nrows ;
    if (ultmode == 0) {
     ZALLOC(bighistlist, numrgcats, HISTS **) ;
     bigh = bighistlist ;
    } 
    if (ultmode == 1) {
     ZALLOC(bighistlistu, numrgcats, HISTS **) ;
     bigh = bighistlistu ;
    } 
    for (j=0; j<numrgcats; ++j) { 
     ZALLOC(bigh[j], bighistlen, HISTS *) ;
     bighist = bigh[j] ; 
     for (k = 0; k< bighistlen; ++k) { 
      ZALLOC(bighist[k], 1, HISTS) ; 
      histpt = bighist[k] ; 
      clearhists(histpt) ;
     }
    } 


    maxmq = maxbq = 0 ; 
    ZALLOC(bglen, numrgcats, int) ;  

    ltot = 0 ; 
    
    for (k=0; k<nrows; ++k) { 
     j = rgnum(data[k], ncols) ;
     if (j>=numrgcats) fatalx("rgnum overflow\n") ; 
     
     hipt = histinfo[j] ; 
     bighist = bigh[j] ;   
     t = bglen[j] ;
     ++bglen[j] ; 
     hipt -> bighistlen = bglen[j] ; 
     strcpy(hipt -> deaminbases, "CGCG") ; 

     histpt = bighist[t] ;  
     long2hists(histpt, data[k], ncols) ;  // 
     a1 = histpt -> mq ; 
     a2 = histpt -> bq ; 
     hipt -> maxmq = MAX(hipt -> maxmq, a1) ;
     hipt -> maxbq = MAX(hipt -> maxbq, a2) ;
     if (a1>=hd1) fatalx("overflow 1 %d %d\n", a1, hd1) ;
     if (a2>=hd2) fatalx("overflow 2 %d %d\n", a2, hd2) ;
     maxmq = MAX(maxmq, a1) ;
     maxbq = MAX(maxbq, a2) ;
     a3 = histpt -> strand ; 
     a4 = histpt -> pp ; 
     x =  ptoa(a4, nump) ; 
     htab[a1][a2][a3][x][j] = t ; 
   }

  printmem("htabx") ;
  
/**
   bqlen = 4*(maxbq+1) ; 
   ZALLOC(bcqprob, bqlen, double) ;      

   for (j=0; j<numrgcats; ++j) { 
     hipt = histinfo[j] ; 
     bighist = bigh[j] ;   
     len = hipt -> bighistlen ; 
     for (a1=0; a1 <= maxmq; ++a1) { 
      for (a3 =0; a3<2; ++a3) { 
       for (x=0; x<=maxx; ++x) { 
        for (r=0; r<4; ++r) {
        vzero(bcqprob, bqlen) ;
        tnum = 0 ;
        for (t=0; t<len; ++t) {
         histpt = bighist[t] ; 
         if (a1 != histpt -> mq) continue ; 
         if (a3 != histpt -> strand) continue ; 
         a4 = histpt -> pp ; 
         if (x != ptoa(a4, nump)) continue ; 
          bq  = histpt -> bq ; 
          for (c=0; c<4; ++c) { 
            bcqprob[4*bq+c] += (double) histpt -> hist[4*r+c] ;  // r is fixed here 
          }
          ++tnum ; 
        }
 


    }}}}


   }

*/

   free(bglen) ;
   free2Dlong(&data, nrows) ;

   *phist = histinfo ;

  time2 = cputime(1) ; 
  printf("getadaptinfo time: %9.3f\n", time2-time1) ;

  printmem("getadaptx") ; 
  return numrgcats ; 
}

  static HISTINFO **histinfo ; 


  int nsplit, maxff=30 ; 
  char *spt[10] ;
  
  long *ww, *w1, *w2  ;
  HISTS *histpt, *h1pt, *h2pt, *hpt, *hpx ; 
  int ***** htab ; 


  printmem("getadapt") ;
  if (iname == NULL) return -1 ;
  time1 = cputime(1) ;
  n = getfline(ss, iname, MAXSTR) ; 

  nrows = numlines(iname) ;  
  ncols = numcolsq(iname)  ; 

  if (ncols <= 0) fatalx("histfilename: %s appears empty!\n", iname) ;

  xx = initarray_2Ddouble(ncols, nrows, 0) ; 
  nrows = getxxq(xx, nrows, ncols, iname) ;  

  data = initarray_2Dlong(nrows, ncols, 0) ; 
  for (a=0; a<nrows; ++a) { 
   for (b=0; b < ncols; ++b) { 
    data[a][b] = lrint(xx[b][a]) ;
   }
  }
  printf("## %s :: %s\n", iname, ss) ;
  free2D(&xx, ncols) ;

  maxmq = 50, bq = 50, nump = 10 ; // nump is number of special cols at start and end of read
  sampname = strdup("???") ;  
  bamtemp  = strdup("???") ; 
  numrgcats = 1 ;

  nsplit = splitup(ss, spt, maxff) ;  
  t = strcmp(spt[0], "###globals") ;
  if (t==0) {
   maxmq = atoi(spt[1]) ;
   maxbq = atoi(spt[2]) ;
   nump = atoi(spt[4]) ; 
   sampname = strdup(spt[6]) ;
   bamtemp = strdup(spt[8]) ;
   if (ncols>20) numrgcats = atoi(spt[nsplit-1]) ;
  }
  else { 
   printf ("header missing! (defaults applied)") ;
  } 

  if (bamname == NULL) bamname = strdup(bamtemp) ;

  printf("numrgcats (getadapt): %d\n", numrgcats) ;  
  fflush(stdout) ; 
  maxx = 2*nump ; 
  hd1 = maxmq + 1 ; 
  hd2 = maxbq + 1 ;
  hd3 = 2 ;  
  hd4 = maxx+1  ;
  if (ultmode == 0) {
   printmem("zalh") ;
   zalh(hd1, hd2, hd3, hd4, numrgcats) ;  
   printmem("zalhx") ;
   htab = htable ;
  }
  if (ultmode == 1) {
   zalhu(hd1, hd2, hd3, hd4, numrgcats) ;  
   htab = htableu ;
  }

  printf("hd dimensions %d %d %d %d\n", hd1, hd2, hd3, hd4) ;
  fflush(stdout) ;

   ZALLOC(histinfo, numrgcats, HISTINFO *) ;

   for (k=0; k<numrgcats; ++k) {
    ZALLOC(histinfo[k], 1, HISTINFO) ;
    hipt = histinfo[k] ; 
    hipt -> maxmq = hipt -> maxbq = -1 ;
    hipt -> nump = nump ;
    hipt -> sampname = strdup(sampname) ; 
    hipt -> bamname = strdup(bamname) ; 
    hipt -> bighistlen = 0 ;
    hipt -> rgcat = k ; 
    hipt -> isfix = ultmode ;
   }

    ZALLOC(bglen, numrgcats, int) ;  


    bighistlen = nrows ;
     
    if (ultmode == 0) {
     ZALLOC(bighistlist, numrgcats, HISTS **) ;
     bigh = bighistlist ;
    } 
    if (ultmode == 1) {
     ZALLOC(bighistlistu, numrgcats, HISTS **) ;
     bigh = bighistlistu ;
    } 

    for (k=0; k<nrows; ++k) { 
     j = rgnum(data[k], ncols) ;
     if (j>=numrgcats) fatalx("rgnum overflow\n") ; 
     ++bglen[j] ;
    }
     
    for (j=0; j<numrgcats; ++j) { 
     ZALLOC(bigh[j], bglen[j], HISTS *) ;
     bighist = bigh[j] ; 
     for (k = 0; k< bglen[j]; ++k) { 
      ZALLOC(bighist[k], 1, HISTS) ; 
      histpt = bighist[k] ; 
      clearhists(histpt) ;
      hipt = histinfo[j] ; 
      hipt -> bighistlen = bglen[j] ; 
     }
     sprintf(ss, "hists %d loaded\n", j) ;
     printmem(ss) ;
    } 


    maxmq = maxbq = 0 ; 

    ltot = 0 ; 
    ivzero(bglen, numrgcats) ;
    
    for (k=0; k<nrows; ++k) { 
     j = rgnum(data[k], ncols) ;
     if (j>=numrgcats) fatalx("rgnum overflow\n") ; 
     
     hipt = histinfo[j] ; 
     strcpy(hipt -> deaminbases, "CGCG") ; 
     bighist = bigh[j] ;   
     t = bglen[j] ;
     histpt = bighist[t] ;  
     long2hists(histpt, data[k], ncols) ;  // 
     ++bglen[j] ;
     a1 = histpt -> mq ; 
     a2 = histpt -> bq ; 
     hipt -> maxmq = MAX(hipt -> maxmq, a1) ;
     hipt -> maxbq = MAX(hipt -> maxbq, a2) ;
     if (a1>=hd1) fatalx("overflow 1 %d %d\n", a1, hd1) ;
     if (a2>=hd2) fatalx("overflow 2 %d %d\n", a2, hd2) ;
     maxmq = MAX(maxmq, a1) ;
     maxbq = MAX(maxbq, a2) ;
     a3 = histpt -> strand ; 
     a4 = histpt -> pp ; 
     x =  ptoa(a4, nump) ; 
     htab[a1][a2][a3][x][j] = t ; 
   }

  printmem("htabx") ;
  
/**
   bqlen = 4*(maxbq+1) ; 
   ZALLOC(bcqprob, bqlen, double) ;      

   for (j=0; j<numrgcats; ++j) { 
     hipt = histinfo[j] ; 
     bighist = bigh[j] ;   
     len = hipt -> bighistlen ; 
     for (a1=0; a1 <= maxmq; ++a1) { 
      for (a3 =0; a3<2; ++a3) { 
       for (x=0; x<=maxx; ++x) { 
        for (r=0; r<4; ++r) {
        vzero(bcqprob, bqlen) ;
        tnum = 0 ;
        for (t=0; t<len; ++t) {
         histpt = bighist[t] ; 
         if (a1 != histpt -> mq) continue ; 
         if (a3 != histpt -> strand) continue ; 
         a4 = histpt -> pp ; 
         if (x != ptoa(a4, nump)) continue ; 
          bq  = histpt -> bq ; 
          for (c=0; c<4; ++c) { 
            bcqprob[4*bq+c] += (double) histpt -> hist[4*r+c] ;  // r is fixed here 
          }
          ++tnum ; 
        }
 


    }}}}


   }

*/

   free(bglen) ;
   free2Dlong(&data, nrows) ;

   *phist = histinfo ;

  time2 = cputime(1) ; 
  printf("getadaptinfo time: %9.3f\n", time2-time1) ;

  printmem("getadaptx") ; 
  return numrgcats ; 
}








void clearkh(KINFO *kpt) 
{
  kpt -> kodeindex = -999999 ; 
  kpt -> hist = 0 ; 
  kpt -> string = NULL ;
}
/** 
 -197   rgstring unknown   
 -155   excessively long read   
 -133    No RG group but should be 
 -122    read position < 0 
 -109    Can't determine population from RG string
 -77     qmmode check fails 
 -66     read past last position in snp array 
 -11     Cigar string => indels 
 -7      Dup read
 -5      No pulldown SNP covered by read
 -4      pmdscore out of range
 -3      MQ out of range
 -2      bad read length 
  1      Read OK 
*/

void loadkh(KINFO **kh, int *inda, int x, int kode, char *string) 
{
  KINFO *kpt ; 
  
  inda[kode] = x ;      
  kpt = kh[x] ; 
  kpt -> kodeindex = kode ; 
  kpt -> string = strdup(string) ; 
}

void printkinfo(KINFO **kh, int len) 
{
   KINFO *kpt ; 
   int x, kode ; 
   long tot = 0, z ; 

  for (x=0; x<len; ++x) { 
   kpt = kh[x] ; 
   z = kpt -> hist ; 
   if (z <= 0) continue ;
   kode = kpt -> kodeindex ; 
   printf("kode: %4d ", kode) ; 
   printf("%10ld", z) ; 
   printf("  %40s", kpt -> string) ; 
   printnl() ;
   tot += z ;
  }
   printf("total:%4s ","") ; 
   printf("%10ld", tot) ; 
   printnl() ; 
} 

void addkbhist(int kode, int val) 
{
  static long ncall = 0 ; 
  static int *index, *windex ; 
  int offset = 10, ilen = 100  ; 
  int tkode, x ; 
  KINFO *kpt ; 
  tkode = kode + offset ; 

  if (tkode >= ilen) fatalx("(addkhist) overflow\n") ;
  if (tkode < 0 ) fatalx("(addkhist) underflow\n") ;
  ++ncall ;
  if (ncall == 1) {

   ZALLOC(windex, ilen, int) ; 
   ivclear(windex, -99999, ilen) ;
   index = windex + offset ;  

   x = 0 ; 

   loadkh(kbhlist, index, x, -1, "Invalid base") ;  ++x ; 
   loadkh(kbhlist, index, x, -2, "Surprise: mq, bq ,... not in table ") ;  ++x ;
   loadkh(kbhlist, index, x, -3, "Allele in bam does not match SNP alleles") ; ++x ;  
   loadkh(kbhlist, index, x, -4, "Symerror above threshold") ; ++x ; 
   loadkh(kbhlist, index, x, -5, "Rejected by base composition ajjustment") ; ++x ;
   loadkh(kbhlist, index, x,  1, "Base OK" ) ; ++x ; 

   kbhlen = x ; 
 }
 x = index[kode] ; 
 if (x<0) fatalx("(addkbhist) unknown kode\n") ; 
 kbhlist[x] -> hist += val ;

}


void addkhist(int kode, int val) 
{
  static long ncall = 0 ; 
  static int *index, *windex ; 
  int offset = 500, ilen = 1000  ; 
  int tkode, x ; 

  tkode = kode + offset ; 
  if (tkode >= ilen) fatalx("(addkhist) overflow\n") ;
  if (tkode < 0 ) fatalx("(addkhist) underflow\n") ;
  ++ncall ;

  if (ncall == 1) {

   ZALLOC(windex, ilen, int) ; 
   ivclear(windex, -99999, ilen) ;
   index = windex + offset ;  

   x = 0 ; 
   loadkh(khlist, index, x, -197, "rgstring unknown") ;  ++x ; 
   loadkh(khlist, index, x, -166,"read past last position in SNP array") ; ++x ; 
   loadkh(khlist, index, x, -155, "excessively long read") ;  ++x ;
   loadkh(khlist, index, x, -133, "No RG group but should be ") ;  ++x ;
   loadkh(khlist, index, x, -109, "Can't determine population from RG string") ; ++x ; 
   loadkh(khlist, index, x, -97, "rgstring unknown") ;  ++x ; 
   loadkh(khlist, index, x, -66,"Read past last position in SNP array") ; ++x ; 
   loadkh(khlist, index, x, -55, "excessively long read") ;  ++x ;
   loadkh(khlist, index, x, -33, "No RG group but should be ") ;  ++x ;
// defensive programming;  some kodes have 100 subtracted.  Should clean this up
   loadkh(khlist, index, x, -23, "RG category had empty histogram") ;  ++x ; 
   loadkh(khlist, index, x, -15, "Weird Cigar\n") ;  ++x ; 
   loadkh(khlist, index, x, -14, "Cigar has unsupported character or I/D at end") ; ++x ; 
   loadkh(khlist, index, x, -13, "No indel (indelsonly set)") ; ++x ; 
   loadkh(khlist, index, x, -12, "Paired read set but not pair") ;  ++x ; 
   loadkh(khlist, index, x, -11, "rgstring in badrglist") ; ++x ; 
   loadkh(khlist, index, x, -10, "Read length too long" ) ; ++x ; 
   loadkh(khlist, index, x, -9,  "Read length too short" ) ; ++x ; 
   loadkh(khlist, index, x, -8,  "RG group not in RG list") ; ++x ; 
   loadkh(khlist, index, x, -7,  "Duplicate read") ; ++x ; 
   loadkh(khlist, index, x, -6,  "MQ hi: out of range") ; ++x ; 
   loadkh(khlist, index, x, -5,  "No pulldown SNP covered by read") ; ++x ; 
   loadkh(khlist, index, x, -4,  "PMD score out of range") ; ++x ; 
   loadkh(khlist, index, x, -3,  "MQ lo: out of range") ; ++x ; 
   loadkh(khlist, index, x, -2,  "Bad read length" ) ; ++x ; 
   loadkh(khlist, index, x, -1,  "Cigar string => indels") ; ++x ; 
   loadkh(khlist, index, x,  1,  "Read OK" ) ; ++x ; 
   khlen = x ; 
 }

 x = index[kode] ; 
 if (x<0) fatalx("(addkhist) unknown kode %d\n", kode) ; 
 khlist[x] -> hist += val ;

}

int checkread(READ *readpt) 
{
// <0 if read rejected
  int t, strand, ipop, ispair ; 
  char c ;


  if ((readpt -> isdup) && (!keepdup)) return -7 ;
  if ((ipop = readpt -> ipop) <0) return -109 ;

  pthresh = &popthresh[ipop] ; 
  if (readpt -> mapq < pthresh -> lomapthresh) return -3 ;
  if (readpt -> mapq > pthresh -> himapthresh) return -3 ;

  if (readpt -> readlen > maxlen)  return -10 ; 
  if (readpt -> readlen <  minlen) return -9 ;

  ispair = pthresh -> ispair ;

  if ((ispair == YES) && (readpt -> ispair == NO)) return -12 ; 

  t = strlen(readpt -> cigar) ;          
  c = readpt -> cigar[t-1] ;
  if (c != 'M') return -1 ;
  if (t>4) return -1 ;
  if (t<2) return -1 ;

  t = indxstring(badrglist, nbadrg, readpt -> rgstring) ; 
  if (t>=0) return -11 ;

  if ((findupper(readpt -> refseq) == NULL) && (mustcover == YES)) {
   return -5 ;
  }

  if (readpt -> rgcat < 0) return -8 ;

  if (usedamage && (readpt -> pmdscore < -900))  return -6 ;

/**
  if (pmdthresh == NO)  return 1 ;
  if (readpt -> pmdscore <= pmdlo) return -4 ;
  if (readpt -> pmdscore >  pmdhi) return -4 ;
*/
// note that score = pmdlo fails => score = pmdlo = 0  = undamaged

  return 1 ;
}

void alloccadj(int ncat, int nedge)   
{
 int j, s ;

 ZALLOC(adjfac, ncat, double ***) ;  
 for (j=0; j<ncat; ++j) { 
  ZALLOC(adjfac[j], 2, double **) ; 
  for (s=0; s <=1; ++s) { 
   adjfac[j][s] = initarray_2Ddouble(2*nedge+1, 4, 1.0) ; 
  }
 } 

}

void loadcadj(double ****adjfac,  char *cadjname)  
{
 // adjac[j][s][xpos][t]  
 FILE *cfff ; 
 double **xx ; 
 double ww[4], ymin ; 
 int pp, jj, ss, t, k, a, i ;
 
 if (cadjname == NULL) return ;

 t = numlines(cadjname) ; 
 xx = initarray_2Ddouble(7, t, 1.0) ; 
 t = getxx(xx, t, 7, cadjname) ;

 for (k=0; k<t; ++k) { 
  pp = xx[0][k] ;  
  jj = xx[1][k] ; 
  ss = xx[2][k] ;
  for (i=0; i<4; ++i) { 
   ww[i] = xx[3+i][k] ; 
  }
  a = ptoa(pp, readedge) ;
// for oversample here 
// adjust ww (overflow) 
  if (undersample == NO) { 
   vmaxmin(ww, 4, NULL, &ymin) ; 
   vst(ww, ww, 1.0/ymin, 4) ;
  }
  copyarr(ww, adjfac[jj][ss][a], 4) ;
 }
 free2D(&xx, 7) ;
}

void printmem(char *tag) 
{

  double ymem ; 

  if (printmemory == NO) return ;
  ymem = calcmem(1)/1.0e6 ; 

  printf("memory: %s %9.3f\n", tag, ymem) ; 
  fflush(stdout) ;

}

int loadpanels(char *listname, char **spaneltags, char **spanels, SNP **snpmarkers, int numsnps) 
{

 char ***qlist ;
 int n, nx, k, x, j, t, tx ; 
 int xsum  ;
 SNP *cupt ;
 char **slist, *sx ; 

 if (listname == NULL) return 0 ;
 n = numlines(listname) ;
 ZALLOC(qlist, n, char **) ; 
 for (k=0; k<2; ++k) { 
  ZALLOC(qlist[k], n, char *) ;
 }

 nx = getnames(&qlist, n, 2, listname) ;

 for (k=0; k<nx; ++k) { 
   spaneltags[k] = strdup(qlist[0][k]) ;
   spanels[k] = strdup(qlist[1][k]) ;
 }
 if (nx > 32) fatalx("only 32 SNP panels allowed\n") ;

 for (k=0; k<nx ; ++k) { 
  xsum = 0 ;
  t = numlines(spanels[k]) ;
  ZALLOC(slist, t, char *) ; 
  tx = getlist(spanels[k], slist) ;
  for (j=0; j < tx; ++j) { 
   sx = slist[j] ; 
   x = snpindex(snpmarkers, numsnps, sx) ; 
   if (x<0) continue ; 
   cupt = snpmarkers[x] ; 
   putbit(&cupt -> scount, k, 1) ;
   ++xsum ; 
  }
//printf("zzload %s %d\n", spanels[k], xsum) ;
  freeup(slist, t) ;
 }

 freeup(qlist[0], n) ; 
 freeup(qlist[1], n) ; 
 free(qlist) ; 
 freesnpindex() ;

 return nx ;

} 
 
void
calccover(SNP **snpmarkers, int numsnps, int panel, int *ccount)
{
 int k, t ;
 SNP *cupt ; 

 ivzero(ccount, 3) ; 
 for (k=0; k<numsnps; ++k) { 
  cupt = snpmarkers[k] ; 
  if (cupt -> ignore) continue ;
  if (cupt -> chrom > numchrom) continue ; 
  if (panel < 100) { 
   t = getbit(cupt -> scount, panel) ; 
   if (t==0) continue ;
  }
  ivvp(ccount, ccount, cupt -> bcount, 3) ;
 }
}
void
printcover(char *tag, int *ccount) 
{

 double y; 
 static int ncall = 0 ; 

 ++ncall ; 
 if (ncall == 1) { 
  printf("%10s  %10s ", "", "Panel") ; 
  printf(" %10s ", "SNPs") ;
  printf(" %10s ", "Hits") ;
  printf(" %12s ", "Mean Depth") ;
  printnl() ;
 }

 printf("%10s  %10s ", "coverage:", tag) ; 
 printf(" %10d ", ccount[0]) ;
 printf(" %10d ", ccount[1]) ;
 y = 0 ;
 if (ccount[0] > 0) { 
  y = (double)  (ccount[2]) ; 
  y /= (double) (ccount[0]) ; 
 }
 
 printf(" %12.4f", y) ;
 printnl() ;

}

