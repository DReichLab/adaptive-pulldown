#include <libgen.h>
#include <nicklib.h>
#include <globals.h>
#include <getpars.h>
#include <nicksam.h>

#include "admutils.h"
#include "mcmcpars.h"
#include "mcio.h"  
#include "popsubs.h" 
#include "pmdsubs.h" 
#include "cigsubs.h" 


#define WVERSION   "2205" 

#define MAXCHROM  100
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
// singlebam mode compulsory (bamname:   sampname:) 
// snp alleles must be set valid
// readdepth added (big output file) ;
// maxfullpops  1000 
// very long reads trapped 
// MAXPOPS 5000
// code cleaned for O2
// new db format (4 fields) upward compatible
// readedge added
// rgcats added
// polymask added  (shop 1000G polymorphic fa)
// rgsplit added
// killcpg  added  
// cpgonly  added  
// minlen, maxlen added
// pmd_nick  -- new damage routine
// striprc (old RC, DS codes removed) 
// mqclip
// write_unmapped  closesam works with pipes
// bug involving dups fixed
// skipcontiglist added.  bam output only.  bam/cram output now compulsory.  bugfix 
// damagescore bug fixed polymask was required , and MT dup processing corrected
// emiter added
// damagescore bug fixed nick25 edge case with RGcat emptyd
// fancydamage added
// prevpostpub added
// nick26 added.  Bases with qual < minbq (20) ignored



#define MAXFL  50   
#define MAXSSS  8192
#define MAXPOPS 5000
#define MAXRG 50000 

#define MAXL 150 
#define MINL 8 

int pulldownmode = NO ; 
int pullmode = NO ;
int printtable = NO ;
int printmemory  = NO ;
char **rglist ; 
int *rgpops, numrg = 0  ;
char **iublist = NULL ; 
int flipstrand = NO ;  // debug/test only
char *skipcontiglist = NULL ;
char **skipcontigs ;
int nskipcontigs  = 0 ;

char *dstag = "ds:f:" ; 
char *rctag = "rc:i:" ; 
int oldtags = NO ;

int *threshlo, *threshhi, *quallo ;
char *iubpops = NULL ;
int numiub = 0 ;
int printcount = NO ;
int usechimp = NO ;
int rgsplit = NO ;
int posverbose = -999999 ;
int scoremt  = NO ;
int ultima  = NO ;
int bqclip = 999 ;  
int mqclip = 999 ;  
int write_unmapped = NO ;
int emiter = 1000 ;
int fancydamage = NO ;
int prevpostpub = NO ;
double pmdflat = 0.0 ;

long gxread = 0, gxwrite = 0  ; 

char *iubfile =  NULL ;
char *samxtra = NULL ;
char *dbfile = NULL ;
char *readbam = NULL ; 
char *bamname = NULL, *sampname = NULL ;
char *readdepthname = NULL ;
int  singlebam = YES ;
//int maxread = 1000*1000*1000 ; // debug
int debug = NO ;
int maxread = -1 ;
char xregname[10], yregname[10], mtregname[10], zregname[10] ;
char **reglist ; 
char **fareglist ; 
int nreglist = 0, *regprocessed, mtprocessed = NO  ; 
int maxreglist = 10000 ;  
int printrd = NO ;

char *parname = NULL ;
char *xtag = NULL ;
char *outparname = NULL ;
char *oldlogfilename = NULL ; 


int rgonly = NO ; // yes prints rg group and quits
int keepdup = YES ;
int processdups  = NO  ;

int pmdoff = 0 ;
double pontus_p = 0.3 ; 
double pontus_c = 0.01 ; 
double pontus_pi = 0.001 ; 

double pmdlo = -999 ;
double pmdhi = 999 ;

int minlen = MINL ; 
int maxlen = MAXL ; 

int emestonly = NO ;

char *tempfilename = NULL ;
int deletetemp = YES ; 

char *udgmode = "nick22" ;
int udgtype = -1 ;

char *trashdir = "/var/tmp" ;
extern int verbose  ;
int qtmode = NO ;
long numpoly = 0 ; 

int striprc = YES ; // strip RC and DS codes

int rgmiss = 0 ;

int checkmode = NO ;

char **samplist ; 
int nsamps ;

int minchrom = 1 ;
int maxchrom = 24 ;
int xchrom = -1 ;
int basewindow = 0 ;

char *reffasta = NULL ;

char *outputname = NULL ;
FILE *ofile ;

double fakespacing = 0.0 ;
char  unknowngender = 'U' ;

char *regname = NULL ;
char **iublist ;
char *regstring = NULL ; 
int reglen ;

char *rstring ; 

char *poplistname = NULL ;
char **poplist ;
char **rawpoplist ;
char **fullpoplist ;

char *badrgname = NULL ; 
char **badrglist ; 
int nbadrg = 0 ;

int npops=0, nfpops = 0, ret ; 
int seed = 0  ; 

char *fasta ;

char *histfilename = NULL ;
char histf2[MAXSTR] ;
char *ref[1] ;  // ref seq name

char *polyref[1] ;  // poly seq name
char *polystring  = NULL; 
char *cpgstring  = NULL; 
int  polylen ;
int polymask = YES ;  
int killcpg = NO ;
int cpgonly = NO ;

READ  **readlist, *readpt, *readptx, *rpt ; 
THRESH *pthresh, ptx ;


  double pmdquant = 0.1 ;  
  int **pmdhist ; 
  double pmdqlo, pmdqhi ; 
  int npmdhist ;

char *samtoolspath="samtools" ; 

char *outbam = NULL ;
long  nrecout = 0  ; 
int  onlygoodout = NO ;
int  writeall = YES ;
int cest[4] ; 

char *rgcatsname = NULL ;
int numrgcats = 1 ;  
char **rgclist ; 
int *rgcats ; 
int hasrggroup = YES ;
char *refname = "Href" ;
int mustcover = NO ;
int printrgcount = NO ; 
long  badcigar = 0 ;
int lomap = 10, loqual = 20, ispair = NO  ;
    
KINFO **khlist, **kbhlist ; 
int khlen = 0 ; 

HISTS ***bighistlist ;  
HISTS ***bighistlistu ;  
HISTS ***bigh ; 
HISTS **bighist ;  

int  *bghlen, bighistlen ;

HISTINFO **histinfo ;  
HISTINFO **histinfou ;  
HISTINFO **hinfo ;  

int *****htable ; 
int *****htableu ; 
int *****htab ; 

int maxmq, maxbq, nump, readedge = 10  ;
int hd1, hd2, hd3, hd4 ;
int *bglen ; 

int **prevcount ;
int **postcount ;

double ***ztable ;  // for drfancy
double ****zscore ;    // rcat strand prev/post (A, C, G, T)
double **zsc ; 

char *adapthist = NULL ;
 long *lengthhist ;
 int toplength = 1000 ;


void readcommands(int argc, char **argv) ;
long setgenoblank (SNP **snpmarkers, int numsnps, int numindivs)   ;
int readfa1(char *faname, char **pfasta, int *flen) ;
char *myfai_fetch(faidx_t *fai, char *reg, int  *plen) ;
int  mksamplist(char **samplist, Indiv **indivmarkers, int numindivs) ;
void loadreg(char *reg) ;   
void mkpop (char **rawpops, char **pops, int n) ;
void calccount(int ***countarr, int firstsnp, int lastsnp) ;
void  cleanthresh(THRESH *pthresh)  ;
int getgt(int *aa) ;
int okdepth(int depth, THRESH *pthresh)  ;
double newpmd(READ *readpt, int *validpos)  ;
int stripindivs(Indiv **indivmarkers, int numindivs) ;

int getfalist(char **poplist, int npops, char *dbfile, char **iublist)  ;
int checkread(READ *readpt)  ;
int setudgtype(char *mode) ; 
void clearhist(HIST *hpt)  ;
void clear4D(int ****table, int x1, int x2, int x3, int x4, int val) ;  
void dumphist (char *histfilename) ;
int getrgcat(int *rgcats, char **rgclist, int numrgc, char *rggroup) ;
void makergcats(char *rrr, char *bamname) ;
int qcpg1(int pos, char *regstring, int reglen) ;
int countsam(int first, int last) ; 
int callsam() ; 
void loadkh(KINFO **kh, int *inda, int x, int kode, char *string) ;
void printkinfo(KINFO **kh, int len)  ;
void closesam(char *inbam, char *outbam) ;
void outbhdr(char *inbam, char *outbam)  ;
void setcpg(char *cpgstring, char *regstring, int reglen) ;
int  getadaptinfo(HISTINFO ***phist, char *iname, int ultmode)  ;
void zalh(int hd1, int hd2, int hd3, int hd4, int ncats)  ; 
void zalhu(int hd1, int hd2, int hd3, int hd4, int ncats)  ; 
void clearhists(HISTS *hpt) ; 

int atop(int a, int nump)  ;
int ptoa(int a, int nump)  ;
void printh(HISTS **bighist, HISTINFO *hinfo)  ;
void printc(int *perrhist, int *pcovhist, int n) ;
void long2hists(HISTS *hpt, long *a, int ncols)  ; 
void hists2long(HISTS *hpt, long *a)  ; 
int rgnum(long *dd, int n) ;
void writerc(char *buff, int ret, double pmdscore)  ;
void  printrgc(char **rgclist, int *rgcats, long *rgcount, int numrg) ; 
int getfareglist(char **fareglist, char *fname) ;
void striprcds(char *buff) ;
int writeunmapped(char *inbam, FILE *samout)   ;
int loadztable(double ***ztable, char *adaptinfo) ;  
int flnum(READ *readpt, char *rstring, int rlen, char *polystring, int polylen, int *xf, int *xl) ;
double mkdist2D(double **a, int **b, int nrows, int ncols) ; 
 
FILE *samstream, *samout ;


int main(int argc, char **argv)
{

  int i, j, k, d, n, kk, g, s, t, tt, ccheck, x, isbad ; 
  int pos, isnp, jsnp, gval ;
  SNP *cupt ;
  Indiv *indx ;
  char *polyname = "polymask" ;
  double *damvals, *****eex = NULL, *****ddx = NULL ;


  int numvind, nignore, numrisks = 1 ;
  int chrom, lastchrom = -1 ;  
  int firstsnp, rlen, mlen  ;
  int lastsnp, lensnp ; 
  int ***countarr, depth ;
  char ss[MAXSTR] ;

  long *rgcount ;
  int isok, t1, t2 ; 
  double meandepth, ymem ;
  FILE *readdfff = NULL, *fjunk ;

  int mq, bq, pp, ww[100] ; 
  int a, b ;
  int d1, d2, d3, d4 ;  
  int a1, a2, a3, a4 ;  
  double **xx ;  
  int **snppos, *fpos, *lpos ; 
  int retkode ; 
  int *clist, nclist=0 ; 
  long xlong ;
  int numreads = 1 ;
  int nfareglist  ;  
  char *sx, *badsx ;
  int xnumrgcats ;
  int iscram = NO ;
  int rnum, nprocess = 0 ;
  double *zpp, *zbb, **dmat, y ;    
  double **work2 ;
  double ychi, ytail ;

  cputime(0) ;
  calcmem(0) ;

  ofile = stdout; 

  ref[0] = polyref[0] = NULL ; 

  readcommands(argc, argv) ;

  prevcount = initarray_2Dint(4, 4, 0) ;
  postcount = initarray_2Dint(4, 4, 0) ;
  work2 = initarray_2Ddouble(4, 4, 0) ;
  if (polyref[0] != NULL) polymask = YES ;


   pthresh = &ptx ;
   if (parname == NULL) { 
    printf("version: %s\n", WVERSION) ; 
    return 0 ;
   }

   printf("version: %s\n", WVERSION) ; 
   printnl() ;

   if (oldtags) setoldtags() ; 
   if (writeall == NO) {
    scoremt = NO ;
    write_unmapped = NO ;
   }
   if (processdups) keepdup = YES ;

   if (outbam == NULL) { 
    fatalx("*** No output bam or cram specified.  This is now compulsory\n") ;
   }
   else { 
    printf("output bam/cram: %s\n", outbam) ; 
   }
   iscram = isitcram(outbam) ;

   nskipcontigs = 0 ;
   if (skipcontiglist != NULL) { 
    if (iscram) fatalx("cram output and skipcontiglist not supported!\n") ;
    nskipcontigs = numlines(skipcontiglist) ; 
    ZALLOC(skipcontigs, nskipcontigs, char *) ;
    nskipcontigs  = getlist(skipcontiglist, skipcontigs) ; 
   }

   histfilename = adapthist ;
   if (histfilename == NULL) fatalx("no histfile!\n") ;

   setrcstrip(striprc) ;
   udgtype = setudgtype(udgmode) ;
   udgtype = 10 ;
   t = strcmp(udgmode, "nick25") ; 
   if (t==0) udgtype = 20 ;
   t = strcmp(udgmode, "nick26") ; 
   if (t==0) udgtype = 40 ;
   printf("udgtype: %d\n", udgtype) ;
   clearpmdhist(1) ;

  readdepthname = NULL ;

  printf("damagescore: version: %s\n", WVERSION) ; 
  if (cpgonly) killcpg = NO ;
  if (outputname != NULL) openit(outputname, &ofile, "w") ;
  singlebam = YES ;

  if (seed == 0) seed = filehash(parname) ; 
  SRAND(seed) ; 
  printf("seed: %d\n", seed) ;

  if (basewindow > 0) { 
   t = basewindow % 2 ; 
   if (t==0) ++basewindow ;  // force odd
  }


  if (numchrom<0) numchrom = 22 ;  
  if (numchrom != 22)  printf("numchrom: %d\n", numchrom) ;
  sprintf(xregname, "%d", numchrom+1) ;  
  sprintf(yregname, "%d", numchrom+2) ;  
  sprintf(mtregname, "%d", 90) ;  

  if (readdepthname != NULL)  openit(readdepthname, &readdfff, "w") ;

  ZALLOC(rglist, MAXRG, char *) ;
  ZALLOC(rgpops, MAXRG, int) ;

  ZALLOC(lengthhist, toplength+1, long) ;

  nbadrg = 0 ;
  if (badrgname != NULL) { 
   nbadrg = numlines(badrgname) ; 
   ZALLOC(badrglist, nbadrg, char *) ; 
   nbadrg = loadlist(badrglist, badrgname) ;
  }
  if (pmdflat>0) printf("pmdflat: %9.3f\n", pmdflat) ;

   if (bamname == NULL) fatalx("no bamname!\n") ;
   t = openit_trap(bamname, &fjunk, "r") ; 
   if (t==NO) fatalx("failed to open %s\n", bamname) ;
   fclose(fjunk) ;

   ZALLOC(reglist, maxreglist, char *) ;   
   ZALLOC(fareglist, maxreglist, char *) ;   
   nreglist = getreglist(&reglist, bamname) ;
   printf("reglist:\n") ; printstringsw(reglist, nreglist, 12, 5) ;

   ZALLOC(regprocessed, nreglist, int) ; // NO
   mtprocessed = NO ;

  if (rgsplit) {  
   rgcatsname = mytemp("rggroups") ; 
   makergcats(rgcatsname, bamname) ;
  }

  

  numrgcats = 1 ;  
  xnumrgcats = getadaptinfo(&histinfo, adapthist, 0) ; // sets htable

  if (rgcatsname != NULL) {  
   t = numlines(rgcatsname) ;  
   ZALLOC(rgclist, t, char *) ; 
   ZALLOC(rgcats, t, int) ;  
   xx = initarray_2Ddouble(1, t, -1) ; 

   numrg = getxxnames(&rgclist, xx, t, 1, rgcatsname) ;
   fixit(rgcats, xx[0], numrg) ; 
   free2D(&xx, 1) ; 
   ivmaxmin(rgcats, numrg, &numrgcats, NULL) ;  
   ++numrgcats ;  
   printnl() ; 
  
   printf("rgcats: %d\n", numrgcats) ;  
   hasrggroup = YES ;
   for (k=0; k< numrg; ++k) { 
     printf("%30s %3d\n", rgclist[k], rgcats[k]) ;
   }
   printnl() ; 
  }

  else hasrggroup = NO ;

      
  if (numrgcats > xnumrgcats) fatalx("rgcats has stack number too large for histogram\n") ; 
  numrgcats = xnumrgcats ;

  printf("number of stacks: %d\n", numrgcats) ; 
  ZALLOC(ztable, numrgcats, double **) ; 
  
  for (j=0; j<numrgcats; ++j) { 
   ztable[j] = initarray_2Ddouble(2, 12, .25) ;   
  }
  
  loadztable(ztable, adapthist) ;  


    if (ultima) { 
     mkfname2(histf2, histfilename) ;
     getadaptinfo(&histinfou, histf2, 1) ;          
   }


   fflush(stdout) ;


   printf("maxmq: %d ", maxmq) ;
   printf("maxbq: %d ", maxbq) ;
   printnl() ;

   ZALLOC(damvals, numrgcats, double) ; 
   zscore = initarray_4Ddouble(numrgcats, 2, 2, 4, 0) ;
// if fancydamage NO this will stay 0
// cat, strand 5' 3' base 

   if (udgtype == 20) { 
     emsetup(damvals, &eex, &ddx, histinfo, numrgcats, emiter) ; 
     emdamage(damvals, eex, ddx, histinfo, bighistlist, htable, numrgcats)  ;
     emcreatepars(damvals, eex, ddx, histinfo, bighistlist, htable, numrgcats, 0, pmdflat)  ;
     for (k=0; k<numrgcats; ++k) {  
      if (fancydamage == NO) break ;
      for (s=0; s<=1; ++s) {  // strand

       zpp = ztable[k][s] ; 
       zbb = zpp+8 ;  
       y = drfest(zpp, zbb,  k, zscore[k][s][0]) ; 
       printf("zscore: %d %d %d %9.3f::", k, s, 0, y) ; printmat(zscore[k][s][0], 1, 4) ;


       zpp += 4;  // post 
       dmat = ddx[k][s][readedge] ; 
       y = drfest(zpp, zbb, k, zscore[k][s][1]) ; 
       printf("zscore: %d %d %d %9.3f::", k, s, 1, y) ; printmat(zscore[k][s][1], 1, 4) ;

      }}

     if (emestonly) enuf("emestonly set\n") ; 
   } 

   ivzero(cest, 4) ;  

  nsamps = 1 ;
  ZALLOC(samplist, nsamps, char *) ;
  if (sampname == NULL) fatalx("no sampname!\n") ;
   printf("sampname: %s\n", sampname) ;
  samplist[0] = strdup(sampname) ;

  poplist = samplist ;
  
  fflush(stdout) ;

  setref(&reffasta, iubfile, "Href") ;     
  ref[0] = strdup(reffasta) ;
  printf("reference: %s\n", reffasta) ; 
 

   if (polymask) {
    getfalist(&polyname, 1, iubfile, polyref) ;  
    printf("polymask: %s\n", polyref[0]) ; 
   }
// check that all bam chromosoms in refereme  
   nfareglist = getfareglist(fareglist, reffasta)  ;  
   isbad = NO ; 
   for (k=0; k<nreglist; ++k) { 
    sx = reglist[k] ;
    t = indxstring(skipcontigs, nskipcontigs, sx) ; 
    if (t>=0) continue ;
    t = indxstring(fareglist, nfareglist, sx) ; 
    if (t<0) {
     printf("contig %s not in reference\n", sx) ;
     isbad = YES ;
     badsx = strdup(sx) ;
    }
   }
  if (writeall == NO) isbad = NO  ;
   if (isbad == YES) fatalx("exiting -- missing contig: %s\n", badsx) ; 
  
   
  
  ZALLOC(khlist, 1000, KINFO *) ; 
  for (i=0; i<1000; ++i) { 
   ZALLOC(khlist[i], 1, KINFO) ; 
   clearkh(khlist[i]) ;
  }

   npops = 1 ;
   ZALLOC(poplist, npops, char *) ;
   ZALLOC(rawpoplist, npops, char *) ;
   ZALLOC(fullpoplist, MAXPOPS, char *) ;

   fullpoplist[0] = poplist[0] = rawpoplist[0] = strdup(sampname) ; 

// must fix indivmarkers for missings.

 setthreshx(pthresh) ;

  ZALLOC(rglist, MAXRG, char *) ;
  ZALLOC(rgpops, MAXRG, int) ;

  nbadrg = 0 ;
  if (badrgname != NULL) { 
   nbadrg = numlines(badrgname) ; 
   ZALLOC(badrglist, nbadrg, char *) ; 
   nbadrg = loadlist(badrglist, badrgname) ;
  }

   if (bamname == NULL) fatalx("no bamname!\n") ;

  if (rgonly) { 
   printf("rgonly set\n") ;
   printf("##end of damagescore\n") ;
   return 0 ;
  }

  countarr = NULL; lensnp = -1 ;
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
   if (xchrom == 90) scoremt = YES ;


   nclist = maxchrom - minchrom + 3 ; 
   ZALLOC(clist, nclist, int) ; 
   x = 0 ; 
   for (chrom=minchrom; chrom <= maxchrom; ++chrom) { 
    if (findfirst(clist, x, chrom) >= 0) continue ;
    clist[x] = chrom ; 
    ++x ; 
   } 

   nclist = x ; 
   if (scoremt) { 
    chrom = 90 ; 
    if (findfirst(clist, x, chrom) <0) {
     clist[nclist] = chrom ; 
     ++nclist ;
    }
   }

  for (x = 0 ; x < nclist; ++x) { 
   chrom = clist[x] ; 

    sprintf(ss, "%d", chrom) ;
    loadreg(ss) ;

    strcpy(zregname, regname) ; 
    t = strcmp(regname, xregname) ;  if (t==0) strcpy(zregname, "X") ;
    t = strcmp(regname, yregname) ;  if (t==0) strcpy(zregname, "Y") ;
    t = strcmp(regname, mtregname) ; if (t==0) strcpy(zregname, "MT") ;

    rnum = indxstring(reglist, nreglist, zregname) ; 
    printf("zzreg %s %d\n", regname, rnum) ; 
    if (rnum<0) continue ; 
    if (regprocessed[rnum]) continue ;  

    printf("calling sam chrom:%s\n", ss) ; fflush(stdout) ; 
    fflush(stdout) ; 
    retkode = callsam() ; 
    if (retkode < 0) {
      printf("*** warning chromosome %s not in bam!\n", chrom) ;
      continue ;
    } 
    printf("called sam\n") ; fflush(stdout) ; 
    n = countsam(1, reglen) ; 
    printf("reg: %s  reads: %d\n", regname, n) ; fflush(stdout) ;

    printf("chrom %s processed\n", zregname) ;
    rnum = indxstring(reglist, nreglist, zregname) ; 
    if (rnum<0) fatalx("badbug\n") ;
    regprocessed[rnum] = YES ;  
    if (chrom == 90) mtprocessed = YES ; // defensive programming
    ++nprocess ;
    fflush(stdout) ;
  }
 fflush(stdout) ;

 if (nprocess >0) closesam(bamname, outbam) ;
 else printf("no chromosomes processed! no bam written") ;
// orobably should call outbhdr() ;

 printf("outbam written; badcigar: %ld:\n", badcigar) ;
 printf("records read: %ld  written: %ld\n", gxread, gxwrite) ;
 if (gxread != gxwrite) printf("mismatch in records read and written\n") ; 

 //printf("pmd numpoly %ld\n", numpoly) ; 
 printf("Histogram of read lengths\n") ; 
  for (k=0; k <= toplength; ++k) { 
   xlong = lengthhist[k] ;  
   if (xlong==0) continue ; 
   printf("readlen: %4d %8ld\n", k, xlong) ;
  }

 if (numrg>0) {
  printbadrgs() ;
  if (rgmiss>0) printf("*** reads with no RG group: %d\n", rgmiss) ; 
 }

 printnl() ;
 printpmdhist() ;

 printrgc(rgclist, rgcats, rgcount, numrg) ; 

 printnl() ;
 printnl() ;
 printf("Histogram of read return codes\n") ; 
 printkinfo(khlist, khlen)  ; 
 printnl() ;

// printf("zzpostpub: %d\n", prevpostpub) ; prevpostpub = YES ; 
 if (prevpostpub) {
  printf("prevcount:\n") ;
  printimatl2D(prevcount, 4, 4) ;
  ychi = mkdist2D(work2, prevcount, 4, 4) ; 
  ytail = rtlchsq(3*3, ychi) ;
  printf("prevdist: chisq %9.3f tail %9.3f\n", ychi, ytail) ;
  printmat2D(work2, 4, 4) ; 
  printnl() ;

  printf("postcount:\n") ;
  printimatl2D(postcount, 4, 4) ;
  ychi = mkdist2D(work2, postcount, 4, 4) ; 
  ytail = rtlchsq(3*3, ychi) ;
  printf("postdist: chisq %9.3f tail %9.3f\n", ychi, ytail) ;
  printmat2D(work2, 4, 4) ; 

 }

 ymem = calcmem(1)/1.0e6 ; 
 printf("##end of damagescore: %12.3f seconds cpu %12.3f Mbytes in use\n", cputime(1), ymem) ;

  return 0 ;
}
int okdepth(int depth, THRESH *pthresh)  
{
  if (depth<=0) return NO ;
  if (depth<0) return NO ;
  if (depth <  pthresh -> lobasedepth) return NO ;
  if (depth >  pthresh -> hibasedepth) return NO ;
  return YES   ;


}
int getgt(int *aa) 
{
  int depth ; 
  double pref ;

  depth = intsum(aa, 2) ;
  if (depth==0) return -1 ;

  if (aa[0]==aa[1]) return 2*ranmod(2) ;


  if (aa[0]==0) return 0 ;
  if (aa[1]==0) return 2 ;

  pref = (double) aa[0] / (double) depth ; 
  if (prob1(pref)==YES) return 2 ; 
  return 0 ;
}

void readcommands(int argc, char **argv) 

{
  int i,haploid=0;
  phandle *ph ;
  char str[5000]  ;
  char *tempname ;
  char *tparams ;
  int n ;

  while ((i = getopt (argc, argv, "r:p:t:u:cvVs")) != -1) {

    switch (i)
      {

      case 'p':
	parname = strdup(optarg) ;
	break;

      case 't':
	xtag = strdup(optarg) ;
	break;

      case 'v':
	printf("version: %s\n", WVERSION) ; 
	break; 

      case 'c':
	checkmode = YES ;
	break; 


      case 'u':
	udgmode = strdup(optarg) ;
        break ;

      case 'V':
	verbose = YES ;
	break; 

      case 's':
	seed = seednum() ;  // random seed;  No exact replay 
	break;

      case 'r':
	oldlogfilename = strdup(optarg) ;
        randomname(&tempname) ;
        tparams = mytemp(tempname) ;
        mkparamfile(oldlogfilename, tparams) ; 
        parname = strdup(tparams) ;
        fflush(stdout) ;
        break ; 

      case '?':
	printf ("Usage: bad params.... \n") ;
	fatalx("bad params\n") ;
      }
  }

         
   if (parname == NULL) { 
    printf("no parameters!\n") ;
    return ;
   }
   printf("##parameter file: %s\n", parname) ;
   ph = openpars(parname) ;
   dostrsub(ph) ;
   fixpars(ph, xtag) ;
   fixpars(ph, basename(argv[0])) ;

   getstring(ph, "bamname:", &bamname) ;  
   getstring(ph, "cramname:", &bamname) ;  
   getstring(ph, "newbam:", &outbam) ;  
   getstring(ph, "outcram:", &outbam) ;  
   getstring(ph, "pullitbam:", &outbam) ;  
   getstring(ph, "pullitcram:", &outbam) ;  
   getstring(ph, "pullitfile:", &outbam) ;  
   getstring(ph, "sampname:", &sampname) ;  
   getstring(ph, "refname:", &refname) ;  
   getstring(ph, "referencefile:", &reffasta) ;  
   getint(ph, "minchrom:", &minchrom) ;
   getint(ph, "maxchrom:", &maxchrom) ;
   getint(ph, "chrom:", &xchrom) ;
   getint(ph, "rgonly:", &rgonly) ;
   getint(ph, "flipstrand:", &flipstrand) ;
   getint(ph, "printmemory:", &printmemory) ;
   getint(ph, "maxread:", &maxread) ;
   getint(ph, "seed:", &seed) ;
   getint(ph, "numchrom:", &numchrom) ;
   getint(ph, "scoremt:", &scoremt) ;
   getint(ph, "printrd:", &printrd) ;
   getint(ph, "posverbose:", &posverbose) ;
   getint(ph, "bqclip:", &bqclip) ;
   getint(ph, "mqclip:", &mqclip) ;
   getint(ph, "basewindow:", &basewindow) ;
   getint(ph, "deletetemp:", &deletetemp) ;
   getstring(ph, "tempfilename:", &tempfilename) ;
   getint(ph, "striprc:", &striprc) ;
   getint(ph, "oldtags:", &oldtags) ;
   getint(ph, "debug:", &debug) ;
   getint(ph, "write_unmapped:", &write_unmapped) ;
   getint(ph, "keepdup:", &keepdup) ;
   getint(ph, "keepdups:", &keepdup) ;
   getint(ph, "processdups:", &processdups) ;
   getint(ph, "fancydamage:", &fancydamage) ;

   getint(ph, "lomap:", &lomap) ;
   getint(ph, "loqual:", &loqual) ;
   getint(ph, "pair:", &ispair) ;
   getint(ph, "ispair:", &ispair) ;

   getstring(ph, "histfilename:", &adapthist) ;
   getstring(ph, "fadatabase:", &iubfile) ;
   getstring(ph, "readbam:", &readbam) ;
   getstring(ph, "badrgname:", &badrgname) ;
   getstring(ph, "readdepthname:", &readdepthname) ;
   getstring(ph, "ref:", &reffasta) ;  
   getint(ph, "pmdoff:", &pmdoff) ;  // offset to reduce qual by   for example 30 if bam has manu qual = 60

   getstring(ph, "udgmode:", &udgmode) ;
   getstring(ph, "samtools:", &samtoolspath) ;
   getstring(ph, "samtoolspath:", &samtoolspath) ;
   getstring(ph, "rgcats:", &rgcatsname) ;
   getstring(ph, "rgcatsname:", &rgcatsname) ;
   getlongstring(ph, "samxtra:", &samxtra) ;
   getint(ph, "readedge:", &readedge) ;
   getint(ph, "killcpg:", &killcpg) ;
   getint(ph, "cpgonly:", &cpgonly) ;
   getint(ph, "polymask:", &polymask) ;
   getstring(ph, "polymaskfile:", &polyref[0]) ;
   getint(ph, "rgsplit:", &rgsplit) ;
   getint(ph, "writeall:", &writeall) ;

   getint(ph, "minlen:", &minlen) ;
   getint(ph, "maxlen:", &maxlen) ;
   getint(ph, "minlength:", &minlen) ;
   getint(ph, "maxlength:", &maxlen) ;
   getint(ph, "ultima:", &ultima) ;
   getint(ph, "indelaware:", &ultima) ;
   getint(ph, "emestonly:", &emestonly) ;
   getint(ph, "emiter:", &emiter) ;
   getstring(ph, "skipcontiglist:", &skipcontiglist) ;
   getint(ph, "prevpostpub:", &prevpostpub) ;
   getdbl(ph, "pmdflat:", &pmdflat) ;

   writeparsx(ph) ;
   closepars(ph) ;

   printnl() ;
   printf("sampname: %s\n", sampname) ;
// enuf("for now") ;

}

int readfa1(char *faname, char **pfasta, int *flen) 
{

 faidx_t *fai ;
 int k, len, t, ismt ;
 char *ttfasta, *qqfasta ;
 char ssreg[20] ;
 int ntry = 0, itry ;
 
 freestring(pfasta) ;

 *flen = 0 ;
 *pfasta = NULL ;

  if (faname  == NULL) { 
   return  0;
  }
  fai = fai_load(faname) ;
  strcpy(ssreg, regname) ;

  ismt = NO ;
  t = strcmp(regname, xregname) ; if (t==0) strcpy(ssreg, "X") ;
  t = strcmp(regname, yregname) ; if (t==0) strcpy(ssreg, "Y") ;
  t = strcmp(regname, mtregname) ; if (t==0) strcpy(ssreg, "MT") ;
  if (t==0) ismt = YES ; 
  

  ttfasta = myfai_fetch(fai, ssreg, &len) ;
  *flen = len ;
  if (ttfasta == NULL) { 
   printf ("***warning: no hetfa for %s :: %s\n", faname, ssreg) ;
   return len ;
  }
  if (ismt) { 
// pretend that MT is linear of twice length
   ZALLOC(qqfasta, 2*len+1, char) ; 
   strcpy(qqfasta, ttfasta) ;
   strcpy(qqfasta+len, ttfasta) ;
   *pfasta = strdup(qqfasta) ; 
   len = 2*len ; 
   freestring(&qqfasta) ;
  }
  else {
   *pfasta = strdup(ttfasta) ;
  }
  freestring(&ttfasta) ;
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
    loadreg(reg) ; 
    printf("(grabref) loadreg called\n") ;
   }
   lenx = MIN(len, reglen-pos+1) ; 
   if (lenx <= 0) { 
    cclear(refstring, '?', len) ; 
    refstring[len] = CNULL ;
    return -1 ;
   }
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
  int aa[4], t, k, tt ;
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
   

   if (polymask) {
    faname = polyref[0] ;
    readfa1(faname, &polystring, &polylen) ;
    
    printf("+++ polymask %s loaded;  length %d\n", rreg, polylen) ;
    if (polylen <= 0) fatalx(" %s fails to load\n", rreg) ;
    freestring(&cpgstring) ; 
    ZALLOC(cpgstring, reglen, char) ; 
    setcpg(cpgstring, regstring, reglen) ; 
    reglen = MIN(reglen, polylen) ;
   }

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
 int t, k, n, nr=0, kk, kreg ;
 char *ff ;
 static long ncall = 0 ; 

  if (bamname == NULL) fatalx("no bamname!\n") ;

  ++ncall ;
  if ((ncall==1) && (outbam != NULL)) { 
   outbhdr(bamname, outbam) ; 
  }
  

 if (regname == NULL) fatalx("regname:  compulsory\n") ;

 sprintf(rrr, "%s", regname) ;
 t = strcmp(regname, xregname) ; if (t==0) strcpy(rrr, "X") ;
 t = strcmp(regname, yregname) ; if (t==0) strcpy(rrr, "Y") ;
 t = strcmp(regname, mtregname) ; if (t==0) strcpy(rrr, "MT") ;

 kreg = t = indxstring(reglist, nreglist, rrr) ; 
 if (t<0) {
   printf("bad regname: %s %s\n", regname, rrr) ; 
   return -1 ;
 }
  
 if (bamname == NULL) fatalx("no bamname\n") ;

   if (samxtra == NULL) {
    sprintf(sss, "%s view %s %s ", samtoolspath, bamname, rrr) ;
   }
   else { 
    sprintf(sss, "%s view \"%s\" %s %s ", samtoolspath, samxtra, bamname, rrr) ;
   }
   n = 1 ;

 fflush(stdout) ;
 fprintf(stderr, "%s\n", sss) ;
 samstream = popen(sss, "r") ;
 printf("samstream opened\n") ; fflush(stdout) ; 
 return kreg ;
}

int checkrpos(READ *readpt, int firstpos, int lastpos)
{

  int lpos ; 
  if (readpt -> pos < firstpos) return NO ;
  lpos = readpt -> pos + readpt -> readlen -1 ; 
  if (lpos > lastpos) return NO ; 

  return YES ;

}

int countsam(int firstpos, int lastpos)   
{
  char line[MAXSSS+1] ;
  static int n=0 ;
  int nn=0, nprint = 0, ret, nraw = 0  ;
  int maxprint = 100 ;
  int ipop, refmatch, k, pp, t, tt, s, rr ;
  int pos, ntri = 0, nread = 0   ;
  int a, b ; 
  char ca, cb ;
  char cseq ;
  SNP *cupt ;
  static long nxread = 0, nrgood = 0, nxwrite = 0  ; 
  static long pubpmd = 0 ;
  double ypmd, qpmd, qqpmd, drfscore ; 
  int rgcat, skippmd ; 
  int zret ;
  int iswitch = NO ;
  int isdel ;
  int badpos ; 
  int xf, xl ;


   if (lastpos < firstpos) return nn ; 

    
    for (;;) {

     if (htable == htableu) fatalx("zzquit1\n") ;
     readpt = readlist[0] ;  
     readptx = readlist[1] ; 
     readpt -> parent =  readpt ;     // dangerous bend parent is (void) * ;

     if ((maxread >0) && (nn >= maxread)) break ;
      else ret = getreadfnorg(readpt, samstream) ;
//    printread(readpt) ; fflush(stdout) ;
      readpt -> pmdscore = 0.0 ;
      

      badpos = NO ;
      if (debug) { 
       t = ranmod(100*1000) ; 
       if (t == 0) readpt -> pos = -999 ;
      }
      ++nxread ; 
      if (ret == -55) { 
       writerc(NULL, ret, -999) ;
       continue ;
      }
      verbose = NO ;
      ++nn ;
      readpt -> mapq = MIN(readpt -> mapq, mqclip) ;

     if (ret == -99) break ;
     if (ret == -98) break ;

      ++gxread ; 

//   if (nxread > maxread) enuf("%ld reads processed!\n",  nxread) ;
     if (printrd) printread(readpt) ;

     t = MIN(toplength, readpt -> readlen) ; 
     ++ lengthhist[t] ;

     readpt -> isdel = isdel = isindel(readpt -> cigar) ;

     if (checkcigar(readpt -> cigar) == NO) {  
      ret = readpt -> rckode = -14 ;
      ++badcigar ; 
     }

  
     bigh = bighistlist ; 
     hinfo = histinfo ;
     htab  = htable ;
     iswitch = NO ; 
//
     if (ultima)  { 
       zret = fixindels(readpt, readptx) ; 
       if (zret<0) ret = readpt -> rckode = -14 ;
       readptx -> parent = readpt ;  // 
       readptx -> isfix = YES ;
       if (posverbose == readpt -> pos) {
        printf("checlr1\n") ;
        printread(readpt) ; 
        printread(readptx) ;
       }
       readpt = readptx ;
       if (isdel) {
        bigh = bighistlistu ;
        hinfo = histinfou ;
        htab = htableu ;
        iswitch = YES ;
       }
     } 

    if ((iswitch == NO) && (strlen(readpt -> seq) != strlen(readpt -> refseq)) ) { 
     printf("weird cigar??\n") ; 
     printread(readpt) ;   
     ret = readpt -> rckode  = -15; 
    } 
    fixbase(readpt, basewindow) ;

    ivclip(readpt -> iqual, readpt -> iqual, -999, bqclip, readpt -> readlen) ;
    if (bigh == NULL) fatalx("bad bug(bigh)\n")   ;  

     if ((maxread >0) && (nn >= maxread)) break ;

     ++nraw ;

     rgcat = readpt -> rgcat = 0 ;
     if (hasrggroup) rgcat = readpt -> rgcat = getrgcat(rgcats, rgclist, numrg, readpt -> rgstring) ;

     ret = 9999 ; 
     if ((rgcat>=0) && (hinfo[rgcat]-> maxmq < 0)) ret = -8 ;
     if (ret > 0) ret = checkread(readpt) ;

     if ((ret != -29) && checkrpos(readpt, firstpos, lastpos) == NO) { 
      ret = -22 ;
     }

     if ((ret == -22) || (ret == -29) || (ret == -8)) { 
      writerc(readpt -> readbuff, ret, -999) ;  
      continue ; 
     }

      
     ypmd = readpt -> pmdscore ; 
         
     if (htable == htableu) fatalx("zzquit3\n") ;
     pos = readpt -> pos ;
     if (pos == posverbose) printf("pos: %d  checkread: %d\n", posverbose, ret) ;  

     if (flipstrand) readpt -> strand = 1 - readpt -> strand ;

     if (ret == -133) { 
      ++rgmiss ;
     }



     skippmd = NO ;
     if (ret == -133) skippmd = YES ;
     if (ret == -55) skippmd = YES ;
     if (ret == -29) skippmd = YES ;
     if (ret == -22) skippmd = YES ;
     if (ret == -7)  skippmd = YES ;
     if (ret == -8)  skippmd = YES ;
     if (ret == -14) skippmd = YES ; // no damagescore for indels
     if (ret == -1) skippmd = YES ; // no damagescore for indels
     if (ret == -3) skippmd = YES ; // mq out of range 

      
     ypmd = readpt -> pmdscore ; 
     if (udgtype == 40) ypmd = -3 ;

    if (htable == htableu) fatalx("zzquit2\n") ;
    if (skippmd == NO)  {
   
//   if (nxread < 100) verbose = YES ;
     switch (udgtype) 
      {
      case 1:
        ypmd = 888 ; 
	ypmd = pmd_half(readpt,  polystring, cpgstring, htab) ;
	break;

      case 10: 
        ypmd = 777 ; 
        if (iswitch == NO) {
         ypmd = pmd_nick(readpt, histinfo, bighistlist, polystring, cpgstring, htable) ;
        }
        if (iswitch == YES) {
         ypmd = pmd_nick(readpt, histinfou, bighistlistu, polystring, cpgstring, htableu) ;
        }

//    if (nxread <100) printf("zzpmd2 %s %d %9.3f %d\n", readpt -> cigar, hinfo[rgcat] -> isfix, ypmd, readpt -> rgcat) ;

        if (readpt -> pos ==  posverbose)  { 
          verbose = YES ; 
          printf("pmd_nick verbose set iswitch: %d\n", iswitch) ; 
          if (iswitch == NO) {
           qpmd = pmd_nick(readpt, histinfo, bighistlist, polystring, cpgstring, htable) ;
          } 
          if (iswitch == YES) {
           qpmd = pmd_nick(readpt, histinfo, bighistlistu, polystring, cpgstring, htableu) ;
          } 
          readpt -> pmdscore  = qpmd ;
          printread(readpt) ;
          verbose = NO ;
        }

        
        break ; 

      case 20: 
        if ((ultima == NO) && (readpt -> isdel)) {
         ypmd = -777 ; 
         break ;

        } 
        ypmd = 777 ; 
        flnum(readpt, regstring, reglen, polystring, polylen, &xf, &xl) ; 
        zsc = zscore[readpt -> rgcat][readpt -> strand] ; 
        drfscore = 0 ; 
        if (readpt -> pos ==  posverbose) verbose = YES ;
        if (xf>=0) drfscore += zsc[0][xf] ;
        if (xl>=0) drfscore += zsc[1][xl] ;
        if (iswitch == NO) {
         ypmd = pmd_nick25(readpt, histinfo, bighistlist, polystring, cpgstring, htable) ;
         if (readpt -> mapq > 20)  { 
          a = -1 ; 
          if (ypmd<0) a = 0 ;
          if (ypmd>2) a = 1 ; 
          b = readpt -> strand ;
          if ((a>=0) && (xf>=0)) ++prevcount[2*b+a][xf] ;
          if ((a>=0) && (xl>=0)) ++postcount[2*b+a][xl] ;
         }  


        
         if (fancydamage==NO) drfscore = 0 ; // defensive programming
         if (verbose) { 
           printf("drfscore  %d %d %9.3f %9.3f\n", xf, xl,  zsc[0][xf],   zsc[1][xl]) ;
           printmat2D(zsc, 2, 4) ; 
           printnl() ;
           printread(readpt) ;
           printnl() ;
           verbose = NO ;
           qqpmd = pmd_nick(readpt, histinfo, bighistlist, polystring, cpgstring, htable) ;
           printf(" ypmdscore %9.3f %9.3f %9.3f", ypmd, drfscore, qqpmd) ;
           printnl() ;
           printread(readpt) ;
         }
         ypmd += drfscore ; 
         verbose = NO ; 
        }
        if (iswitch == YES) {
         qqpmd = pmd_nick(readpt, histinfou, bighistlistu, polystring, cpgstring, htableu) ;
         ypmd = pmd_nick25(readpt, histinfou, bighistlistu, polystring, cpgstring, htableu) ;
         ypmd += drfscore ; 
        }

        ++pubpmd ;
        if (pubpmd < -1) {
         qqpmd = pmd_nick(readpt, histinfo, bighistlist, polystring, cpgstring, htable) ;
         printf("zzpmd3: %d %12.3f %12.3f %12.3f\n", readpt -> pos, ypmd, qqpmd, drfscore) ;
         if (ypmd > 140000) {  
          verbose = YES ; 
          printread(readpt) ; 
          ypmd = pmd_nick25(readpt, histinfo, bighistlist, polystring, cpgstring, htable) ;
          verbose = NO ; 
          enuf("checknick25") ;
         }
        }

      break ; 

      case 40: 
        if (readpt -> pos ==  posverbose) verbose = YES ; 
       if (iswitch == YES) {
        ypmd = pmd_nick26(readpt, histinfou, bighistlistu, polystring, cpgstring, htableu, pmdflat) ;
       }
       else {
       ypmd = pmd_nick26(readpt, histinfo, bighistlist, polystring, cpgstring, htable, pmdflat) ;
       }
       if (verbose) printf("nick26 score: %9.3f\n", ypmd) ;
       break ;

      default: 
       fatalx("udgtype not implemented!\n") ;

     }}

     verbose = NO ;

     if (htable == htableu) fatalx("zzquit4\n") ;
     readpt -> pmdscore  = ypmd ;


     if (ret>0) addpmdhist(0, readpt -> pmdscore) ;

     rpt = (READ *) readpt -> parent ;

     if (readpt -> pos == posverbose) { 
      printf("calling writerc\n") ; 
      printread(readpt) ; 
      printf("parent\n") ;
      printread(readpt -> parent) ;
     }

     writerc(rpt -> readbuff, ret, ypmd) ;  
  // original read buffer (no indel processing)



     if (ret<0) continue ; 
     if (ret==1) { 
      ++nrgood ; 
     } 
     verbose =  NO ;

     ++nread ; 

   }
   pclose(samstream) ;


   if (nraw==0) printf("*** no data... database problem? ***\n") ;
   fflush(stdout) ;

   return nn ;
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
int ppp(int rpos, int len)  
{
    int sgn, x, t ;  

    sgn = 1 ; 
    x = rpos + 1  ; 
    t = len - rpos  ; 
    if (t<x) { 
     x = t ; 
     sgn = -1 ; 
    }
    if (x > readedge) return 99 ;  
    return sgn * x ; 

} 

void closesam(char *inbam, char *outbam) 
{

  char ss[MAXSTR], line[HUGELEN+1];
  char *tmpname ; 
  char *reg ; 
  int rnum, t ; 
  long nread ;
  FILE *samstreamx ;
  int ret ;
  


  if (outbam == NULL) return ; 

  if (writeall) { 
   for (rnum = 0; rnum < nreglist ; ++rnum) { 
    if (regprocessed[rnum]) continue ; 
    reg = reglist[rnum] ;
    t = strcmp(reg, "MT") ; 
    if ((t==0) && mtprocessed) continue ;
    nread = 0 ;
    sprintf(ss, "%s view %s %s", samtoolspath, inbam, reg) ; 
    samstreamx = popen(ss, "r") ;  
    while (fgets (line, HUGELEN, samstreamx) != NULL) {
     line[HUGELEN-1] = CNULL ;
     ++gxread ;
     fprintf(samout, "%s", line) ;
     ++nread ;
     ++gxwrite ; 
    }
    pclose(samstreamx) ; 
    printf("chromosome %s copied to output; reads: %ld\n", reg, nread) ;
    fflush(stdout) ;
   }

   if (write_unmapped) { 
    nread = 0 ; 
    sprintf(ss, "%s view %s '*' ", samtoolspath, inbam) ; 
    samstreamx = popen(ss, "r") ;  
    while (fgets (line, HUGELEN, samstreamx) != NULL) {
     line[HUGELEN-1] = CNULL ;
     ++gxread ;
     fprintf(samout, "%s", line) ;
     ++nread ;
     ++gxwrite ; 
    }
    pclose(samstreamx) ; 
    printf("unmapped reads copied to output; reads: %ld\n", nread) ;
    fflush(stdout) ; 
   }

 }  // end writeall

  pclose(samout) ; 

  sprintf(ss, "%s index %s\n", samtoolspath, outbam) ; 
  ret = system(ss) ; 
  printf("return code from samtools index: %d\n", ret) ;
  fflush(stdout) ;
}


void outchdr(char *inbam, char *outbam) 
{
  char ss0[MAXSTR], ss2[MAXSTR] ;
  char *tmpname ; 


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
/**
 fprintf(samout, "@PG DS:%s\n", udgmode) ;
*/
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
/**
 sprintf(ss0,  "@PG DS:%s\n", udgmode" ;
 fprintf(samout, "%s", ss0) ;
*/
 if (deletetemp) ridfile(tmpname) ;
// freestring(&tmpname) ;  

}



void writerc(char *buff, int ret, double pmdscore) 
{
     static long ncall = 0 ; 

     addkhist(ret, 1) ;
// uninitialized pmdscores not output

     if (outbam == NULL) return ; 
     if (buff == NULL) return ;
     ++ncall ;
     if (onlygoodout && (ret < 0)) return ; 
     if ((ret == -7) && (keepdup == NO)) return ;

     if (ncall < -1) {
      printf("zzwt1 %s\n", buff) ;
//    printf("qq1 %d %c\n", strlen(buff), buff[0]) ;
      fflush(stdout) ;
     }

     striprcds(buff) ; 

     if (fabs(pmdscore) < 910) { 
//    fprintf(samout, "%s\tRC:Z:%d\tDS:Z:%.3f\n", buff, ret, pmdscore) ;
      fprintf(samout, "%s\t%s%d\t%s%.3f\n", buff, rctag, ret, dstag, pmdscore) ;
      if (ncall < -1) printf("writerc pmdscore %9.3f\n", pmdscore) ;  
     }
     else { 
      fprintf(samout, "%s\t%s%d\n", buff, rctag, ret) ;
     }
     ++nrecout ; 
     ++gxwrite ;   

}

int checkread(READ *readpt) 
{
// <0 if read rejected
  int t, strand, ipop, ispair ; 
  char c ;


  t = readpt -> flag & 0x4 ; 
  if (t != 0) return -29 ; 
  if (readpt -> rckode == -14)  return readpt -> rckode ;
  if ((processdups == NO) && (readpt -> isdup))  return -7 ;
  if ((ipop = readpt -> ipop) <0) return -109 ;

  if (readpt -> mapq < pthresh -> lomapthresh) return -3 ;
  if (readpt -> mapq > pthresh -> himapthresh) return -3 ;
  if (readpt -> readlen > maxlen)  return -10 ; 
  if (readpt -> readlen <  minlen) return -9 ;

  ispair = pthresh -> ispair ;

  if ((ispair == YES) && (readpt -> ispair == NO)) return -12 ; 

  t = strlen(readpt -> cigar) ;          
  if (t<2) return -1 ;

  if (ultima == NO) {
   c = readpt -> cigar[t-1] ;
   if (c != 'M') return -1 ;
   if (t>4) return -1 ;
  }

  t = indxstring(badrglist, nbadrg, readpt -> rgstring) ; 
  if (t>=0) return -11 ;

  if ((findupper(readpt -> refseq) == NULL) && (mustcover == YES)) {
   return -5 ;
  }

  if (readpt -> rgcat < 0) return -6 ;

/**
  if (pmdthresh == NO)  return 1 ;
  if (readpt -> pmdscore <= pmdlo) return -4 ;
  if (readpt -> pmdscore >  pmdhi) return -4 ;
*/
// note that score = pmdlo fails => score = pmdlo = 0  = undamaged

  return 1 ;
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
   loadkh(khlist, index, x, -155, "excessively long read") ;  ++x ;
   loadkh(khlist, index, x, -133, "No RG group but should be ") ;  ++x ;
   loadkh(khlist, index, x, -122, "Read outside range of reference ") ;  ++x ;
   loadkh(khlist, index, x, -109, "Can't determine population from RG string") ; ++x ; 
   loadkh(khlist, index, x, -166,"read past last position in SNP array") ; ++x ; 
   loadkh(khlist, index, x, -55, "excessively long read") ;  ++x ;
   loadkh(khlist, index, x, -29, "Read aligned but unmap flag set") ;  ++x ;
   loadkh(khlist, index, x, -22, "Read outside range of reference") ;  ++x ;
   loadkh(khlist, index, x, -15, "Weird Cigar\n") ;  ++x ; 
   loadkh(khlist, index, x, -14, "Cigar has unsupported character or I/D at end") ; ++x ; 
   loadkh(khlist, index, x, -12, "Paired read set but not pair") ;  ++x ; 
   loadkh(khlist, index, x, -11, "rgstring in badrglist") ; ++x ; 
   loadkh(khlist, index, x, -10, "Read length too long" ) ; ++x ; 
   loadkh(khlist, index, x, -9,  "Read length too short" ) ; ++x ; 
   loadkh(khlist, index, x, -8,  "RG group points to empty histogram") ; ++x ; 
   loadkh(khlist, index, x, -7,  "Duplicate read and processdups = NO") ; ++x ; 
   loadkh(khlist, index, x, -6,  "RG group not in RG list") ; ++x ; 
   loadkh(khlist, index, x, -5,  "No pulldown SNP covered by read") ; ++x ; 
   loadkh(khlist, index, x, -4,  "PMD score out of range") ; ++x ; 
   loadkh(khlist, index, x, -3,  "MQ lo: out of range") ; ++x ; 
   loadkh(khlist, index, x, -6,  "MQ hi: out of range") ; ++x ; 
   loadkh(khlist, index, x, -1,  "Cigar string => indels") ; ++x ; 
   loadkh(khlist, index, x, -2,  "Bad read length" ) ; ++x ; 
   loadkh(khlist, index, x,  1,  "Read OK" ) ; ++x ; 
   khlen = x ; 
 }
 x = index[kode] ; 
 if (x<0) fatalx("(addkhist) unknown kode\n") ; 
 khlist[x] -> hist += val ;

}

void pxg(SNP *cupt, int *count, int g, int gadapt) 
{
  double wprob[4], ww[3] ; 
  double dipprior[3] , dpost[3], ymax  ; 
  int  dip ; 

  if (verbose == NO) return ;
  if (cupt -> scount == 0) return ;  
  
  vclear(dipprior, 1, 3) ; 
  dipprior[1] = 0.01 ; 
  bal1(dipprior, 3) ;


  copyarr(cupt -> dipscore, ww, 3) ; 
  vlog(dipprior, dipprior, 3) ; 
  vvp(ww, ww, dipprior, 3) ;  
  vmaxmin(ww, 3, &ymax, NULL) ;
  vsp(ww, ww, -ymax, 3) ;  
  vexp(ww, ww, 3) ; 
  bal1(ww, 3) ;  // posterior diploid distribution 

/**
  gadapt = dip = randis(ww, 3) ; 
  if (dip == 1) gadapt = 2 * ranmod(2) ;  
*/
  
  printf("pxg: ") ;
  printf("%20s ", cupt -> ID) ; 
  printf(" %3d %3d ", count[0], count[1]) ;  
  printf(" %d :  ", g) ;  
  printmatx(ww, 1, 3) ;    
  printf(" :  %2d : %2d", cupt -> scount, gadapt) ; 
  if (g!=gadapt) printf (" *** ") ;
  printnl() ; 
  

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
 -66     read past last position in snp array 
 -11     Cigar string => indels 
 -8      read point to empty histogram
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

void setcpg(char *cpgstring, char *regstring, int reglen) 
{

 int pos ; 

 for (pos=1; pos<=reglen; ++pos) { 
   cpgstring[pos-1] = qcpg1(pos, regstring, reglen) ; 
 }

}

int rgnum(long *dd, int n) 
{
  if (n==20) return 0 ;
  return (int) dd[n-1] ;

} 

void  printrgc(char **rgclist, int *rgcats, long *rgcount, int numrg) 
{

  int k ;
 
  if (printrgcount == NO) return ;
  printf("RG group    rgcat   rgcount\n") ;
  for (k=0; k<numrg; ++k)  { 
   printf("%10s ", rgclist[k]) ; 
   printf("%5d ", rgcats[k]) ; 
   printf("%10ld ", rgcount[k]) ; 
   printnl() ; 
  }

} 
void printmem(char *tag) 
{

  double ymem ; 

  if (printmemory == NO) return ;
  ymem = calcmem(1)/1.0e6 ; 

  printf("memory: %s %9.3f\n", tag, ymem) ; 
  fflush(stdout) ;

}
void sqz(char *buff, char *spp)  
{

  char *sx ;
  char *sss ;
  
  if (spp == NULL) return ;  
  sx = spp + 1 ; 
  for (;;) { 
   if (*sx == CTAB) break;  
   if (*sx == CNULL) break;  
   ++sx ;
  }
  if (*sx == CNULL) { 
    *spp = CNULL ; 
    return ;
  }
  sss = strdup(sx) ;
  strcpy(spp, sss) ; 
  freestring(&sss) ;
  return ;
}

int writeunmapped(char *inbam, FILE *samout)  
{
  char ss[MAXSTR], line[HUGELEN+1];
  long nread, nwrite ;
  FILE *samstreamx ;
  char *xpt[MAXFF] ; 
  int pos, nsplit ;
  
  if (write_unmapped == NO) return 0 ;

    sprintf(ss, "%s view  %s '*' \n", samtoolspath, inbam ) ; 
    samstreamx = popen(ss, "r") ;  

    nread = nwrite = 0 ; 

    while (fgets (line, HUGELEN, samstreamx) != NULL) {
     ++nread ; 
     line[HUGELEN] = CNULL ;
      nsplit = splitup(line, xpt, MAXFF) ; 
      if (nsplit<0) fatalx("(writeunmapped) bad line: %s\n", line) ;
      pos = atoi(xpt[3]) ;
      freeup(xpt, nsplit) ;
      if (pos>0) continue ; 
      fprintf(samout, "%s", line) ;
      ++nwrite ; 
    }
    pclose(samstreamx) ; 
    printf("unmapped: read: %ld written: %ld\n", nread, nwrite) ;
    return nwrite ; 
}

int getfareglist(char **fareglist, char *fname) 
{
  char ss[MAXSTR+1] ; 
  int n  ; 

  sprintf(ss, "%s.fai", fname) ;
 
  n = loadlist(fareglist, ss) ;
/**
  printf("faregs:\n") ;
  printstrings(fareglist, n) ;
*/

  return n ;

}
void striprcds(char *buff) 
{

  char *spt[MAXFF] ; 
  int nsplit ;  
  char *sx1, *sx2, *sp1, *sp2 ;
  char *sx, *sbase ; 
  int k ; 
  char ss[10] ;

  sprintf(ss, " %s", rctag) ;  sx1 = strdup(ss) ;
  sprintf(ss, " %s", dstag) ;  sx2 = strdup(ss) ;

//sx1 = strdup(" RC:Z:") ; 
//sx2 = strdup(" DS:Z:") ; 

  sx1[0] = sx2[0] = CTAB ;

  sx = buff ; 
  for (k=1; k<=10; ++k) { 
    sx = strchr(sx, CTAB) ; 
    ++sx ;
  }
  sbase = sx ; 


  sp1 = strstr(sbase, sx1) ; 
  sqz(sbase, sp1) ; 
  sp2 = strstr(sbase, sx2) ; 
  sqz(sbase, sp2) ; 

  free(sx1) ;
  free(sx2) ;

  return ;
}

int loadztable(double ***ztable, char *iname) 
{
  FILE *fff ; 

  char line[MAXSSS+1] ;
  int nsplit, mode, t, rcat, strand, nset=0, maxrcat = 0 ;
  int j, k, a ;
  char *spt[MAXFF], *sx ; 
  double ww[4], *zt ; 
  int nline = 0 ;
  

  openit(iname, &fff, "r") ;

  while (fgets(line, MAXSSS, fff) != NULL)  {
   nsplit = splitup(line, spt, MAXFF) ; 
   if (nsplit <=  0) continue ;
   ++nline ; 
   sx = spt[0] ; 
   mode = -1 ;  
   t = strcmp(sx, "##prevbase") ; if (t==0) mode = 0 ; 
   t = strcmp(sx, "##postbase") ; if (t==0) mode = 1 ; 
   t = strcmp(sx, "##midbase") ; if (t==0)  mode = 2 ; 
   if (nline < -1) { 
    printf("%s", line) ; 
    printf("zzl %d %s\n", mode, sx) ;
   } 
   if (mode<0) {
    freeup(spt, nsplit) ;
    continue ;
   }
   sx = spt[6] ; 
   rcat = atoi(sx) ; 
   maxrcat = MAX(maxrcat, rcat) ;
   sx = spt[5] ; 
   strand = atoi(sx) ; 
   for (j=0; j<4; ++j) { 
    ww[j] = atof(spt[j+1]) ; 
   }
   copyarr(ww, ztable[rcat][strand] + 4*mode, 4) ;
   ++nset ;
  }
  fclose(fff) ; 
  for (j=0; j<= maxrcat; ++j) {  
   for (k=0; k<2; ++k) { 
    zt = ztable[j][k] ; 
    
    bal1(zt, 4) ;
    bal1(zt+4, 4) ;
    bal1(zt+8, 4) ;
    printf("ztable: %d %d\n", j, k) ;
    printmat(zt, 3, 4) ; 
   }
  }
  fflush(stdout) ; 
//fatalx("OK!!\n") ;
  return nset ; 
}
double mkdist2D(double **a, int **b, int nrows, int ncols) 
{
  int k ;
  double ychi ; 
  double *ww, *wx ; 

  ZALLOC(ww, nrows*ncols, double) ;
  wx = ww ; 
  for (k=0; k<nrows; ++k) { 
   floatit(wx, b[k], ncols) ;
   wx += ncols ;
  } 
  floatit2D(a, b, nrows, ncols) ; 
  ychi = conchi(ww, nrows, ncols) ;  
  for (k=0; k<nrows; ++k) { 
   vsp(a[k], a[k], 1.0e-12, ncols) ;
   bal1(a[k], ncols) ;
  }
  free(ww) ;

  return ychi ;

}

#include "zal.c" 
