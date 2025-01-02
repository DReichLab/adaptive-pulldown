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

#include "admutils.h"
#include "mcio.h"  
#include "popsubs.h"  

int packmode = NO ; 

#define WVERSION   "1220"   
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
// maxfullpops  1000 
// very long reads trapped 
// -r  flag (-d flag) added :: replay mode from logfile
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
// majmode for chrom Y and male X
// forwards_only
// check on rgcats added
// cpgmiss output 
// pullcat added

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
int mqclip = 999 ;  
int forwards_only = NO ; 

char *dstag = "ds:f:" ; 
char *rctag = "rc:i:" ; 
int oldtags = NO ;

int *threshlo, *threshhi, *quallo ;
char *iubpops = NULL ;
int numiub = 0 ;
int majmode = NO, majx ;
char gender = 'U' ;
int jmode = NO ;
int printcount = NO ;
int printz = 0 ; 
int printmemory = NO ;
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
int pullcat = -1 ; 

char *deaminhistname = NULL ;
FILE *deaminfile = NULL;  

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
char *oldlogfilename = NULL ; 

char *samtoolspath="/home/np29/o2bin/samtools" ; 

char *adapthist = NULL ;
char *rggroupname = NULL ; 
int  adaptmode = NO ;
double maxeeprob = .001 ; 
int necat = 6 ;
int numsnpvalids ; 
int ismale = NO  ; 

long gxread = 0 ; 
long cpgmiss = 0 ;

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

int badg = 0, goodg = 0 ; 
long nrecout = 0 ; 

char *fasta ;

char *histfilename = NULL ;
char histf2[MAXSTR] ;
char *ref[1] ;  // ref seq name

READ  **readlist, *readpt, *readptx, *rpt ; 

THRESH *pthresh, ptx ;
char *threshtable = NULL ;
int lomap = 10, loqual = 20, ispair = NO  ;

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

int setrgcat(int *rgcat, char **rglist, int numrg, char *rggroupname) ;
int getrgcat(int *rgcatlist, char **rglist, int numrg, char *rggroup)  ;
void zalh(int hd1, int hd2, int hd3, int hd4, int ncats)  ;
void zalhu(int hd1, int hd2, int hd3, int hd4, int ncats)  ;
int readhist(int maxmq, int maxbq, int nump, char *histname, HISTINFO **hinfos, int ***** htable, int numrgcats) ;
void clearhists(HISTS *hpt)  ;

void printc(int *perrhist, int *pcovhist, int n) ;
void long2hists(HISTS *hpt, long *a, int ncols)  ; 
void hists2long(HISTS *hpt, long *a)  ; 
int getgadapt(SNP *cupt)  ;
void printhistx(int ultmode) ; 

int addcest(int *cest, READ *readpt)  ;
int calccest(char *str, int *cest) ; 
int  getadaptinfo(HISTINFO ***phist, char *iname, int ultmode)  ;
void alloccadj(int ncat, int nedge)  ;
void loadcadj(double ****adjfac,  char *cadjname)  ;

double ****adjfac = NULL ;
 
FILE *samstream, *samout ;
void clearkh(KINFO *kpt)  ; 
void addkhist(int kode, int val)  ;
void addkbhist(int kode, int val)  ;
void printkinfo(KINFO **kh, int len)  ; 
int callsam()  ;
void checkbam(char *samtoolspath, char *bamname) ;
void printmem(char *str) ;

double maxeprob(HISTS *hpt, int r1, int r2)  ;
double eprob(HISTS *hpt, int r1, int r2)  ;

void printcover(char *tag, int *ccount)  ;
void calccover(SNP **snpmarkers, int numsnps, int panel, int *ccount) ;
void deaminhistz(HISTS **bighist, FILE *fff, int jcat)  ; 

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

  int xnumrgcats ; 
   
  pmdqlo = -5 ; 
  pmdqhi = 5 ; 
  npmdhist = (pmdqhi-pmdqlo) / pmdquant ; 
  ++npmdhist ;  
  pmdhist = initarray_2Dint(npmdhist, npmdhist, 0) ;


  ofile = stdout; 

  printf("executable: %s\n", argv[0]) ; 
  printf("version: %s\n", WVERSION) ; 
  printf("cwd: %s\n", getcwd(ss, MAXSTR)) ;
  printnl() ;

  readcommands(argc, argv) ;

  printf("executable: %s\n", argv[0]) ; 
  printf("version: %s\n", WVERSION) ; 
  printf("cwd: %s\n", getcwd(ss, MAXSTR)) ;
  printnl() ;

  if (histfilename == NULL) fatalx("no histfile!\n") ;

  numrgcats = 1 ;  
  numrgcats = getadaptinfo(&histinfo, histfilename, 0) ;          

  deaminfile = stdout ; 
  if (deaminhistname != NULL) openit(deaminhistname, &deaminfile, "w") ; 

  for (j=0; j<numrgcats; ++j) { 
    bighist = bigh[j] ;
    fprintf(deaminfile, 
     "## deamination probabilities for file %s histogram %d ", histfilename , j) ; 
    deaminhistz(bighist, deaminfile, j) ;
   }


  return 0 ;

}
void readcommands(int argc, char **argv) 

{
  int i,haploid=0;
  phandle *ph ;
  char str[5000]  ;
  char *tempname ;
  int n ;

  while ((i = getopt (argc, argv, "d:h:vV")) != -1) {

    switch (i)
      {

      case 'h':
	histfilename = strdup(optarg) ;
	break;

      case 'd':
	deaminhistname = strdup(optarg) ;
	break;


      case 'v':
	printf("version: %s\n", WVERSION) ; 
	break; 

      case 'V':
	verbose = YES ;
	break; 

      case '?':
	printf ("Usage: bad params.... \n") ;
	fatalx("bad params\n") ;
      }
  }

  if (oldlogfilename != NULL) return ; 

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

int ptoa(int p, int nump)
{
 int x ;
 if (p==99) return 2*nump ;
 if (abs(p)>nump) return -1 ;
 if (p>=0) return p-1 ;
 x = -p ;
 return nump + x -1 ;

}



int ptox(int p) 
{ 
 int t ;  
 int dlen ;

 dlen = 2*readedge + 1 ;
  
 if (p == 99) return dlen ;
 if (p<0) { 
  t = -p ; 
  return dlen - t  ;
 }
 return p  ;  
}

void crackz(long *bb, HISTS *hpt )  
{ 

 long  *bx ;
 int *jx ;  
 int k ;  

 jx = hpt -> hist ;  
 bb[0] = hpt -> mq ; 
 bb[1] = hpt -> bq ; 
 bb[2] = hpt -> strand ; 
 bb[3] = hpt -> pp ; 
 bx = bb + 4 ; 
 bx[0] = jx[5] ;  // CC 
 bx[1] = jx[7] ;  // CT 
 bx[2] = jx[10];  // GG 
 bx[3] = jx[8] ;  // GA 

}

void deaminhistz(HISTS **bighist, FILE *fff, int jcat) 
{

 HISTS *histpt  ; 
 int mapq, baseq,strand, pos, ppos ;   
 int a1, a2, a3, a4 ; 
  int j, jmax, t, dlen ;
  long *bbb, *ttt  ; 
  long **bdata, ***bbdata ; 
  int pp, x ;
  int *x2p ;

  double aa[4], yct, yga, ychi, yrat ; 
  double yca, ycb ; 
  int ds = NO, ph = YES, tt = 1  ; 
  double y1, y2, *ww ; 
  double **deamin, dabase[2] ;
  long bb[8] ; 

 
 dlen = 2*readedge + 1 ; 

 ZALLOC(x2p, dlen+5, int) ;

 ZALLOC(bbdata, 2, long **) ; 
 bbdata[0] = initarray_2Dlong(dlen+5, 4, 0) ;
 bbdata[1] = initarray_2Dlong(dlen+5, 4, 0) ;

 deamin = initarray_2Ddouble(dlen+1, 2, 0) ;

   for (a1=0; a1<hd1; ++a1) { 
    for (a2=0; a2<hd2; ++a2) { 
     for (a3=0; a3<hd3; ++a3) { 
      for (a4=0; a4<hd4; ++a4) { 
       t = htable[a1][a2][a3][a4][jcat] ;  
       if (t<0) continue ; 
       histpt = bighist[t] ; 
       if (histpt -> mq < 0) continue ;
       crackz(bb, histpt) ;
       strand = bb[2] ;  
       pp = bb[3] ;  
       x = ptox(pp) ; 
       x2p[x] = pp ; 
       ttt = bbdata[strand][x] ; 
       lvvp(ttt, ttt, bb+4, 4) ;
   }}}}

 verbose = NO ;
 fprintf(fff, " (neg pos => 3' end) \n") ;
// fprintf(fff, "%8s %3s ", "strand", "pos") ;  
// fprintf(fff, "Naive          Adjusted\n") ;
 fprintf(fff, "strand pos         Naive                Adjusted\n") ;
 fprintf(fff, "               C -> T    G -> A       C -> T   G -> A") ;
 fprintf(fff, "\n") ;
// fprintf(fff, "zz %d\n", dlen) ;
 for (strand=0; strand <=1; ++strand) {
  for (x=1; x<=dlen; ++x) {  
   pp = x2p[x] ; 
   if (verbose) { 
    printf(" %3d %3d : ", strand, pp) ;;
    printlmat(bbdata[strand][x], 1, 4) ;
   } 
   floatitl(aa, bbdata[strand][x], 4)  ; 
   vsp(aa, aa, 1, 4) ; 
   yct = aa[1]/asum(aa, 2) ; 
   yga = aa[3]/asum(aa+2, 2) ; 
   deamin[x][0] = yct ; 
   deamin[x][1] = yga ; 
   if (pp == 99) copyarr(deamin[x], dabase, 2) ;
  }
  for (x=1; x<=dlen; ++x) { 
   pp = x2p[x] ; 
//   if (pp==99) continue ;
   ww = deamin[x] ; 
   fprintf(fff, "%8d %3d ", strand, pp) ;
   printmatwxfile(ww, 1, 2, 2, fff) ; 
   fprintf(fff, "  ") ; 
   vvm(ww, ww, dabase, 2) ; 
   vclip(ww, ww, 0, 999, 2) ;
   printmatwxfile(ww, 1, 2, 2, fff) ; 
   fprintf(fff, "\n") ;
  }
 }

 verbose = NO ;

 free2Dlong(&bbdata[0], dlen+5) ;
 free2Dlong(&bbdata[1], dlen+5) ;
 free(bbdata) ;
 free2D(&deamin, dlen+1) ;
 free(x2p) ;


 return  ;



}
void printmem(char *tag)
{

  double ymem ;

  if (printmemory == NO) return ;
  ymem = calcmem(1)/1.0e6 ;

  printf("memory: %s %9.3f\n", tag, ymem) ;
  fflush(stdout) ;

}

int rgnum(long *dd, int n)
{
  if (n==20) return 0 ;
  return (int) dd[n-1] ;

}




#include "zal.c" 
