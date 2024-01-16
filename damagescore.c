#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>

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


#define WVERSION   "520" 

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

int *threshlo, *threshhi, *quallo ;
char *iubpops = NULL ;
int numiub = 0 ;
int qmmode = 0 ;  // 1 => UDG treated, 2 => UDG untreated
int printcount = NO ;
int usechimp = NO ;
int rgsplit = NO ;
int posverbose = -999999 ;
int scoremt  = YES ;
int ultima  = NO ;
int bqclip = 999 ;  

char *iubfile = "/home/np29/tables/hetfap.dblist" ;
char *samxtra = NULL ;
char *dbfile = NULL ;
//char *readbam = "/home/np29/bin/readbam" ;  
char *readbam = NULL ; 
char *defstring = "default" ; // for threshtable 
char *bamname = NULL, *sampname = NULL ;
char *readdepthname = NULL ;
int  singlebam = YES ;
//int maxread = 1000*1000*1000 ; // debug
int maxread = -1 ;
char xregname[10], yregname[10], mtregname[10] ;
char **reglist ; 
int nreglist = 0, *regprocessed ; 
int maxreglist = 10000 ;  
int printrd = NO ;

char *parname = NULL ;
char *outparname = NULL ;
char *outthreshtable = NULL ;
char *oldlogfilename = NULL ; 


int rgonly = NO ; // yes prints rg group and quits
int keepdup = NO ; //checkread

int pmdoff = 0 ;
double pontus_p = 0.3 ; 
double pontus_c = 0.01 ; 
double pontus_pi = 0.001 ; 

double pmdlo = -999 ;
double pmdhi = 999 ;

int minlen = MINL ; 
int maxlen = MAXL ; 

char *tempfilename = NULL ;
int deletetemp = YES ; 

char *udgmode = "nick22" ;
int udgtype = -1 ;

char *trashdir = "/var/tmp" ;
extern int verbose  ;
int qtmode = NO ;

int striprc = NO ; // strip RC and DS codes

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
char *chimpstring  = NULL; 
int  chimplen ;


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
char *chimpref[1] ;  // chimp seq name

char *polyref[1] ;  // poly seq name
char *polystring  = NULL; 
char *cpgstring  = NULL; 
int  polylen ;
int polymask = YES ;  
int killcpg = NO ;
int cpgonly = NO ;

READ  **readlist, *readpt, *readptx, *rpt ; 
THRESH *popthresh, *pthresh ;
char *threshtable = NULL ;


  double pmdquant = 0.1 ;  
  int **pmdhist ; 
  double pmdqlo, pmdqhi ; 
  int npmdhist ;

char *samtoolspath="/home/np29/o2bin/samtools" ; 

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
int  readthresh(char *threshtable, int npops) ;
void  cleanthresh(THRESH *pthresh)  ;
int getgt(int *aa) ;
int okdepth(int depth, THRESH *pthresh)  ;
double newpmd(READ *readpt, int *validpos)  ;
int stripindivs(Indiv **indivmarkers, int numindivs) ;

void randomname(char **name) ; 
char *prntfile(char *iname, char *tagstring)  ;
int gtfile(char *bigname, char *outname, char *tagstring)  ;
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
int getreglist(char **reglist, int maxreg, char *bamname)  ;
void  printrgc(char **rgclist, int *rgcats, long *rgcount, int numrg) ; 
void striprcds(char *buff) ;
 
FILE *samstream, *samout ;


int main(int argc, char **argv)
{

  int i, j, k, d, n, kk, g, s, t, tt, ccheck, x ; 
  int pos, isnp, jsnp, gval ;
  SNP *cupt ;
  Indiv *indx ;
  char *chimpname = "Chimp" ;
  char *polyname = "polymask" ;

  int numvind, nignore, numrisks = 1 ;
  int chrom, lastchrom = -1 ;  
  int firstsnp, rlen, mlen  ;
  int lastsnp, lensnp ; 
  int ***countarr, depth ;
  char ss[MAXSTR] ;
  int numreads = 1 ;
  int *dsum, *dnum, *dcover ;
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

  cputime(0) ;
  calcmem(0) ;

  ofile = stdout; 
  readcommands(argc, argv) ;
   if (parname == NULL) { 
    printf("version: %s\n", WVERSION) ; 
    return 0 ;
   }

   printf("executable: %s\n", argv[0]) ; 
   printf("version: %s\n", WVERSION) ; 
   printnl() ;

   histfilename = adapthist ;
   if (histfilename == NULL) fatalx("no histfile!\n") ;

   setrcstrip(striprc) ;
   udgtype = setudgtype(udgmode) ;
   udgtype = 10 ;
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


  if (reffasta != NULL) printf("reference fasta: %s\n", reffasta) ;

  if (numchrom<0) numchrom = 22 ;  
  if (numchrom != 22)  printf("numchrom: %d\n", numchrom) ;
  sprintf(xregname, "%d", numchrom+1) ;  
  sprintf(yregname, "%d", numchrom+2) ;  
  sprintf(mtregname, "%d", 90) ;  

  prntfile(parname, "paramfile") ;
//   prntfile(threshtable, "threshtable") ;  // not in pullad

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

   if (bamname == NULL) fatalx("no bamname!\n") ;
   t = openit_trap(bamname, &fjunk, "r") ; 
   if (t==NO) fatalx("failed to open %s\n", bamname) ;
   fclose(fjunk) ;

   ZALLOC(reglist, maxreglist, char *) ;   
   nreglist = getreglist(reglist, maxreglist, bamname) ;
   printf("reglist:\n") ; printstringsw(reglist, nreglist, 12, 5) ;
   ZALLOC(regprocessed, nreglist, int) ;
   

  if (rgsplit) {  
   rgcatsname = mytemp("rggroups") ; 
   makergcats(rgcatsname, bamname) ;
  }


  numrgcats = 1 ;  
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

    numrgcats = getadaptinfo(&histinfo, adapthist, 0) ; // sets htable
    printf("numrgcats: %d\n", numrgcats) ; 
      

    if (ultima) { 
     mkfname2(histf2, histfilename) ;
     getadaptinfo(&histinfou, histf2, 1) ;          
   }


   fflush(stdout) ;


   printf("maxmq: %d ", maxmq) ;
   printf("maxbq: %d ", maxbq) ;
   printnl() ;

   ivzero(cest, 4) ;  

  nsamps = 1 ;
  ZALLOC(samplist, nsamps, char *) ;
  if (sampname == NULL) fatalx("no sampname!\n") ;
  samplist[0] = strdup(sampname) ;

  poplist = samplist ;
  if ((singlebam) && (nsamps != 1)) fatalx("singlebam set but nsamps !=  1\n") ;
  if ((singlebam) && (sampname == NULL)) fatalx("singlebam set but no sampname\n") ; 
  
  
  
  printf("samplist:\n") ;
  printstrings(samplist, nsamps) ;
  
  fflush(stdout) ;

   getfalist(&refname, 1, iubfile, ref) ;  // ref[0] is now reference fasta ;  
   printf("reference: %s\n", ref[0]) ; 
   if (reffasta == NULL) reffasta = strdup(ref[0]) ; 
   if (usechimp) {
    getfalist(&chimpname, 1, iubfile, chimpref) ;  
    printf("chimpseq: %s\n", chimpref[0]) ; 
   }
   if (polymask) {
    getfalist(&polyname, 1, iubfile, polyref) ;  
    printf("polymask: %s\n", polyref[0]) ; 
   }
  
  ZALLOC(khlist, 1000, KINFO *) ; 
  for (i=0; i<1000; ++i) { 
   ZALLOC(khlist[i], 1, KINFO) ; 
   clearkh(khlist[i]) ;
  }

   npops = 1 ;
   ZALLOC(poplist, npops, char *) ;
   ZALLOC(rawpoplist, npops, char *) ;
   ZALLOC(fullpoplist, MAXPOPS, char *) ;

   if (sampname == NULL) {
    fatalx("no sampname!\n") ;
    npops = loadlist(rawpoplist, poplistname) ;
   }
   else {
    fullpoplist[0] = poplist[0] = rawpoplist[0] = strdup(sampname) ; 
   }

   ZALLOC(dsum, nsamps, int) ;
   ZALLOC(dnum, nsamps, int) ;
   ZALLOC(dcover, nsamps, int) ;

// must fix indivmarkers for missings.
  ZALLOC(popthresh, npops, THRESH) ;

 ret =  readthresh(threshtable, npops) ;
 for (k=0; k<npops; ++k) {
    if (ret == 0) break ; 
    pthresh = &popthresh[k] ;
     printf("poplist: %2d %15s %3d %3d   %3d %3d",
        k, poplist[k], pthresh -> lomapthresh, pthresh -> himapthresh,
        pthresh -> quallo,  pthresh -> qualhi) ;
        printf("  %3d %3d", pthresh -> lobasedepth,  pthresh -> hibasedepth) ;
        printf("  %3d %3d", pthresh -> skiplength,  pthresh -> ispair) ;
        printnl() ;
  }

 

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


   nclist = maxchrom - minchrom + 3 ; 
   ZALLOC(clist, nclist, int) ; 
   x = 0 ; 
   for (chrom=minchrom; chrom <= maxchrom; ++chrom) { 
    clist[x] = chrom ; 
    ++x ; 
   } 

   nclist = x ; 
   if (scoremt) { 
    clist[nclist] = 90 ; 
    ++nclist ;
   }

  for (x = 0 ; x < nclist; ++x) { 
   chrom = clist[x] ; 

    sprintf(ss, "%d", chrom) ;
    loadreg(ss) ;

    printf("calling sam\n") ; fflush(stdout) ; 
    retkode = callsam() ; 
    if (retkode < 0) {
      printf("*** warning chromosome %s not in bam!\n", chrom) ;
      continue ;
    } 
    printf("called sam\n") ; fflush(stdout) ; 
    n = countsam(1, reglen) ; 
    printf("reg: %s  reads: %d\n", regname, n) ; fflush(stdout) ;

    printf("chrom %d processed\n", chrom) ;
    regprocessed[retkode] = 1 ;  
    fflush(stdout) ;

  }

 closesam(bamname, outbam) ;

 printf("outbam written; badcigar: %ld:\n", badcigar) ;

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
  int n ;

  while ((i = getopt (argc, argv, "d:r:p:u:cvVs")) != -1) {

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
	break;


      case '?':
	printf ("Usage: bad params.... \n") ;
	fatalx("bad params\n") ;
      }
  }

  if (oldlogfilename != NULL) return ; 
         
   if (parname == NULL) { 
    printf("no parameters!\n") ;
    return ;
   }
   printf("parameter file: %s\n", parname) ;
   ph = openpars(parname) ;
   dostrsub(ph) ;

   getstring(ph, "bamname:", &bamname) ;  
   getstring(ph, "cramname:", &bamname) ;  
   getstring(ph, "outbam:", &outbam) ;  
   getstring(ph, "outcram:", &outbam) ;  
   getstring(ph, "sampname:", &sampname) ;  
   getstring(ph, "refname:", &refname) ;  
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
   getint(ph, "basewindow:", &basewindow) ;
   getint(ph, "deletetemp:", &deletetemp) ;
   getstring(ph, "tempfilename:", &tempfilename) ;
   getint(ph, "striprc:", &striprc) ;

// getdbl(ph, "pmdlo:", &pmdlo) ;
// getdbl(ph, "pmdhi:", &pmdhi) ;

   getstring(ph, "histfilename:", &adapthist) ;
   getstring(ph, "fadatabase:", &iubfile) ;
   getstring(ph, "readbam:", &readbam) ;
   getstring(ph, "badrgname:", &badrgname) ;
   if (threshtable == NULL) getstring(ph, "threshtable:", &threshtable) ;
   getstring(ph, "defstring:", &defstring) ;
   getstring(ph, "readdepthname:", &readdepthname) ;
   getstring(ph, "ref:", &reffasta) ;  
   getint(ph, "usechimp:", &usechimp) ;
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
   getint(ph, "rgsplit:", &rgsplit) ;
   getint(ph, "writeall:", &writeall) ;

   getint(ph, "minlen:", &minlen) ;
   getint(ph, "maxlen:", &maxlen) ;
   getint(ph, "minlength:", &minlen) ;
   getint(ph, "maxlength:", &maxlen) ;
   getint(ph, "ultima:", &ultima) ;
   getint(ph, "indelaware:", &ultima) ;

   writepars(ph) ;
   closepars(ph) ;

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
   freestring(&chimpstring) ; 
 
   regname = strdup(rreg) ;
   faname = ref[0] ;

   readfa1(faname, &regstring, &reglen) ;
   printf("+++ reg %s loaded;  length %d\n", rreg, reglen) ;
   if (reglen <= 0) fatalx(" %s fails to load\n", rreg) ;
   

   if (usechimp) {
    faname = chimpref[0] ;
    readfa1(faname, &chimpstring, &chimplen) ;
    printf("+++ chimp %s loaded;  length %d\n", rreg, chimplen) ;
    if (chimplen <= 0) fatalx(" %s fails to load\n", rreg) ;
   }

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
  static long nxread = 0, nrgood = 0  ; 
  double ypmd, qpmd ; 
  int rgcat, skippmd ; 
  int zret ;
  int iswitch = NO ;
  int isdel ;


   if (lastpos < firstpos) return nn ; 

    
    for (;;) {

     if (htable == htableu) fatalx("zzquit1\n") ;
     readpt = readlist[0] ;  
     readptx = readlist[1] ; 
     readpt -> parent =  readpt ;     // dangerous bend parent is (void) * ;

     if ((maxread >0) && (nn >= maxread)) break ;
      else ret = getreadfnorg(readpt, samstream) ;
      ++nxread ; 
      verbose = NO ;
      ++nn ;

     if (ret == -99) break ;
     if (ret == -98) break ;


//   if (nxread > maxread) enuf("%ld reads processed!\n",  nxread) ;
     if (printrd) printread(readpt) ;

     t = MIN(toplength, readpt -> readlen) ; 
     ++ lengthhist[t] ;

     isdel = isindel(readpt -> cigar) ;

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
       readpt = readptx ;
       readpt -> isfix = YES ;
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

     if (readpt -> pos < firstpos) continue ;

     rgcat = readpt -> rgcat = 0 ;
     if (hasrggroup) rgcat = readpt -> rgcat = getrgcat(rgcats, rgclist, numrg, readpt -> rgstring) ;

     ret = checkread(readpt) ;
         
     if (htable == htableu) fatalx("zzquit3\n") ;
     pos = readpt -> pos ;
     if (pos == posverbose) printf("pos: %d  checkread: %d\n", posverbose, ret) ;  
     if (pos > lastpos) break ;

     if (flipstrand) readpt -> strand = 1 - readpt -> strand ;

     if (ret == -133) { 
      ++rgmiss ;
     }

     skippmd = NO ;
     if (ret == -8) skippmd = YES ;
     if (ret == -14) skippmd = YES ; // no damagescore for indels
     if (ret == -3) skippmd = YES ; // mq out of range 

      
     ypmd = readpt -> pmdscore ; 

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
#
//    if (nxread <100) printf("zzpmd2 %s %d %9.3f %d\n", readpt -> cigar, hinfo[rgcat] -> isfix, ypmd, readpt -> rgcat) ;

        if (readpt -> pos ==  posverbose)  { 
          verbose = YES ; 
          qpmd = pmd_nick(readpt, histinfo, bighistlist, polystring, cpgstring, htab) ;
          readpt -> pmdscore  = qpmd ;
          printread(readpt) ;
          verbose = NO ;
        }

        
        break ; 

      default: 
       fatalx("udgtype not implemented!\n") ;

     }}

     verbose = NO ;

     if (htable == htableu) fatalx("zzquit4\n") ;
     readpt -> pmdscore  = ypmd ;


     if (ret>0) addpmdhist(0, readpt -> pmdscore) ;

     rpt = (READ *) readpt -> parent ;
     writerc(rpt -> readbuff, ret, ypmd) ;  // original read buffer (no indel processing)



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

int  readthresh(char *threshtable, int npops) 
{
  FILE *fff ;
  char line[MAXSSS+1], c, qline[MAXSSS+1] ;
  char *spt[MAXFF], *sx, *qpt[MAXFF]  ;
  char **pp ;
  int nsplit,  t, k, isqline  ;

 if (threshtable == NULL) return 0 ; 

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
  return 1 ;
}
void  cleanthresh(THRESH *pthresh) 
{
  FILE *fff ;
  char line[MAXSSS+1], c ;
  char *spt[MAXFF], *sx  ;
  char **pp ;
  int nsplit,  t, k  ;

/**
   pthresh -> lomapthresh =  0 ; 
   pthresh -> himapthresh =  99 ; 
   pthresh -> quallo =  0 ; 
   pthresh -> qualhi = 999 ; 
   pthresh -> lobasedepth =  0 ; 
   pthresh -> hibasedepth = 999 ; 
   pthresh -> skiplength =  0 ; 
   pthresh -> ispair =  0 ; 
   pthresh -> setthresh = NO ;
   pthresh -> pmdlo  = -1000 ;
   pthresh -> pmdhi  = 1000 ;
*/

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
  static int ncall ;

  ++ncall ;
  pid = getpid() ; 
  sprintf(name, "/tmp/rrr:%d:%d", pid, ncall) ;

  *ans = strdup(name) ; 

}

void clearhist(HIST *hpt) 
{
/**
typedef struct  {
 int mq ; 
 int bq ; 
 int strand ;
 int  pp ;   // - is 5' end  
 long hist[16] ; 
 long hsum ; 
} HIST ;
*/
 hpt -> mq = hpt -> bq = hpt -> strand = -1 ; 
 hpt -> pp = -9999 ;   
 ivzero(hpt -> hist, 16) ; 
 hpt -> hsum = 0 ;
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

int iclip(int x, int lo, int hi) 
{

 if (x < lo)
    return lo;
  if (x > hi)
    return hi;
  return x;

}

void closesam(char *inbam, char *outbam) 
{

  char ss[MAXSTR];
  char *tmpname ; 
  char *reg ; 
  int rnum ; 


  if (outbam == NULL) return ; 
  tmpname = mytemp("tmpbam") ; 

  if (writeall) { 
   for (rnum = 0; rnum < nreglist ; ++rnum) { 
    if (regprocessed[rnum] == 1) continue ; 
    reg = reglist[rnum] ;
    sprintf(ss, "%s view %s %s > %s", samtoolspath, inbam, reg, tmpname) ; 
    system(ss) ; 
    copyfs(tmpname, samout) ; 
    printf("chromosome %s copied to output\n", reg) ;
   }
  }

  pclose(samout) ;
  printf("outbam: %ld records written\n", nrecout) ;

  sprintf(ss, "%s index %s\n", samtoolspath, outbam) ; 
  system(ss) ; 

  ridfile(tmpname) ;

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



void writerc(char *buff, int ret, double pmdscore) 
{
/** 
 -197   rgstring unknown   
 -155   excessively long read   
 -133    No RG group but should be 
 -122    read position < 0 
 -109    Can't determine population from RG string
 -77     qmmode check fails 
 -66     read past last position in snp array 
 -23     no slice for RG group
 -11     RG in badrglist 
 -10     paired read set but not pair 
 -7      Dup read
 -6      rgcat < 0 
 -5      No pulldown SNP covered by read
 -4      pmdscore out of range
 -3      MQ out of range
 -2      bad read length 
  1      Read OK 
*/
     static long ncall = 0 ; 

     addkhist(ret, 1) ;
// uninitialized pmdscores not output

     if (outbam == NULL) return ; 
     ++ncall ;
     if (onlygoodout && (ret < 0)) return ; 

     if (ncall < -1) {
      printf("zzwt1 %s\n", buff) ;
//    printf("qq1 %d %c\n", strlen(buff), buff[0]) ;
      fflush(stdout) ;
     }

     striprcds(buff) ; 

     if (ncall < -1) {
      printf("zzwt2 %s\n", buff) ;
      fflush(stdout) ;
     }

     if (fabs(pmdscore) < 900) { 
      fprintf(samout, "%s\tRC:Z:%d\tDS:Z:%.3f\n", buff, ret, pmdscore) ;
     }
     else { 
      fprintf(samout, "%s\tRC:Z:%d\n", buff, ret) ;
     }
     ++nrecout ; 
}

int checkread(READ *readpt) 
{
// <0 if read rejected
  int t, strand, ipop, ispair ; 
  char c ;


  if (readpt -> rckode == -14)  return readpt -> rckode ;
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

  if (readpt -> rgcat < 0) return -8 ;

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
   loadkh(khlist, index, x, -109, "Can't determine population from RG string") ; ++x ; 
   udgtype = 10 ;
   loadkh(khlist, index, x, -77, "qm mode check fails") ;  ++x ; 
   loadkh(khlist, index, x, -166,"read past last position in SNP array") ; ++x ; 
   loadkh(khlist, index, x, -15, "Weird Cigar\n") ;  ++x ; 
   loadkh(khlist, index, x, -14, "Cigar has unsupported character or I/D at end") ; ++x ; 
   loadkh(khlist, index, x, -12, "Paired read set but not pair") ;  ++x ; 
   loadkh(khlist, index, x, -11, "rgstring in badrglist") ; ++x ; 
   loadkh(khlist, index, x, -10, "Read length too long" ) ; ++x ; 
   loadkh(khlist, index, x, -9,  "Read length too short" ) ; ++x ; 
   loadkh(khlist, index, x, -8,  "RG group not in RG list") ; ++x ; 
   loadkh(khlist, index, x, -7,  "Duplicate read") ; ++x ; 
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

  
void long2hists(HISTS *hpt, long *a, int ncols) 
{
  double ww[6] ;  
  int kcat ; 
  double y1, y2, z1, z2 ;
  int r , c, t, k ; 
  long *aa ; 
  static double ap, bp ;   

  static int ncall = 0 ; 

  ++ncall ;
  if (ncall==1) { 
   bpars(&ap, &bp, 0.01, 0.01*0.01) ; 
   printf("beta prior for deamination prob: %9.3f %9.3f\n", ap, bp) ;
  }

  hpt -> mq = a[0] ; 
  hpt -> bq = a[1] ; 
  hpt -> strand = a[2] ; 

  t = hpt -> pp = a[3] ; 

  if ((t>readedge) && (t != 99)) { 
   printf("bug: %d\n", ncols) ;  
   printlmat(a, 1, ncols) ;
   fatalx("long2hist bug\n") ;  
  }


  aa = a + 4 ;
  for (k=0; k<16; ++k) { 
   hpt -> hist[k] = aa[k] ;
  }

  kcat = 0 ;  // C T    
  r = 1 ; c = 3 ; 
  y1 = hpt -> hist[4*r+c] + ap ; 
  y2 = hpt -> hist[4*r+r] + bp ;
  z1 = y1/(y1+y2) ;

  kcat = 1 ;  // G A    
  r = 2 ; c = 0 ; 
  y1 = hpt -> hist[4*r+c] + ap ; 
  y2 = hpt -> hist[4*r+r] + bp ;
  z2  = y1/(y1+y2) ;

  if (MIN(z1, z2) < 1.0e-8) fatalx("bad deamin\n") ;  
}

void hists2long(HISTS *hpt, long *a) 
{
  double ww[6] ; 
  a[0] = hpt -> mq  ;
  a[1] = hpt -> bq  ;
  a[2] = hpt -> strand  ;
  a[3] = hpt -> pp  ;


}
int getreglist(char **reglist, int maxreg, char *bamname) 
{
  char ss[MAXSTR] ; 
  char *outfile ; 
  int nregs, t ;

  sprintf(ss , "%s idxstats %s", samtoolspath, bamname) ; 
  printf("## %s\n", ss) ; 
  outfile = runcmd(ss) ;  
  nregs = numlines(outfile) ; 
  if (nregs > maxreg) fatalx ("(getreglist) too many chromosomes %d\n", nregs) ;
  nregs = getlist(outfile, reglist) ; 
  t = strcmp("*", reglist[nregs-1]) ; 
  if (t==0) --nregs ; 
  ridfile(outfile) ;

  return nregs ; 
  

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
void striprcds(char *buff) 
{

  char *spt[MAXFF] ; 
  int nsplit ;  
  char *sx1, *sx2, *sp1, *sp2 ;
  char *sx, *sbase ; 
  int k ; 

  sx1 = strdup(" RC:Z:") ; 
  sx2 = strdup(" DS:Z:") ; 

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








