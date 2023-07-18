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


#define WVERSION   "501" 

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
// new db format (4 fields) upward compatible
// readedge added
// rgcats added
// polymask added  (shop 1000G polymorphic fa)
// rgsplit added
// killcpg  added  
// cpgonly  added  
// minlen, maxlen added

/** 
 qmmode 0  no check
 qmmode 1  UDG single strand a=1, b=2  look for C -> subs
 ammode 2  No UDG  a=3, b=3 
 qmmode 3  UDG 1/2 double a=1, b=1  C->T at 5' G -> A at 3' 
 qmmode 4  Non UDG double a=3, b=3  C->T at 5' G -> A at 3' 
*/

int ***LC, ***RC ;

#define MAXFL  50   
#define MAXSSS  8192
#define MAXPOPS 5000
#define MAXRG 50000 

#define MAXL 150 
#define MINL 8 

int pulldownmode = NO ; 
int pullmode = NO ;
int printtable = NO ;
char **rglist ; 
int *rgpops, numrg ;
char **iublist = NULL ; 
int flipstrand = NO ;  // debug/test only

int *threshlo, *threshhi, *quallo ;
char *iubpops = NULL ;
int numiub = 0 ;
int majmode = YES ;
int jmode = NO ;
int qmmode = 0 ;  // 1 => UDG treated, 2 => UDG untreated
int printcount = NO ;
int usechimp = NO ;
int rgsplit = NO ;
int valgrind = NO ; 

char *iubfile = "/home/np29/tables/hetfap.dblist" ;
char *dbfile = NULL ;
char *dbbam = NULL ;
//char *readbam = "/home/np29/bin/readbam" ;  
char *readbam = NULL ; 
char *defstring = "default" ; // for threshtable 
char *bamname = NULL, *sampname = NULL ;
char *readdepthname = NULL ;
int  singlebam = YES ;
int maxread = 1000*1000*1000 ; // debug
char xregname[10], yregname[10] ;

char *parname = NULL ;
char *outparname = NULL ;
char *outthreshtable = NULL ;
char *oldlogfilename = NULL ; 


int rgonly = NO ; // yes prints rg group and quits
int keepdup = NO ; //checkread
int usepmdscore = NO ; // on read.  Just effects readbam

double pontus_p = 0.3 ; 
double pontus_c = 0.01 ; 
double pontus_pi = 0.001 ; 

double pmdlo = -999 ;
double pmdhi = 999 ;

int minlen = MINL ; 
int maxlen = MAXL ; 


char *udgmode = NULL ;
int udgtype = -1 ;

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
SNP **snpmarkers = NULL ;
int numsnps, numindivs ; 
int rgmiss = 0 ;

char  *genotypename = NULL ;
char  *snpname = NULL ;

char *indoutfilename = NULL ;
char *snpoutfilename = NULL ;
char  *genooutfilename = NULL ;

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
char *ref[1] ;  // ref seq name
char *chimpref[1] ;  // chimp seq name

char *polyref[1] ;  // poly seq name
char *polystring  = NULL; 
int  polylen ;
int polymask = YES ;  
int killcpg = NO ;
int cpgonly = NO ;

READ  **readlist, *readpt ; 
THRESH *popthresh, *pthresh ;
char *threshtable = NULL ;

  HIST ***bighistlist ;  
  HIST **bighist, *histpt ; 
  int maxbighistlen = 500000, bighistlen ;  
  int hd1 = 101, hd2=101, hd3 =2, hd4 = 50 ;
  int ****htable ; 
  int *ptoa, ppwk[200], numpp, readedge = 10  ; 
  int maxmq=0, maxbq = 0 ;

char *rgcatsname = NULL ;
int numrgcats = 1, numrgc = 0 ;  
char **rgclist ; 
int *rgcats ; 
char *refname = "Href" ;
    

void readcommands(int argc, char **argv) ;
long setgenoblank (SNP **snpmarkers, int numsnps, int numindivs)   ;
int readfa1(char *faname, char **pfasta, int *flen) ;
char *myfai_fetch(faidx_t *fai, char *reg, int  *plen) ;
int  mksamplist(char **samplist, Indiv **indivmarkers, int numindivs) ;
void loadreg(char *reg) ;   
void mkpop (char **rawpops, char **pops, int n) ;
void calccount(int ***countarr, int firstsnp, int lastsnp) ;
void fixreg(int chrom) ;
int  readthresh(char *threshtable, int npops) ;
void  cleanthresh(THRESH *pthresh)  ;
int getgt(int *aa) ;
int okdepth(int depth, THRESH *pthresh)  ;
int stripindivs(Indiv **indivmarkers, int numindivs) ;

void randomname(char **name) ; 
char *prntfile(char *iname, char *tagstring)  ;
int gtfile(char *bigname, char *outname, char *tagstring)  ;
int getfalist(char **poplist, int npops, char *dbfile, char **iublist)  ;
int checkread(READ *readpt)  ;
int setudgtype(char *mode) ;

void clearhist(HIST *hpt)  ;
void counthist(READ *readpt, HIST **bighist)  ;
void clear4D(int ****table, int x1, int x2, int x3, int x4, int val) ;  
void dumphist (char *histfilename) ;
void zalh(int hd1, int hd2, int hd3, int hd4)  ;
int getrgcat(int *rgcats, char **rgclist, int numrgc, char *rggroup) ;
void makergcats(char *rrr, char *bamname) ;
int qcpg1(int pos, char *regstring, int reglen) ;
int countsam(int first, int last) ; 
int callsam() ; 
 
FILE *samstream ;

int main(int argc, char **argv)
{

  int i, j, k, d, n, kk, g, s, t, tt, ccheck ; 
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
  int *rgcount ;
  int isok, t1, t2 ; 
  double meandepth, ymem ;
  FILE *readdfff = NULL ;

  int mq, bq, pp, ww[100] ; 
  int a, b ;
  int d1, d2, d3, d4 ;  
  int a1, a2, a3, a4 ;  
  double **xx ;  
  int **snppos, *fpos, *lpos ; 

  cputime(0) ;
  calcmem(0) ;

  ofile = stdout; 
  packmode = YES ;
  settersemode(YES) ;
  readcommands(argc, argv) ;

  readdepthname = NULL ;

  printf("pullad: version: %s\n", WVERSION) ; 
  if (cpgonly) killcpg = NO ;
//  if (threshtable == NULL) fatalx("no threshtable\n") ;
  if (outputname != NULL) openit(outputname, &ofile, "w") ;
  if (dbbam != NULL) { 
   dbfile = dbbam ;
  }
  if (bamname != NULL) singlebam = YES ;
  if (majmode) printf("majmode set\n") ;
  else printf("majmode unset\n") ;

  

  if (seed == 0) seed = filehash(parname) ; 
  SRAND(seed) ; 
  printf("seed: %d\n", seed) ;

  if (reffasta != NULL) printf("reference fasta: %s\n", reffasta) ;

  if (numchrom<0) numchrom = 22 ;  
  if (numchrom != 22)  printf("numchrom: %d\n", numchrom) ;
  sprintf(xregname, "%d", numchrom+1) ;  
  sprintf(yregname, "%d", numchrom+2) ;  

  prntfile(parname, "paramfile") ;
//   prntfile(threshtable, "threshtable") ;  // not in pullad

  if (readdepthname != NULL)  openit(readdepthname, &readdfff, "w") ;
  minlen = MAX(minlen, 2*readedge) ; 

  setomode(&outputmode, omode) ;
  setpmdscore(usepmdscore) ;
  udgtype = setudgtype(udgmode) ;

  printf("udgtype: %d\n", udgtype) ;

  printf("bam_database: %s\n", realpath(dbfile, NULL)) ;

  numindivs = getindivs(indivname, &indivmarkers) ;
  ZALLOC(samplist, numindivs, char *) ;
  if (sampname != NULL) { 
    tt = -1 ;
    for (k=0; k<numindivs; ++k) { 
      indx = indivmarkers[k] ; 
      t = strcmp(sampname, indx -> ID) ; 
      if (t!=0) indx -> ignore = YES ; 
      if (t==0) tt = 1 ;
    }
    if (tt<0) fatalx("sampname not found in indivlist!\n") ;
  }

  nsamps = mksamplist(samplist, indivmarkers, numindivs) ;
  poplist = samplist ;
  if ((singlebam) && (nsamps != 1)) fatalx("singlebam set but nsamps !=  1\n") ;
  if ((singlebam) && (sampname == NULL)) fatalx("singlebam set but no sampname\n") ; 
  if ((bamname == NULL) && (sampname != NULL)) fatalx("sampname set but not bamname\n") ; 
  
  
  
  printf("samplist:\n") ;
  printstrings(samplist, nsamps) ;
  
  
  printf("numsnps: %d  numindivs:  %d\n", numsnps, numindivs) ;
  fflush(stdout) ;

   getfalist(&refname, 1, iubfile, ref) ;  // ref[0] is now reference fasta ;  
   printf("reference: %s\n", ref[0]) ; 
   if (usechimp) {
    getfalist(&chimpname, 1, iubfile, chimpref) ;  // ref[0] is now reference fasta ;  
    printf("chimpseq: %s\n", chimpref[0]) ; 
   }
   if (polymask) {
    getfalist(&polyname, 1, iubfile, polyref) ;  // ref[0] is now reference fasta ;  
    printf("polymask: %s\n", polyref[0]) ; 
   }
  


 ZALLOC(LC, 2, int **) ;
 ZALLOC(RC, 2, int **) ;
 for (s=0; s <= 1; ++s) { 
  LC[s] = initarray_2Dint(4,4,0) ;
  RC[s] = initarray_2Dint(4,4,0) ;
 }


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


 
  if (udgtype >=0) clearpmdhist(npops) ;

  ZALLOC(rglist, MAXRG, char *) ;
  ZALLOC(rgpops, MAXRG, int) ;

  nbadrg = 0 ;
  if (badrgname != NULL) { 
   nbadrg = numlines(badrgname) ; 
   ZALLOC(badrglist, nbadrg, char *) ; 
   nbadrg = loadlist(badrglist, badrgname) ;
  }

   numrg = 0 ;
   ZALLOC(rgcount, npops, int) ;
   if (singlebam==NO) { 
     if (jmode == NO) { 
      if (readbam == NULL) readbam = strdup("/home/np29/bin/readbam") ;
      numrg = getrg(rawpoplist, npops, dbfile, rglist, rgpops)  ;
     }
     if (jmode == YES)  { 
      if (readbam == NULL) readbam = strdup("/home/np29/bin/readbamj") ;
       numrg = getrgj(rawpoplist, npops, dbfile, rglist, rgpops)  ;
     }
    for (k=0; k<numrg; ++k) { 
     t = rgpops[k] ;
     printf("rg: %15s %30s",poplist[t], rglist[k]) ;
     tt = indxstring(badrglist, nbadrg, rglist[k]) ; 
     if (tt>=0) printf(" NOT USED") ;
     printnl() ; 
     if (tt<0) ++rgcount[t] ; 
    }
    for (k=0; k<npops; ++k) { 
     printf("%20s rgcount: %3d\n", poplist[k], rgcount[k]) ;
    }
    free(rgcount) ;
   if (checkrg(rawpoplist) == NO) fatalx("rg check fails\n") ;

  }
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
   for (k=0; k< numrgc; ++k) { 
     printf("%30s %3d\n", rgclist[k], rgcats[k]) ;
   }
   printnl() ; 
  }

  // fatalx("zzqq!!\n") ;
  if (rgonly) { 
   printf("rgonly set\n") ;
   printf("##end of pullad\n") ;
   return 0 ;
  }

  countarr = NULL; lensnp = -1 ;
  numreads = 1 ;
  ZALLOC(readlist, numreads, READ *) ; 
  ZALLOC(readlist[0], 1, READ) ; 
  readpt = readlist[0] ;
  cleanread(readpt) ;

    t = 2*readedge + 1 ;  if (t>50) fatalx("read window too big\n") ;
    ZALLOC(bighistlist, numrgcats, HIST **)  ; 
    for (j=0; j<numrgcats; ++j) { 
     
     ZALLOC(bighistlist[j], maxbighistlen, HIST *) ;
     bighist = bighistlist[j] ; 

      for (k = 0; k< maxbighistlen; ++k) { 
       ZALLOC(bighist[k], 1, HIST) ; 
       histpt = bighist[k] ; 
       clearhist(histpt) ;
      }
    }
 


    t = 0 ; 
    ivclear(ppwk, -9999, 200) ;
    ptoa = ppwk+100 ; // index can be negative

    for (k=0; k<readedge; ++k) { 
     pp = k + 1 ; 
     ww[t] = pp ;
     ++t ;  
    }
    for (k=0; k<readedge; ++k) { 
     pp = -(k + 1) ; 
     ww[t] = pp ;
     ++t ;  
    }

    pp = 99 ;  
    ww[t] = pp ;
    ++t ;  

    numpp  = t ;

    for (a=0; a<numpp; ++a) { 
     pp = ww[a] ;  
     ptoa[pp] = a ;  
    }

    hd4 = 2*readedge+2 ; 
    zalh(hd1, hd2, hd3, hd4) ;

    t = 0 ;
    clear4D(htable, hd1, hd2, hd3, hd4, -1) ;
    for (mq=0; mq<hd1; ++mq) { 
     for (bq=0; bq<hd2; ++bq) { 
      for (s=0; s<=1; ++s) { 
       for (a=0; a<numpp; ++a) { 
        pp = ww[a] ;  
        htable[mq][bq][s][a] = t ; 
        for (j=0; j<numrgcats; ++j) {
         bighist = bighistlist[j] ; 
         histpt = bighist[t] ; 
         histpt -> mq = mq ; 
         histpt -> bq = bq ; 
         histpt -> strand = s ; 
         histpt -> pp = pp ;
        } 
        ++t ;
        if (t>=maxbighistlen) fatalx("overflow\n") ;    
       }
      }
     }
    }
    bighistlen = t ;

   if (xchrom > 0) minchrom = maxchrom = xchrom ; 

  if (snpname != NULL) { 
   numsnps = 
    getsnps(snpname, &snpmarkers, fakespacing,  NULL, &nignore, numrisks) ;
//  freesnps(&snpmarkers, numsnps) ; 
  }
  if (snpmarkers == NULL) numsnps = 0 ; 
  printf("numsnps: %d\n", numsnps) ; 

  if (valgrind) { 
   printf("valgrind exit!\n") ;
   return 0 ; 


  }
  

/**
  docommand("ls") ; 
  fflush(stdout) ; 
*/


   for (chrom=minchrom; chrom <= maxchrom; ++chrom) { 

    sprintf(ss, "%d", chrom) ;
    loadreg(ss) ;
    fixreg(chrom) ; 

    printf("calling sam\n") ; fflush(stdout) ; 
    callsam() ; 
    printf("called sam\n") ; fflush(stdout) ; 
    n = countsam(1, reglen) ; 
    printf("reg: %s  reads: %d\n", regname, n) ; fflush(stdout) ;

    printf("chrom %d processed\n", chrom) ;
    fflush(stdout) ;

  }

  if (udgtype >=0) {
    printpmdhist(npops) ;
    destroypmdhist() ;
  }

 if (numrg>0) {
  printbadrgs() ;
  printrghit() ;
  if (rgmiss>0) printf("*** reads with no RG group: %d\n", rgmiss) ; 
 }


  dumphist(histfilename) ; 

  ymem = calcmem(1)/1.0e6 ; 
  printf("##end of pullad: %12.3f seconds cpu %12.3f Mbytes in use\n", cputime(1), ymem) ;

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

void fixreg(int chrom) 
// reference set OK except on target snps
{
   char *treg = NULL ;
   int k, len, pos ;
   SNP *cupt ; 

// lower case used to mask bases not in snpname
   len = strlen(regstring) ;

   for (k=0; k<numsnps; ++k) { 
    cupt = snpmarkers[k] ; 
    if (cupt -> chrom != chrom) continue ; 
    pos = snpmarkers[k] -> physpos ;
    if (pos <= 0) continue ;
    if (pos >= len) continue ;
    regstring[pos-1] = '?' ;
   }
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
         
   pcheck(parname,'p') ;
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
   getstring(ph, "genotypeoutname:", &genooutfilename) ; /* changed 11/02/06 */
   getstring(ph, "outputformat:", &omode) ;  
   getstring(ph, "bamname:", &bamname) ;  
   getstring(ph, "sampname:", &sampname) ;  
   getstring(ph, "refname:", &refname) ;  
   getint(ph, "minchrom:", &minchrom) ;
   getint(ph, "maxchrom:", &maxchrom) ;
   getint(ph, "chrom:", &xchrom) ;
   getint(ph, "pmdscore:", &usepmdscore) ;
   getint(ph, "majmode:", &majmode) ;
   getint(ph, "qmmode:", &qmmode) ;
//  getint(ph, "printcount:", &printcount) ;
   getint(ph, "rgonly:", &rgonly) ;
   getint(ph, "flipstrand:", &flipstrand) ;
   getint(ph, "maxread:", &maxread) ;
   getint(ph, "seed:", &seed) ;
   getint(ph, "jmode:", &jmode) ;
   getint(ph, "numchrom:", &numchrom) ;
   getint(ph, "valgrind:", &valgrind) ;

   getdbl(ph, "pmdlo:", &pmdlo) ;
   getdbl(ph, "pmdhi:", &pmdhi) ;

   getstring(ph, "udgmode:", &udgmode) ;  // + 1/2 -
   getstring(ph, "udgtype:", &udgmode) ;  // + 1/2 -
   getstring(ph, "dbhetfa:", &iubfile) ;
   getstring(ph, "fadatabase:", &iubfile) ;
   getstring(ph, "dbbam:", &dbbam) ;
   getstring(ph, "readbam:", &readbam) ;
   getstring(ph, "badrgname:", &badrgname) ;
   if (threshtable == NULL) getstring(ph, "threshtable:", &threshtable) ;
   getstring(ph, "defstring:", &defstring) ;
   getstring(ph, "readdepthname:", &readdepthname) ;
   getstring(ph, "ref:", &reffasta) ;  
   getint(ph, "usechimp:", &usechimp) ;
   getstring(ph, "histfilename:", &histfilename) ;
   getstring(ph, "rgcats:", &rgcatsname) ;
   getstring(ph, "rgcatsname:", &rgcatsname) ;
   getint(ph, "readedge:", &readedge) ;
   getint(ph, "killcpg:", &killcpg) ;
   getint(ph, "cpgonly:", &cpgonly) ;
   getint(ph, "polymask:", &polymask) ;
   getint(ph, "rgsplit:", &rgsplit) ;

   getint(ph, "minlen:", &minlen) ;
   getint(ph, "maxlen:", &maxlen) ;
   getint(ph, "minlength:", &minlen) ;
   getint(ph, "maxlength:", &maxlen) ;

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
  int px[3] ; 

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
    reglen = MIN(reglen, polylen) ;
    ivzero(px, 3) ; 
    for (k=0; k< reglen; ++k) {  
     t = 2 ; 
     if (polystring[k] == '1') t = 1 ; 
     if (polystring[k] == '0') t = 0 ; 
     if (t==1)  regstring[k] = '?' ; 
     ++px[t] ; 
//   tt = ranmod(1000) ; 
//   if (tt==0) printf("zzk: %d %d %c %c\n", k, t, regstring[k], polystring[k]) ;
    }
//  printf("zzpx: ") ;  printimat(px, 1, 3) ;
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
 int t, k, n, nr=0, kk ;
 char *ff ;

 if (regname == NULL) fatalx("regname:  compulsory\n") ;

 sprintf(rrr, "%s", regname) ;
 t = strcmp(regname, xregname) ; if (t==0) strcpy(rrr, "X") ;
 t = strcmp(regname, yregname) ; if (t==0) strcpy(rrr, "Y") ;
  
 if (bamname != NULL) { 
   sprintf(sss, "samtools view %s %s ", bamname, rrr) ;
   n = 1 ;
 }

 else  {
  fff[0] = CNULL ;
  n = 0 ;

  for (kk=0; kk<nfpops; ++kk) { 
   if (n>0) strcat(fff, ":") ;
   strcat(fff, fullpoplist[kk]) ;
   ++n ;
  }

  if (n==0) fatalx("(callsam) no pops\n") ;

 
  ff = fff ; 

  sprintf(sss, "%s %s %s ",  readbam, ff, rrr) ;
  if (dbbam != NULL) strcat(sss, dbbam) ;
}
 fflush(stdout) ;
 fprintf(stderr, "%s\n", sss) ;
 samstream = popen(sss, "r") ;
 printf("samstream opened\n") ; fflush(stdout) ; 
 return n ;
}

int isgood(READ *readpt, int i) 
{
 int q, t, skip ;
 char c ; 
 int x0, x1, tt, nprint = 0 ;

 c  = readpt -> seq[i] ;

 q = readpt -> iqual[i] ;
 if (q<0) return NO ;  // from qmmode (checkread)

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
  double ypmd ; 

    for (;;) {

     if ((maxread >0) && (nn >= maxread)) break ;
      if (singlebam == NO) ret = getreadf(readpt, samstream) ;
      else ret = getreadfnorg(readpt, samstream) ;
      ++nxread ; 
      verbose = NO ;
      ++nn ;

      rr = ranmod(1000) ;

     if (rr==0) printf("zz1 %d %d\n", nxread, ret) ;

     if (ret == -99) break ;
     if (ret == -98) break ;

      ++nraw ;

     if (ret == -33) { 
      ++rgmiss ;
     }
     if (readpt -> pos < firstpos) continue ;
// trap ret = -33 
         
     if (ret<0) continue ;
     pos = readpt -> pos ;
     if (pos > lastpos) break ;

     if (flipstrand) readpt -> strand = 1 - readpt -> strand ;

 //  readpt -> pmdscore = 9 ;  
     ypmd = readpt -> pmdscore = pmd_pontus(readpt, udgtype, 0) ;
     ret = checkread(readpt) ;  // key
     if (rr==0) printf("zz2 %d %d %9.3f\n", nxread, ret, ypmd) ;
     if (ret==1) { 
      ++nrgood ; 
      if (nrgood < 2000) verbose = YES ;
     } 
     if ((rr==0) && (ret == -4)) verbose = YES ;
     if (verbose) { 
      ypmd = readpt -> pmdscore = pmd_pontus(readpt, udgtype, 0) ;
      ret = checkread(readpt) ;  // key
      if (rr==0) printf("zzread: %4d %3d %9.3f\n", ret, udgtype, ypmd) ;
     }
     verbose =  NO ;

     ipop = readpt -> ipop ;
     addpmdhist(ipop, readpt -> pmdscore) ;
     if (ret < 0) continue  ;

     t = readpt -> rgcat = getrgcat(rgcats, rgclist, numrgc, readpt -> rgstring) ;
     if (t<0) continue ; 
     bighist = bighistlist[t] ; 
     counthist(readpt, bighist) ;

     s = readpt -> strand ; 

     ++nread ; 
//   if (nread<100) printread(readpt) ;
//   if (nread>100) fatalx("enough!\n") ;
     for (k=0; k < readpt -> readlen ; ++k) { 
      pp = readpt -> pos + k ;
      if (verbose) printf("zzk %d %c %c\n", pp, readpt -> refseq[k], readpt -> seq[k]) ;
      cseq = toupper(readpt -> seq[k]) ;        
      if (base2num(cseq) < 0) continue ; 
     }
    }
   pclose(samstream) ;

   if (nraw==0) printf("*** no data... database problem? ***\n") ;
   fflush(stdout) ;


   return nn ;
}


int qmdoublecheckread(READ *readpt) 
{
 int rpos[6], npos, len, alen, blen, rlen ;  
 int p, k, isdamage ;
 char cref, cseq ;

 if (qmmode == 0) return YES  ; 

//  blen = 1 alen = 1 (mode 3) 
// blen = 3 alen = 3  (mode 4) 

 if (qmmode==3) { 
   alen = 1 ; blen = 1 ;  
 } // udg 1/2  

 if (qmmode==4)  {
  alen = 3 ; blen = 3 ;  
 } // udg  -   

 if (qmmode<3) fatalx("qmmode bug\n") ;
 if (qmmode>4) fatalx("qmmode invalid\n") ;

 len = readpt -> readlen ;
  
 for (k=0; k<alen; ++k) { 
  rpos[k] = k ;
 }
 for (k=0; k<blen; ++k) { 
  rpos[alen+k] = len - 1 - k ;
 }

 rlen = alen + blen  ;

 isdamage = NO ;
  cref = 'C' ;  cseq = 'T' ;  
  if (readpt -> strand == 1)  {
   cref = 'G' ; cseq = 'A' ; 
  }
 for (k=0; k<alen; ++k) {  
  p = rpos[k] ; 
  readpt -> iqual[p] = -1 ;    // will fail base check
  if (toupper(readpt -> refseq[p]) != cref) continue ;  
  if (toupper(readpt -> seq[p]) != cseq) continue ;  
  isdamage = YES ; 
 }

  cref = 'G' ;  cseq = 'A' ;  
  if (readpt -> strand == 1)  {
   cref = 'C' ; cseq = 'T' ; 
  }

 for (k=0; k<blen; ++k) {  
  p = rpos[alen+k] ; 
  readpt -> iqual[p] = -1 ;    // will fail base check
  if (toupper(readpt -> refseq[p]) != cref) continue ;  
  if (toupper(readpt -> seq[p]) != cseq) continue ;  
  isdamage = YES ; 
 }
 if (isdamage) return 1 ;
 return -5 ;
}

int qmcheckread(READ *readpt) 
{
 int rpos[6], npos, len, alen, blen, rlen ;  
 int p, k, isdamage ;
 char cref, cseq ;

 if (qmmode == 0) return YES  ; 

 if (qmmode > 2) return qmdoublecheckread(readpt) ;

 cref = 'C' ; cseq = 'T' ; alen = 1 ; blen = 2 ;
 if (readpt -> strand == 1)  {
  cref = 'G' ; cseq = 'A' ; alen = 2 ; blen = 1 ;
 }
 len = readpt -> readlen ;
  
 if (qmmode == 2) { 
  alen = blen = 3 ; 
 } 
// default for alen, blen set already (qmmode 1) 

 for (k=0; k<alen; ++k) { 
  rpos[k] = k ;
 }
 for (k=0; k<blen; ++k) { 
  rpos[alen+k] = len - 1 - k ;
 }

 rlen = alen + blen  ;

 isdamage = NO ;
 for (k=0; k<rlen; ++k) {  
  p = rpos[k] ; 
  readpt -> iqual[p] = -1 ;    // will fail base check
  if (toupper(readpt -> refseq[p]) != cref) continue ;  
  if (toupper(readpt -> seq[p]) != cseq) continue ;  
  isdamage = YES ; 
 }

 if (isdamage) return 1 ;
 return -5 ;
}

int checkread(READ *readpt) 
{
// <0 if read rejected
  int t, strand, ipop, ispair ; 
  char c ;

  if ((readpt -> isdup) && (!keepdup)) return -7 ;
  if ((ipop = readpt -> ipop) <0) return -9 ;

  pthresh = &popthresh[ipop] ; 
//  printf("zzr %d %d %d %d\n", ipop, readpt -> mapq, pthresh -> lomapthresh, pthresh -> himapthresh) ;
  if (readpt -> mapq < pthresh -> lomapthresh) return -3 ;
  if (readpt -> mapq > pthresh -> himapthresh) return -3 ;

  ispair = pthresh -> ispair ;

  if (readpt -> readlen >   maxlen)   return -2 ;
  if (readpt -> readlen <   minlen)   return -2 ;

  t = strlen(readpt -> cigar) ;          
  c = readpt -> cigar[t-1] ;
  if (c != 'M') return -1 ;
  if (t>4) return -1 ;
  if (t<2) return -1 ;

  t = indxstring(badrglist, nbadrg, readpt -> rgstring) ; 
  if (t>=0) return -11 ;


  if (udgtype < 0) return 1 ;
  if (readpt -> pmdscore <= pmdlo) return -4 ;
  if (readpt -> pmdscore >  pmdhi) return -4 ;
// note that score = pmdlo fails => score = pmdlo = 0  = undamaged

  return 1 ;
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
 lvzero(hpt -> hist, 16) ; 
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
    
void counthist (READ *readpt, HIST **bighist)  
// main count routine
{
     int a, b, k, strand, pp, nn, p, x, t, w, tt ;  
     char ca, cb, cseq, cpoly ; 
     static long nread = 0 ;
     int mq, bq ;
     HIST *hpt ;
     int rlen ; 
     
    

     ++nread ;
     rstring = regstring ; 
     rlen = reglen ; 

     if (usechimp) {
      rstring = chimpstring ;
      rlen = chimplen ; 
     }

     strand = readpt -> strand ;
     mq = readpt -> mapq ;
     mq = iclip(mq, 0, hd1) ;

     k = 0 ; 
     pp = readpt -> pos + k ;   

     cb = cseq = toupper(readpt -> seq[k]) ;        
     ca = rstring[pp-1] ;
     a = base2num(ca) ;
     b = base2num(cb) ; 
     if ((a>=0) && (b>=0)) ++LC[strand][a][b] ;

     k = readpt -> readlen - 1 ;
     pp = readpt -> pos + k ;   

     cb = cseq = toupper(readpt -> seq[k]) ;        
     ca = rstring[pp-1] ;
     a = base2num(ca) ;
     b = base2num(cb) ; 
     if ((a>=0) && (b>=0)) ++RC[strand][a][b] ;

     tt = ranmod(100) ; cpoly = '*' ; 
     cpoly = '?' ; 
     for (k=0; k<readpt -> readlen; ++k) { 
      bq = readpt -> iqual[k] ;  
      bq = iclip(bq, 0, hd2) ;
      p = readpt -> pos + k ;   
      if ((p<=0) || (p>rlen)) continue ;
      t = qcpg1(p, rstring, rlen) ; 
      if (killcpg && (t==YES)) continue ; 
      if (cpgonly && (t==NO)) continue ; 
      pp = ppp(k, readpt -> readlen) ; 
      nn = ptoa[pp] ; 
      if (nn < 0) fatalx("bad pp! %d %d\n", pp, nn) ;
      cb = cseq = toupper(readpt -> seq[k]) ;        
      ca = rstring[p-1] ;
      ca = toupper(ca) ; 
      if (polymask && (p<=polylen)) cpoly = polystring[p-1] ; 
      if (cpoly == '1') continue ; 
      a = base2num(ca) ;
      b = base2num(cb) ; 
      if (a<0) continue ;
      if (b<0) continue ;
      mq = MIN(mq, hd1-1) ;
      bq = MIN(bq, hd2-1) ;
      t = htable[mq][bq][strand][nn] ; 
      if (t<0) fatalx("read overlow (htable)  : %d %d %d %d\n", mq, bq, strand, pp) ; 
      hpt = bighist[t] ;  
      w = 4*a + b ;  
      ++hpt -> hist[w] ; 
      ++hpt -> hsum ; 
      maxmq = MAX(maxmq, mq) ;
      maxbq = MAX(maxbq, bq) ;
     }
     
}

void 
clear4D(int ****table, int x1, int x2, int x3, int x4, int val) 
{
   int a1, a2, a3, a4 ;

   for (a1=0; a1<x1; ++a1) { 
    for (a2=0; a2<x2; ++a2) { 
     for (a3=0; a3<x3; ++a3) { 
      for (a4=0; a4<x4; ++a4) { 

     table[a1][a2][a3][a4] = val ;


   }}}}


} 

void dumphist(char *fname) 
{

  FILE *fff ; 
  int a1, a2, a3, a4, t, k, j ; 
  HIST *histpt ; 

  if (fname == NULL) return ; 

  openit(fname, &fff, "w") ;
  fprintf(fff, "###globals %d %d %d %d", maxmq+1, maxbq+1, hd3, readedge) ; 
  fprintf(fff, " :: %s :: ", sampname) ;
  fprintf(fff, "  %s", bamname) ;
  if (numrgcats >  1) fprintf(fff, " :: %d", numrgcats) ;
  fprintf(fff, "\n") ;

  if (numrgc>1) { 
   for (k=0; k<numrgc; ++k) { 
    fprintf(fff, "##rggroup: ") ; 
    fprintf(fff, "%30s ", rgclist[k]) ; 
    fprintf(fff, " %3d", rgcats[k]) ; 
    fprintf(fff, "\n") ;
   }
  }



  for (j=0; j<numrgcats; ++j) { 
   bighist = bighistlist[j] ;
   for (a1=0; a1<hd1; ++a1) { 
    for (a2=0; a2<hd2; ++a2) { 
     for (a3=0; a3<hd3; ++a3) { 
      for (a4=0; a4<hd4; ++a4) { 
       t = htable[a1][a2][a3][a4] ;  
       if (t<0) continue ; 
       histpt = bighist[t] ; 
       if (histpt -> hsum == 0) continue ; 
       fprintf(fff, "%2d %2d %d %3d ", histpt -> mq, histpt -> bq, histpt -> strand, histpt -> pp) ; 
       for (k=0; k<16; ++k) { 
        fprintf(fff, " %6ld", histpt -> hist[k]) ;
        t = k % 4 ;  if ((t == 3) && (k<15)) fprintf(fff, "  ") ; 
       } 
       if (numrgcats >  1) fprintf(fff, " :: %d", j) ;
       fprintf(fff, "\n") ;
   }}}}
 }


  fclose(fff) ;

}

void zalh(int hd1, int hd2, int hd3, int hd4)  
{
    int a1, a2 ;  
    ZALLOC(htable, hd1, int ***) ;  
    for (a1=0; a1<hd1; ++a1) { 
     ZALLOC(htable[a1], hd2, int **) ;  
     for (a2=0; a2<hd2; ++a2)  { 
      htable[a1][a2] = initarray_2Dint(hd3, hd4, -1) ;
     } 
    }
}
int getrgcat(int *rgcats, char **rgclist, int numrgc, char *rggroup) 
{
   int t ; 

   if (numrgcats <= 1) return 0 ;

   t = indxstring(rgclist, numrgc, rggroup) ;
   if (t<0) return t ; 

   return rgcats[t] ; 

}
