#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>

#include <nicklib.h>
#include <getpars.h>
#include "globals.h"


#define WVERSION   "201" 

// return codeds fixed
char *incats = NULL ; 
char *outcats = NULL ; 
char *bamname = NULL ; 
char *parname = NULL ; 

int maxread = 1000 * 1000 ; 
int maxcats  = 1000 ; 
double threshold = 0.01 ;  

void readcommands(int argc, char **argv) ;  
int rgindex(char **spt, int nsplit) ;

#define MAXFF 100 
#define MAXSTR  1024


int main(int argc, char **argv)
{
  FILE *samstream , *fff   ;  
  char line[MAXSTR+1], c ;
  char *spt[MAXFF], *sx ;
  int nsplit,  t, k ;
  char sss[MAXSTR+1] ;  
  long nread = 0 ;
  char rg [MAXSTR]  ;
  char **rglist  ; 
  int numrg, *rgcounts , *rgcats, *inda, maxrgc, *pubcats ;  ;
  double *rgf ;  
  int x, z, zcat, nbad, ngood ; 
  double ytot ;
  double **xx ;


  readcommands(argc, argv) ;
   
   sprintf(sss, "samtools view %s",  bamname) ; 

 samstream = popen(sss, "r") ;
 printf("samstream opened\n") ; fflush(stdout) ;

 numrg = numlines(incats) ; 
 ZALLOC(rglist,  numrg, char *) ; 
 xx = initarray_2Ddouble(1, numrg, -1) ; 
 numrg = getxxnames(&rglist, xx, numrg, 1, incats) ;
 numrg = loadlist(rglist, incats) ;    
 ZALLOC(rgcounts, numrg, int) ; 
 ZALLOC(rgcats, numrg, int) ; 
 ZALLOC(inda, numrg, int) ; 
 ZALLOC(rgf, numrg, double ) ; 
 fixit(rgcats, xx[0], numrg) ;
 ivmaxmin(rgcats, numrg, &maxrgc, NULL) ; 
 ZALLOC(pubcats, maxrgc+1, int) ; 
 ivclear(pubcats, -1, maxrgc+1) ;

 nread = ngood = nbad = 0 ; 
 while (fgets(line, MAXSTR, samstream) != NULL)  {
  nsplit = splitupx(line, spt, MAXFF, CTAB) ; 
   if (nsplit == 0) continue ; 
   ++nread   ;  
/**
   if   (nread>10*maxread)  break ; 
   if   ((nread>maxread) && (ngood>10000))  break ; 
*/
  if (nread>maxread)  break ; 

   t  = rgindex(spt, nsplit) ; 
   if (t < 0)  { 
    ++nbad ;
    continue ;  
   }  
   sx   = spt[t] ; 
   strcpy(rg, sx+5)  ; 
   chomp(rg) ;
   t = indxstring(rglist,  numrg, rg)  ; 
   if (nread  < 100) printf("read: %3d rg:%s rgcat:%d\n",  nread, rg, t)  ;
    if (t < 0)  { 
     ++nbad ;
     continue ;  
    }  
    ++ngood ; 
    ++rgcounts[t] ; 
 }  
 printf("nread: %d ngood: %d  nbad: %d\n", nread, ngood, nbad) ; 
 if (ngood<1000) {
   printf("something wrong: %d reads matching rgcats from %d total reads\n", ngood, nread) ; 
   return 1 ; 
 }
   
 floatit(rgf, rgcounts, numrg) ; 
 vst(rgf, rgf,-1,   numrg)  ;
 sortit(rgf,  inda,  numrg) ;  
 vst(rgf, rgf,-1,   numrg)  ;
 bal1(rgf, numrg) ;  
 x = 0 ; 

 fff = stdout ; 
 if (outcats != NULL) openit(outcats, &fff, "w") ;
 for (k=0; k<numrg; ++k)  {  
  t = inda[k] ; 
  printf("rgc: %5d %s %6d %12.6f\n", k, rglist[t], rgcounts[t], rgf[k])  ; 
 }
 for (k=0; k<numrg; ++k)  {  
  t = inda[k] ; 
  z = rgcats[t] ; 
  zcat = pubcats[z] ; 
  if (zcat < 0) zcat = x ; 
  if (zcat >= maxcats) zcat = maxcats ; 
  pubcats[z] = zcat ;  
  fprintf(fff, " %10s %4d\n", rglist[t], zcat)  ; 
  if ((zcat == x) && (rgf[k] > threshold)) ++x ;  
 }

 if (outcats != NULL) fclose(fff) ;
 printf("## reads with missing or wrong RG group: %d\n", nbad) ;

  return 0 ; 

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

      case 'p':
	parname = strdup(optarg) ;
	break;

      case 'v':
	printf("version: %s\n", WVERSION) ; 
	break; 

	printf ("Usage: bad params.... \n") ;
	fatalx("bad params\n") ;
      }
  }

   if (parname == NULL) { 
    printf("no parameters!\n") ;
    return ;
   }
   printf("parameter file: %s\n", parname) ;
   ph = openpars(parname) ;
   dostrsub(ph) ;

   getstring(ph, "bamname:", &bamname) ;  
   getstring(ph, "incats:", &incats) ;  
   getstring(ph, "outcats:", &outcats) ;  
   getint(ph, "maxread:", &maxread) ; 
   getint(ph, "maxcats",  &maxcats) ;  
   getdbl(ph, "threshold:", &threshold)  ;
   getdbl(ph, "thresh:", &threshold)  ;

  
   closepars(ph) ;

}

int rgindex(char **spt, int nsplit)
{

  int t, x ;

  for (x=nsplit-1; x>=0 ; --x) {
   t = strncmp(spt[x], "RG:Z:", 5) ;
   if (t==0) return x ;
  }

  return -1 ;


}

