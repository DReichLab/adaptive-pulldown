#include <stdio.h>
#include <stdlib.h>
#include <nicklib.h> 
#include <getpars.h> 

#define MAXCL 20000 

int verbose = NO ; 
int numedge = 10 ;
int dlen  ; 

char *iname = NULL ; 
void readcommands(int argc, char **argv) ;
void crack(int *bb, char **spt, int nsplit) ;
int ptox(int p) ;
char *tag = NULL ;

char *udgm(int ds, int tt) ;

int main(int argc, char **argv)
{

 int mapq, baseq,strand, pos, ppos ;   
 int cc[4], bb[8] ;  
 int **clist, *csum, maxcl = MAXCL, numcl ; 

#define MAXFF 50 
#define MAXSTR  512  
  FILE *fff ;
  char line[MAXSTR] ;
  char *spt[MAXFF] ;
  char *sx ;
  int nsplit, num=0 ;
  int j, jmax, *bbb, *ttt  ; 
  int **bdata, ***bbdata ; 
  int pp, x ;
  int *x2p ;
  double aa[4], yct, yga, ychi, yrat ; 
  double yca, ycb ; 
  char *strandtype, *udgmode ;
  int ds = NO, ph = YES, tt = 1  ; 
  double y1, y2 ; 

  readcommands(argc, argv) ; 
  if (tag == NULL) tag = strdup("") ;
  dlen = 2*numedge + 1 ; 

  if (iname == NULL) fatalx("no -i parameter!\n") ; 
  clist = initarray_2Dint(maxcl, 8, 0) ;
  numcl = 0 ; 
  openit(iname, &fff, "r") ; 
  while (fgets(line, MAXSTR, fff) != NULL)  {
   nsplit = splitup(line, spt, MAXFF) ;
   if (nsplit==0) continue ;
   sx = spt[0] ;
   if (sx[0] == '#') {
    freeup(spt, nsplit) ;
    continue ;
   }
   crack(bb, spt, nsplit) ;
   copyiarr(bb, clist[numcl], 8) ;
   ++numcl ;
   freeup(spt, nsplit) ;
 }
 printf("## %s type: %s numcl: %d\n", iname, tag, numcl) ;
 ZALLOC(csum, numcl, int) ; 
 for (j=0; j<numcl; ++j) { 
  csum[j] = intsum(clist[j]+4, 4) ; 
 }
 ivlmaxmin(csum, numcl, &jmax, NULL) ;
 bbb = clist[jmax] ;  
 mapq = bbb[0] ; 
 baseq = bbb[1] ;  
 printf("## %d %d : ", mapq, baseq) ; 
 printimatx(bbb, 1, 8) ;
 printf(":: %d\n", csum[jmax]) ; 
 ZALLOC(bbdata, 2, int **) ; 
 bbdata[0] = initarray_2Dint(dlen+5, 4, 0) ;
 bbdata[1] = initarray_2Dint(dlen+5, 4, 0) ;

 ZALLOC(x2p, dlen+5, int) ; 
 for (j=0; j<numcl; ++j) { 
   ttt = clist[j] ; 
   if (ttt[0] != mapq) continue ;
   if (ttt[1] != baseq) continue ;
   strand = ttt[2] ; 
   if (strand<0) fatalx("bad strand\n")  ; 
   if (strand>1) fatalx("bad strand\n")  ; 
   pp = ttt[3]; x = ptox(pp) ;
   x2p[x] = pp ;
   copyiarr(ttt+4, bbdata[strand][x], 4) ; 
 }
 strandtype = strdup("single") ; 
 udgmode = strdup("half") ; 
 tt = 1 ; // udg 
 for (strand=0; strand <=1; ++strand) {
  for (x=1; x<=dlen; ++x) {  
   pp = x2p[x] ; 
   printf(" %3d %3d : ", strand, pp) ;;
   printimatlx(bbdata[strand][x], 1, 4) ;
   floatit(aa, bbdata[strand][x], 4)  ; 
   vsp(aa, aa, 1, 4) ; 
   yct = aa[1]/asum(aa, 2) ; 
   yga = aa[3]/asum(aa+2, 2) ; 
   if ((strand == 0) && (pp == 1)) yca = yct ; 
   if ((strand == 0) && (pp == 5)) ycb = yct ; 
   printf(" %9.3f", 1000*yct) ;
   printf(" %9.3f", 1000*yga) ;
   yrat = log(yct/yga)  ;
   printf(" %9.3f", yrat) ; 
   ychi = conchi(aa, 2, 2) ;     
   printf(" %9.3f", ychi) ; 
   printnl() ;
   if ((pp==99) && (fabs(yrat)<0.5)) {
     strandtype = strdup("double") ;
     ds = YES ; 
   } 
   if ((strand == 0) && (pp==5) && (ycb>0.1*yca)) {
//    printf(" yy %9.3f %9.3f\n", yca, ycb) ;
    udgmode = strdup("minus") ;
    ph = NO ;
    tt = 0 ; 
   }
  }
  printnl() ;
 } 
 if (tt>0) { 
  strand = 0 ; x = 2 ; floatit(aa, bbdata[strand][x], 4)  ;  vsp(aa, aa, 1, 4) ; y2 = aa[1]/asum(aa, 2) ;
  strand = 0 ; x = 1 ; floatit(aa, bbdata[strand][x], 4)  ;  vsp(aa, aa, 1, 4) ; y1 = aa[1]/asum(aa, 2) ;
  yrat = y1/y2 ; 
  printf("zz %9.3f %9.3f %9.3f\n", 1000*y1, 1000*y2, yrat) ; 
  if (yrat < 4.0) tt = 2 ; 
 }
 printf("## strand udg: %s\n", udgm(ds, tt)) ; 

 return 0 ;
}
char *udgm(int ds, int tt) 
{
 char ss[20], *s1, *s2 ; 
 if (ds == YES) s1 = strdup("double") ;
 if (ds == NO) s1 = strdup("single") ;
 if (tt == 0) s2 = strdup("minus") ;
 if (tt == 1) s2 = strdup("half") ;
 if (tt == 2) s2 = strdup("plus") ;

 sprintf(ss, "%s:%s", s1, s2) ; 
 return strdup(ss) ; 


}

int ptox(int p) 
{ 
 int t ;  
 if (p == 99) return dlen ;
 if (p<0) { 
  t = -p ; 
  return dlen - t  ;
  return p - 1 ;  
 }
}
void crack(int *bb, char **spt, int nsplit) 
{ 

 int jjj[100] ;
 int *jx, *bx ; 
 char **spx ; 
 int k ;  

 for (k=0; k<nsplit; ++k) { 
  jjj[k] = atoi(spt[k]) ; 
 }
 copyiarr(jjj, bb, 4) ; 
 jx = jjj+4 ; 
 bx = bb + 4 ; 
 bx[0] = jx[5] ;  // CC 
 bx[1] = jx[7] ;  // CT 
 bx[2] = jx[10];  // GG 
 bx[3] = jx[8] ;  // GA 

}

 
   
void readcommands(int argc, char **argv) 

{
  int i ;
  char *parname = NULL ;
  phandle *ph ;
  char str[5000]  ;
  char *tempname ;
  int n ;

  while ((i = getopt (argc, argv, "i:t:V")) != -1) {

    switch (i)
      {

      case 'i':
	iname = strdup(optarg) ;
	break;

      case 't':
	tag = strdup(optarg) ;
	break;

      case 'V':
	verbose = YES ;
	break; 

      case '?':
	fatalx ("Usage: xhist1 -i <infile \n") ;
      }
  }


}


