#include <stdio.h>
#include <stdlib.h>
#include <ctype.h> 
#include <nicklib.h> 
#include <getpars.h> 
#include "cigsubs.h"  

#define MAXSTR 1024 
#define MAXFF 50 

int cig2pos(int *pos, char *cig)  ;
int splitmdi (char *strin,  char **strpt, char *psplit) ;

int mditype(char c) 
{
 if (c == 'M') return 1 ;
 if (c == 'D') return 2 ;
 if (c == 'I') return 3 ;

 return -1 ;

}

int checkcigar(char *cigar) 
{
  int k, len, t  ; 
  char c ; 
  int ftype = -99, ltype = -99 ;  
  int cret ; 
  
  int vswitch ;

  vswitch = NO ;

  len = strlen(cigar) ; 
//if (len  == 16) vswitch = YES ;
  if (vswitch) printf("zzvv %s\n", cigar) ;
  for (k=0; k<len; ++k) { 
   c = cigar[k] ; 
   if (isdigit(c)) continue ; 
   t = mditype(c) ; 
   if (vswitch) printf("zzv1 %d %d\n", k, t) ; 
   if (t<0) return NO ;
   if (ftype == -99) ftype = t ;
   ltype = t ; 
  }

  cret = 1 ;
  if (ftype == 2) cret = 0 ; 
  if (ltype != 1) cret = 0 ;

   if (vswitch) printf("zzv3 %d %d %d\n", ftype, ltype, cret) ; 
 

  return cret ;
}
int isindel(char *cigar) 
{
  int k, len, t  ; 
  char c ; 
  int ftype = -99, ltype = -99 ;  

  len = strlen(cigar) ; 
  for (k=0; k<len; ++k) { 
   c = cigar[k] ; 
   if (isdigit(c)) continue ; 
   t = mditype(c) ; 
   if (t<0) return NO ;
   if (t==1) continue ;   
   if (t==2) return YES ; 
   if (t==3) return YES ; 
   if (ftype > 0) return YES ;
   ftype = t ;
   ltype = t ; 
  }
  return NO ;
}


void applycig(char *outs, char *ins, int *pos, int zlen, char miss) 
{
  int k, t ; 
  for (k=0; k<zlen ; ++k) { 
   t = pos[k] ;
   if (t<0) outs[k] = miss ; 
   else outs[k] = ins[t] ; 
  }
  outs[zlen] = CNULL ;
}

int cig2pos(int *pos, char *cig) 
{

  char spt[MAXFF][10] ; 
  char wstr[MAXSTR], *ww ; 
  char csplit ;
  char *ss[2]  ; 
  int  ttype[MAXFF], tlen[MAXFF] ; 
  int t, n= 0, x, p, z, k ;

  strcpy(wstr, cig) ; 

  ww = wstr ; 

  for (;;) {   
   t = splitmdi(ww, ss, &csplit) ; 
   if (t==0) break ; 
   tlen[n]  = atoi(ss[0]) ; 
   ttype[n] = mditype(csplit) ; 
   strcpy(ww, ss[1]) ;
   ++n ;
   freeup(ss, 2) ;
  }
/**
  printimat(tlen, 1, n) ;
  printimat(ttype, 1, n) ;
  if (ttype[0] != 1) FATALx("(cig2pos) bug %s\n", cig) ;
  if (ttype[n-1] != 1) fatalx("(cig2pos) bug %s\n", cig) ;
*/
  if (ttype[0] == 2) return -1 ;
  if (ttype[n-1] != 1) return -2 ;
  z = p = 0 ; 

  for (x=0; x < n; ++x)  { 
   switch(ttype[x])  { 

   case 1:   // M
   for (k=0; k<tlen[x]; ++k) { 
    pos[p] = z ; 
    ++p ; 
    ++z ; 
   }
   break ;

   case 2:   // D
   for (k=0; k<tlen[x]; ++k) { 
    pos[p] = -1 ;  
    ++p ; 
   }
   break ;

   case 3:   // I
   for (k=0; k<tlen[x]; ++k) { 
    ++z ; 
   }
   break ;
 }

 } 
 return p ;
 
}

int splitmdi (char *strin,  char **strpt, char *psplit)
{
  char str[MAXSTR],ww[MAXSTR]  ;
  int  len, i, l, k ;
  char *mdi = "MDI", c ;

  len = strlen(strin) ;
  if (len >= MAXSTR) fatalx("(splitmdi) strin too long\n") ;
  if (len == 0) return len ; 
  strcpy(str,strin) ; 

  for (i=0; i<len; i++) {
    c = str[i] ; 
    for (k=0; k<=2; ++k) { 
     if (c==mdi[k]) { 
      *psplit = c ; 
      str[i] == CNULL ; 
      strpt[0] = strdup(str) ;  
      strpt[1] = strdup(str + i + 1) ;  
      return strlen(str) ;
     }
    }
   if (str[i] == CNULL) fatalx("(splitmdi) %s\n", strin) ;
  }
}

