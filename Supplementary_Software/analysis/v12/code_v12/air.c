/* log W(y|x), log q(y) under i.i.d. input law p (per position), and log q(y) under a first-order Markov input
   (transition matrix Tm[a][b], initial law p0) for the positional IDS channel (mode 0 geometric, 1 Bernoulli). */
#include <math.h>
#include <stdlib.h>
static inline double Te(const double *K,double d,double s,int a,int y){double pc=1-d-s;return a==y?pc:s*K[a*4+y];}
/* slot insertion operator on a column vector v[0..M] (in place), returns nothing */
static void slot(int mode,double g,const double *u,const signed char *y,int M,double *v){
  if(mode==0){double run=0;for(int j=0;j<=M;j++){run=v[j]+(j?run*g*u[y[j-1]]:0);v[j]=run*(1-g);}}
  else{for(int j=M;j>=0;j--){v[j]=v[j]*(1-g)+(j?v[j-1]*g*u[y[j-1]]:0);}}
}
/* i.i.d. per-position input law P (N x 4); returns log prob */
double logq_iid(int N,int mode,const signed char*y,int M,const double*g,const double*d,const double*s,const double*u,const double*K,const double*P){
  double *v=calloc(M+1,sizeof(double)),*w=calloc(M+1,sizeof(double)),ls=0; v[0]=1; slot(mode,g[0],u,y,M,v);
  for(int i=0;i<N;i++){
    for(int j=0;j<=M;j++){double t=v[j]*d[i]; if(j){double e=0;for(int a=0;a<4;a++)e+=P[i*4+a]*Te(K,d[i],s[i],a,y[j-1]); t+=v[j-1]*e;} w[j]=t;}
    slot(mode,g[i+1],u,y,M,w);
    double mx=0;for(int j=0;j<=M;j++)if(w[j]>mx)mx=w[j]; if(!(mx>0)){free(v);free(w);return -INFINITY;}
    for(int j=0;j<=M;j++){v[j]=w[j]/mx;} ls+=log(mx);
  }
  double r=log(v[M])+ls; free(v);free(w); return r;
}
/* Markov input: p0[4], Tr[4*4] (Tr[a*4+b]=P(next=b|cur=a)); state includes current base */
double logq_markov(int N,int mode,const signed char*y,int M,const double*g,const double*d,const double*s,const double*u,const double*K,const double*p0,const double*Tr){
  int W=M+1; double *v=calloc(4*W,sizeof(double)),*w=calloc(4*W,sizeof(double)),*pre=calloc(W,sizeof(double)),ls=0;
  /* before base 1: no state yet; handle base 1 with p0 */
  double *v0=calloc(W,sizeof(double)); v0[0]=1; slot(mode,g[0],u,y,M,v0);
  for(int i=0;i<N;i++){
    for(int b=0;b<4;b++){
      for(int j=0;j<W;j++){ /* prob of being at j with previous state mass going to base b */
        double m=0; if(i==0) m=v0[j]*p0[b]; else {for(int a=0;a<4;a++) m+=v[a*W+j]*Tr[a*4+b];} pre[j]=m; }
      for(int j=0;j<W;j++){double t=pre[j]*d[i]; if(j) t+=pre[j-1]*Te(K,d[i],s[i],b,y[j-1]); w[b*W+j]=t;}
      slot(mode,g[i+1],u,y,M,w+b*W);
    }
    double mx=0;for(int t=0;t<4*W;t++)if(w[t]>mx)mx=w[t]; if(!(mx>0)){return -INFINITY;}
    for(int t=0;t<4*W;t++)v[t]=w[t]/mx; ls+=log(mx);
  }
  double tot=0;for(int b=0;b<4;b++)tot+=v[b*W+M]; double r=log(tot)+ls; free(v);free(w);free(pre);free(v0); return r;
}
