// Sparse incremental column echelon mod p for identity (6.4). Build: gcc -O2 -o ech ech.c
// usage: ech k E D a0max w u p [supportfile]   (u = 1 for v = 0; u = w for v = 1/2)
// With a support file (from opsup2.py) the box arguments are ignored. Set REV=1 to process operators in reverse order.
// Sparse incremental column echelon mod p for the companion systems (same algorithm as search.py).
// usage: ech k E D a0max w u p [supportfile]
// box: a_0 in [0,a0max], others in [0,E], total degree <= D; or read support list from file.
// output: lines "i b0 b1 ... value" of a solution, or "NOSOL resid"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef int64_t i64;
static u64 P; static int K,N;
static u64 mulm(u64 a,u64 b){return (unsigned __int128)a*b%P;}
static u64 powm(u64 a,i64 e){ if(e<0){a=powm(a,P-2);e=-e;} u64 r=1;a%=P;while(e){if(e&1)r=mulm(r,a);a=mulm(a,a);e>>=1;}return r;}
static u64 enc(const int*m){u64 d=0,x=0;for(int i=0;i<N;i++){d+=m[i];x=(x<<4)|(u64)m[i];}return (d<<52)|x;}
typedef struct {u64 k; u64 v;} T;
typedef struct {int c; u64 v;} C;
typedef struct {T*t;int n;} Vec; typedef struct {C*t;int n;} Comb;
// hash map key->basis idx
static u64*hk; static int*hv; static u64 hcap;
static void hput(u64 k,int v){u64 h=(k*0x9E3779B97F4A7C15ULL)&(hcap-1);while(hk[h]){h=(h+1)&(hcap-1);}hk[h]=k;hv[h]=v;}
static int hget(u64 k){u64 h=(k*0x9E3779B97F4A7C15ULL)&(hcap-1);while(hk[h]){if(hk[h]==k)return hv[h];h=(h+1)&(hcap-1);}return -1;}
static Vec*BV; static Comb*BC; static int nb=0;
static int cmpT(const void*a,const void*b){u64 x=((T*)a)->k,y=((T*)b)->k;return x<y?1:(x>y?-1:0);}
static void norm(Vec*v){qsort(v->t,v->n,sizeof(T),cmpT);int j=0;for(int i=0;i<v->n;i++){if(j&&v->t[j-1].k==v->t[i].k){v->t[j-1].v=(v->t[j-1].v+v->t[i].v)%P;}else v->t[j++]=v->t[i];}int m=0;for(int i=0;i<j;i++)if(v->t[i].v)v->t[m++]=v->t[i];v->n=m;}
// v -= f*b  (both sorted desc)
static void axpy(Vec*v,const Vec*b,u64 f){T*o=malloc(sizeof(T)*(v->n+b->n));int i=0,j=0,n=0;u64 nf=(P-f)%P;
 while(i<v->n||j<b->n){ if(j>=b->n||(i<v->n&&v->t[i].k>b->t[j].k)){o[n++]=v->t[i++];}
  else if(i>=v->n||b->t[j].k>v->t[i].k){u64 x=mulm(nf,b->t[j].v);if(x){o[n].k=b->t[j].k;o[n++].v=x;}j++;}
  else{u64 x=(v->t[i].v+mulm(nf,b->t[j].v))%P;if(x){o[n].k=v->t[i].k;o[n++].v=x;}i++;j++;}}
 free(v->t);v->t=o;v->n=n;}
static void caxpy(Comb*v,const Comb*b,u64 f){C*o=malloc(sizeof(C)*(v->n+b->n));int i=0,j=0,n=0;u64 nf=(P-f)%P;
 while(i<v->n||j<b->n){ if(j>=b->n||(i<v->n&&v->t[i].c<b->t[j].c)){o[n++]=v->t[i++];}
  else if(i>=v->n||b->t[j].c<v->t[i].c){u64 x=mulm(nf,b->t[j].v);if(x){o[n].c=b->t[j].c;o[n++].v=x;}j++;}
  else{u64 x=(v->t[i].v+mulm(nf,b->t[j].v))%P;if(x){o[n].c=v->t[i].c;o[n++].v=x;}i++;j++;}}
 free(v->t);v->t=o;v->n=n;}
static u64 W,U,Q;
static int ncols=0,capc=0; static int*colI; static int*colB;
static void addcol(int i,const int*b){if(ncols==capc){capc=capc?2*capc:1024;colI=realloc(colI,sizeof(int)*capc);colB=realloc(colB,sizeof(int)*capc*N);}colI[ncols]=i;memcpy(colB+ncols*N,b,sizeof(int)*N);ncols++;}
static void column(int i,const int*b,Vec*v){v->t=malloc(sizeof(T)*3);v->n=0;int m[16];
 if(i<2*K){u64 c=(i%2==1)?mulm(U,U):powm(mulm(U,U),-1);
  memcpy(m,b,sizeof(int)*N);m[i-1]++;m[i+1]++;v->t[v->n].k=enc(m);v->t[v->n++].v=1;
  m[i]++;v->t[v->n].k=enc(m);v->t[v->n++].v=P-1;
  memcpy(m,b,sizeof(int)*N);m[i]+=2;v->t[v->n].k=enc(m);v->t[v->n++].v=(P-mulm(c,powm(Q,b[i])))%P;}
 else{memcpy(m,b,sizeof(int)*N);m[2*K-1]++;v->t[v->n].k=enc(m);v->t[v->n++].v=1;
  m[2*K]++;v->t[v->n].k=enc(m);v->t[v->n++].v=P-1;
  memcpy(m,b,sizeof(int)*N);m[2*K]++;v->t[v->n].k=enc(m);v->t[v->n++].v=(P-mulm(powm(mulm(W,U),-1),powm(Q,b[2*K])))%P;}
 norm(v);}
static i64 qbin_eval(int n,int r){u64 num=1,den=1;for(int i=0;i<r;i++){num=mulm(num,(1+P-powm(Q,n-i))%P);den=mulm(den,(1+P-powm(Q,i+1))%P);}return mulm(num,powm(den,-1));}
static void reduce(Vec*v,Comb*cb,int addbasis,int sign){
 while(v->n){u64 lk=v->t[0].k;int idx=hget(lk);
  if(idx<0){ if(addbasis){BV[nb]=*v;BC[nb]=*cb;hput(lk,nb);nb++;v->n=0;v->t=NULL;} return;}
  u64 f=mulm(v->t[0].v,powm(BV[idx].t[0].v,-1));
  axpy(v,&BV[idx],f); if(sign) caxpy(cb,&BC[idx],f); else caxpy(cb,&BC[idx],f);}}
int main(int argc,char**argv){K=atoi(argv[1]);int E=atoi(argv[2]),D=atoi(argv[3]),a0=atoi(argv[4]);W=strtoull(argv[5],0,10);U=strtoull(argv[6],0,10);P=strtoull(argv[7],0,10);N=2*K+1;Q=mulm(W,W);
 int b[16];
 if(argc>8){FILE*f=fopen(argv[8],"r");int i;while(fscanf(f,"%d",&i)==1){for(int t=0;t<N;t++)fscanf(f,"%d",&b[t]);addcol(i,b);}fclose(f);}
 else{ for(int ii=1;ii<=2*K;ii++){ int i=getenv("REV")?2*K+1-ii:ii; memset(b,0,sizeof b); // odometer
   while(1){int s=0;for(int t=0;t<N;t++)s+=b[t]; if(s<=D) addcol(i,b);
    int t=N-1; while(t>=0){int mx=t==0?a0:E; if(b[t]<mx){b[t]++;break;} b[t]=0;t--;} if(t<0)break;}}}
 hcap=1;while(hcap<(u64)ncols*4)hcap<<=1; hk=calloc(hcap,8);hv=calloc(hcap,4);
 BV=malloc(sizeof(Vec)*ncols);BC=malloc(sizeof(Comb)*ncols);
 fprintf(stderr,"%d columns\n",ncols);
 for(int c=0;c<ncols;c++){Vec v;column(colI[c],colB+c*N,&v);Comb cb;cb.t=malloc(sizeof(C));cb.n=1;cb.t[0].c=c;cb.t[0].v=1;reduce(&v,&cb,1,0);if(v.t){free(v.t);free(cb.t);} if(c%20000==0)fprintf(stderr,"col %d basis %d\n",c,nb);}
 // target
 Vec v;v.t=malloc(sizeof(T)*(K+2));v.n=0;int m[16];memset(m,0,sizeof m);m[2*K]=1;for(int h=0;h<K;h++)m[2*h+1]+=2;
 v.t[v.n].k=enc(m);v.t[v.n++].v=mulm(powm(W,K*K),powm(U,K));
 u64 cc=mulm(W,powm(U,-1));
 for(int j=0;j<=K;j++){u64 A=mulm(powm(Q,(K-j)*(K-j-1)/2),qbin_eval(K+j,2*j));if(j%2)A=(P-A)%P;u64 po=1;for(int s=0;s<j;s++)po=mulm(po,(1+mulm(cc,powm(Q,s)))%P);
  for(int t=0;t<N;t++)m[t]=1;m[2*K]+=j;v.t[v.n].k=enc(m);v.t[v.n++].v=(P-mulm(A,po))%P;}
 norm(&v);Comb cb;cb.t=malloc(sizeof(C));cb.n=0;
 // reduce target; comb accumulates with + sign: we track t - sum f*b = rem, solution = sum f*comb
 Comb sol;sol.t=malloc(sizeof(C));sol.n=0;
 while(v.n){int idx=hget(v.t[0].k);if(idx<0)break;u64 f=mulm(v.t[0].v,powm(BV[idx].t[0].v,-1));axpy(&v,&BV[idx],f);caxpy(&sol,&BC[idx],(P-f)%P);}
 if(v.n){printf("NOSOL %d\n",v.n);return 0;}
 fprintf(stderr,"solution support %d, basis %d\n",sol.n,nb);
 for(int i=0;i<sol.n;i++){int c=sol.t[i].c;printf("%d",colI[c]);for(int t=0;t<N;t++)printf(" %d",colB[c*N+t]);printf(" %llu\n",(unsigned long long)sol.t[i].v);}
 return 0;}
