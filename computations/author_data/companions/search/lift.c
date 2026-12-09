// w-adic lifting solver for the companion certificate systems (identity (6.4)).
// Builds the sparse column echelon of A(w0) once (same algorithm as ech.c), then computes the
// power-series solution x'(t), w = w0 + t, of  A(w) x = b(w)  term by term, multiplies by D(w),
// shifts back to powers of w and writes y'(w) = D(w) x'(w) mod p for every support column.
// Columns whose operator coefficient has a negative power of w are rescaled: x_c = w^{s_c} x'_c.
//
// usage: lift k w0 umode p supportfile targetfile Dfile Nt outfile
//   umode 0: u = 1;  umode 1: u = w
//   targetfile: lines "alpha_0..alpha_2k  nterms  d1 c1 d2 c2 ..." (c reduced mod p, polynomial in w)
//   Dfile: "deg c0 c1 ... cdeg" (mod p)
// output (binary): header u64[4] = {ncols, Nt, p, dmax}; then for each column: u64 s_c, then
//   dmax+1 coefficients of y'_c(w) (ascending). stderr: progress and the tail check.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef uint64_t u64; typedef int64_t i64;
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static u64 P; static int K,N;
static inline u64 mulm(u64 a,u64 b){return (unsigned __int128)a*b%P;}
static inline u64 addm(u64 a,u64 b){u64 c=a+b; return c>=P?c-P:c;}
static inline u64 subm(u64 a,u64 b){return a>=b?a-b:a+P-b;}
static u64 powm(u64 a,i64 e){ if(e<0){a=powm(a,P-2);e=-e;} u64 r=1;a%=P;while(e){if(e&1)r=mulm(r,a);a=mulm(a,a);e>>=1;}return r;}
static u64 enc(const int*m){u64 d=0,x=0;for(int i=0;i<N;i++){d+=m[i];x=(x<<4)|(u64)m[i];}return (d<<52)|x;}
typedef struct {u64 k; u64 v;} T;
typedef struct {int c; u64 v;} C;
typedef struct {T*t;int n;} Vec; typedef struct {C*t;int n;} Comb;
static u64*hk; static int*hv; static u64 hcap;
static void hput(u64 k,int v){u64 h=(k*0x9E3779B97F4A7C15ULL)&(hcap-1);while(hk[h]){h=(h+1)&(hcap-1);}hk[h]=k;hv[h]=v;}
static int hget(u64 k){u64 h=(k*0x9E3779B97F4A7C15ULL)&(hcap-1);while(hk[h]){if(hk[h]==k)return hv[h];h=(h+1)&(hcap-1);}return -1;}
static Vec*BV; static Comb*BC; static int nb=0;
static int cmpT(const void*a,const void*b){u64 x=((T*)a)->k,y=((T*)b)->k;return x<y?1:(x>y?-1:0);}
static void norm(Vec*v){qsort(v->t,v->n,sizeof(T),cmpT);int j=0;for(int i=0;i<v->n;i++){if(j&&v->t[j-1].k==v->t[i].k){v->t[j-1].v=(v->t[j-1].v+v->t[i].v)%P;}else v->t[j++]=v->t[i];}int m=0;for(int i=0;i<j;i++)if(v->t[i].v)v->t[m++]=v->t[i];v->n=m;}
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
static int UMODE; static u64 W;
static int ncols=0,capc=0; static int*colI; static int*colB;
static void addcol(int i,const int*b){if(ncols==capc){capc=capc?2*capc:1024;colI=realloc(colI,sizeof(int)*capc);colB=realloc(colB,sizeof(int)*capc*N);}colI[ncols]=i;memcpy(colB+ncols*N,b,sizeof(int)*N);ncols++;}
// symbolic column: three entries key_e with coefficient sgn_e * w^{deg_e} (after rescaling by w^s)
typedef struct {u64 k[3]; int deg[3]; int sgn[3]; int s;} SC;
static SC*sc;
static void symcol(int i,const int*b,SC*o){int m[16];int e;
 if(i<2*K){ e=2*b[i]+(UMODE? ((i%2==1)?2:-2):0);
  memcpy(m,b,sizeof(int)*N);m[i-1]++;m[i+1]++;o->k[0]=enc(m);m[i]++;o->k[1]=enc(m);
  memcpy(m,b,sizeof(int)*N);m[i]+=2;o->k[2]=enc(m);}
 else{ e=2*b[2*K]-1-(UMODE?1:0);
  memcpy(m,b,sizeof(int)*N);m[2*K-1]++;o->k[0]=enc(m);m[2*K]++;o->k[1]=enc(m);
  memcpy(m,b,sizeof(int)*N);m[2*K]++;o->k[2]=enc(m);}
 int s=e<0?-e:0; o->s=s; o->deg[0]=s;o->sgn[0]=1; o->deg[1]=s;o->sgn[1]=-1; o->deg[2]=e+s;o->sgn[2]=-1;}
// numeric column at w0 (rescaled), sparse sorted
static void numcol(const SC*o,Vec*v){v->t=malloc(sizeof(T)*3);v->n=3;for(int e=0;e<3;e++){v->t[e].k=o->k[e];u64 x=powm(W,o->deg[e]);v->t[e].v=o->sgn[e]>0?x:(P-x)%P;}norm(v);}
// rows
static u64*rkey; static int R; static int*rowpiv;
static int cmpu(const void*a,const void*b){u64 x=*(u64*)a,y=*(u64*)b;return x<y?1:(x>y?-1:0);}
static int rowidx(u64 k){int lo=0,hi=R-1;while(lo<=hi){int mid=(lo+hi)/2;if(rkey[mid]==k)return mid;if(rkey[mid]>k)lo=mid+1;else hi=mid-1;}return -1;}
int main(int argc,char**argv){
 if(argc<10){fprintf(stderr,"usage\n");return 1;}
 K=atoi(argv[1]);W=strtoull(argv[2],0,10);UMODE=atoi(argv[3]);P=strtoull(argv[4],0,10);N=2*K+1;
 const char*supf=argv[5],*tgf=argv[6],*Df=argv[7];int Nt=atoi(argv[8]);const char*outf=argv[9];
 double T0=now(); int b[16];
 {FILE*f=fopen(supf,"r");int i;while(fscanf(f,"%d",&i)==1){for(int t=0;t<N;t++)if(fscanf(f,"%d",&b[t])!=1)return 2;addcol(i,b);}fclose(f);}
 sc=malloc(sizeof(SC)*ncols); for(int c=0;c<ncols;c++)symcol(colI[c],colB+c*N,&sc[c]);
 // target: rows with polynomial coefficients
 int ntg=0,captg=1024; u64*tgk=malloc(8*captg); int*tgn=malloc(4*captg); int**tgd=malloc(sizeof(int*)*captg); u64**tgc=malloc(sizeof(u64*)*captg);
 {FILE*f=fopen(tgf,"r");int m[16];while(fscanf(f,"%d",&m[0])==1){for(int t=1;t<N;t++)if(fscanf(f,"%d",&m[t])!=1)return 3;int nt;if(fscanf(f,"%d",&nt)!=1)return 3;
   if(ntg==captg){captg*=2;tgk=realloc(tgk,8*captg);tgn=realloc(tgn,4*captg);tgd=realloc(tgd,sizeof(int*)*captg);tgc=realloc(tgc,sizeof(u64*)*captg);}
   tgk[ntg]=enc(m);tgn[ntg]=nt;tgd[ntg]=malloc(4*nt);tgc[ntg]=malloc(8*nt);
   for(int e=0;e<nt;e++){unsigned long long cc;if(fscanf(f,"%d %llu",&tgd[ntg][e],&cc)!=2)return 3;tgc[ntg][e]=cc%P;}ntg++;}fclose(f);}
 int dD; u64*Dc; {FILE*f=fopen(Df,"r");if(fscanf(f,"%d",&dD)!=1)return 4;Dc=malloc(8*(dD+1));for(int i=0;i<=dD;i++){unsigned long long x;if(fscanf(f,"%llu",&x)!=1)return 4;Dc[i]=x%P;}fclose(f);}
 // row universe
 {u64*all=malloc(8*((size_t)3*ncols+ntg));size_t n=0;for(int c=0;c<ncols;c++)for(int e=0;e<3;e++)all[n++]=sc[c].k[e];for(int r=0;r<ntg;r++)all[n++]=tgk[r];
  qsort(all,n,8,cmpu);R=0;for(size_t i=0;i<n;i++)if(!R||all[i]!=all[R-1])all[R++]=all[i];rkey=all;}
 fprintf(stderr,"%d columns, %d rows, %d target rows\n",ncols,R,ntg);
 // echelon at w0
 hcap=1;while(hcap<(u64)ncols*4)hcap<<=1; hk=calloc(hcap,8);hv=calloc(hcap,4);
 BV=malloc(sizeof(Vec)*ncols);BC=malloc(sizeof(Comb)*ncols);
 for(int c=0;c<ncols;c++){Vec v;numcol(&sc[c],&v);Comb cb;cb.t=malloc(sizeof(C));cb.n=1;cb.t[0].c=c;cb.t[0].v=1;
  while(v.n){int idx=hget(v.t[0].k); if(idx<0){BV[nb]=v;BC[nb]=cb;hput(v.t[0].k,nb);nb++;v.n=0;v.t=NULL;break;}
   u64 f=mulm(v.t[0].v,powm(BV[idx].t[0].v,-1)); axpy(&v,&BV[idx],f); caxpy(&cb,&BC[idx],f);}
  if(v.t){free(v.t);free(cb.t);}}
 fprintf(stderr,"echelon: basis %d of %d columns, %.1fs\n",nb,ncols,now()-T0);
 if(nb<ncols){fprintf(stderr,"columns dependent at w0\n");return 5;}
 // convert basis to row indices; pivot inverse
 int**bvr=malloc(sizeof(int*)*nb); u64**bvv=malloc(sizeof(u64*)*nb); u64*pinv=malloc(8*nb);
 rowpiv=malloc(4*R); for(int r=0;r<R;r++)rowpiv[r]=-1;
 for(int i=0;i<nb;i++){bvr[i]=malloc(4*BV[i].n);bvv[i]=malloc(8*BV[i].n);for(int e=0;e<BV[i].n;e++){bvr[i][e]=rowidx(BV[i].t[e].k);bvv[i][e]=BV[i].t[e].v;}
  rowpiv[bvr[i][0]]=i; pinv[i]=powm(BV[i].t[0].v,-1); free(BV[i].t);}
 // symbolic entries as row indices
 int*er=malloc(4*3*(size_t)ncols); for(int c=0;c<ncols;c++)for(int e=0;e<3;e++)er[3*c+e]=rowidx(sc[c].k[e]);
 int*tgr=malloc(4*ntg); for(int r=0;r<ntg;r++)tgr[r]=rowidx(tgk[r]);
 // binomials and powers of w0
 int MD=64; for(int c=0;c<ncols;c++)for(int e=0;e<3;e++)if(sc[c].deg[e]+1>MD)MD=sc[c].deg[e]+1;
 for(int r=0;r<ntg;r++)for(int e=0;e<tgn[r];e++)if(tgd[r][e]+1>MD)MD=tgd[r][e]+1; if(dD+1>MD)MD=dD+1; if(Nt+1>MD)MD=Nt+1;
 u64**bin=malloc(sizeof(u64*)*MD); for(int d=0;d<MD;d++){bin[d]=calloc(MD,8);bin[d][0]=1;for(int l=1;l<=d;l++)bin[d][l]=addm(bin[d-1][l-1],l<=d-1?bin[d-1][l]:0);}
 u64*wp=malloc(8*MD); wp[0]=1; for(int d=1;d<MD;d++)wp[d]=mulm(wp[d-1],W%P);
 #define TCOEF(d,l) ((l)>(d)?0:mulm(bin[d][l],wp[(d)-(l)]))
 // series solution X[j*ncols+c]
 u64*X=calloc((size_t)Nt*ncols,8); u64*rv=malloc(8*(size_t)R); u64*ws0=malloc(8*ncols);
 for(int c=0;c<ncols;c++) ws0[c]=powm(W,-sc[c].s);   // x' = x / w0^s at order 0 basis scaling
 double T1=now();
 for(int j=0;j<Nt;j++){
  memset(rv,0,8*(size_t)R);
  for(int r=0;r<ntg;r++)for(int e=0;e<tgn[r];e++){int d=tgd[r][e];if(j<=d)rv[tgr[r]]=addm(rv[tgr[r]],mulm(tgc[r][e],TCOEF(d,j)));}
  for(int c=0;c<ncols;c++)for(int e=0;e<3;e++){int d=sc[c].deg[e];u64 acc=0;
    for(int l=1;l<=d&&l<=j;l++){u64 x=X[(size_t)(j-l)*ncols+c];if(x)acc=addm(acc,mulm(TCOEF(d,l),x));}
    if(acc){int r=er[3*c+e]; rv[r]= sc[c].sgn[e]>0? subm(rv[r],acc):addm(rv[r],acc);}}
  // solve A0 x' = rv : A0 = A(w0) diag(w0^s); basis is for the rescaled columns already (numcol uses rescaled degrees)
  u64*xj=X+(size_t)j*ncols;
  for(int r=0;r<R;r++){u64 v=rv[r]; if(!v)continue; int i=rowpiv[r];
   if(i<0){fprintf(stderr,"order %d: inconsistent at row %d\n",j,r);return 6;}
   u64 f=mulm(v,pinv[i]); for(int e=0;e<BV[i].n;e++){int rr=bvr[i][e];rv[rr]=subm(rv[rr],mulm(f,bvv[i][e]));}
   for(int e=0;e<BC[i].n;e++){int c=BC[i].t[e].c;xj[c]=addm(xj[c],mulm(f,BC[i].t[e].v));}}
  if(j%50==0)fprintf(stderr,"order %d done, %.1fs\n",j,now()-T1);
 }
 (void)ws0;
 fprintf(stderr,"series: %d orders in %.1fs\n",Nt,now()-T1);
 if(getenv("DUMP")){ FILE*fd=fopen(getenv("DUMP"),"w"); u64 st=0x1234567ULL;
  for(int r=0;r<4;r++){ u64*rc=malloc(8*ncols); for(int c=0;c<ncols;c++){st=st*6364136223846793005ULL+1442695040888963407ULL; rc[c]=(st>>3)%P;}
   for(int j=0;j<Nt;j++){u64 a=0;for(int c=0;c<ncols;c++){u64 x=X[(size_t)j*ncols+c];if(x)a=addm(a,mulm(rc[c],x));} fprintf(fd,"%llu ",(unsigned long long)a);} fprintf(fd,"\n"); free(rc);}
  fclose(fd); fprintf(stderr,"dumped\n"); return 0; }
 // D(w0+t)
 u64*Dt=calloc(dD+1,8); for(int d=0;d<=dD;d++)if(Dc[d])for(int l=0;l<=d;l++)Dt[l]=addm(Dt[l],mulm(Dc[d],TCOEF(d,l)));
 // y'(t) = D(w0+t) x'(t) mod t^Nt ; find degree; then shift to w
 int dmax=-1; u64*Y=malloc(8*(size_t)Nt); u64*out=malloc(8*(size_t)Nt);
 // first pass: degree
 for(int c=0;c<ncols;c++){for(int l=0;l<Nt;l++){u64 a=0;for(int d=0;d<=dD&&d<=l;d++){u64 x=X[(size_t)(l-d)*ncols+c];if(x)a=addm(a,mulm(Dt[d],x));}Y[l]=a;}
  for(int l=Nt-1;l>=0;l--)if(Y[l]){if(l>dmax)dmax=l;break;}}
 fprintf(stderr,"max degree of y' in t: %d (Nt=%d), tail of %d zero orders\n",dmax,Nt,Nt-1-dmax);
 if(Nt-1-dmax<20){fprintf(stderr,"tail too short; increase Nt\n");return 7;}
 FILE*fo=fopen(outf,"wb"); u64 hdr[4]={(u64)ncols,(u64)Nt,P,(u64)dmax}; fwrite(hdr,8,4,fo);
 u64 mw0=(P-W%P)%P;
 for(int c=0;c<ncols;c++){for(int l=0;l<=dmax;l++){u64 a=0;for(int d=0;d<=dD&&d<=l;d++){u64 x=X[(size_t)(l-d)*ncols+c];if(x)a=addm(a,mulm(Dt[d],x));}Y[l]=a;}
  // Horner: sum_l Y[l] (w - w0)^l
  memset(out,0,8*(size_t)(dmax+1)); int deg=-1;
  for(int l=dmax;l>=0;l--){ // out = out*(w - w0) + Y[l]
   for(int d=deg+1;d>=1;d--) out[d]=addm(out[d-1], mulm(out[d],mw0));
   out[0]=addm(mulm(out[0],mw0),Y[l]); deg++; }
  u64 s=(u64)sc[c].s; fwrite(&s,8,1,fo); fwrite(out,8,dmax+1,fo);}
 fclose(fo); fprintf(stderr,"done %.1fs total\n",now()-T0);
 return 0;}
