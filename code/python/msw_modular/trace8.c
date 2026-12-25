/* The finite off-axis blocks of the Taylor expansion, for n = 2,3,4.
   Compile with a C compiler supporting 128-bit integers. */
#include <stdint.h>
#include <stddef.h>
#include <limits.h>
#if defined(_WIN32)
#define API __declspec(dllexport)
#else
#define API
#endif

typedef __int128 wide;
typedef struct { uint64_t lo; int64_t hi; } unit;
static inline wide value128(unit z) {return (wide)z.hi*(((wide)1)<<64)+z.lo;}
typedef struct {
    int pos[3], gap[3], shift[3], count;
    unit coef[4][3][6];
} Rule;
typedef struct {
    int perm[4], start[9];
} Frame;
typedef struct {
    int d[4], energy;
} Diff;
typedef struct {
    int cap,den,cols,exponent;
    wide *data;
    int *residue;
} Direct;
static inline int mod(int x,int n) { int v=x%n;return v<0?v+n:v; }
static inline int put(Direct *a, int slot, int power, int e, wide v){
    int u=power%a->den;
    if(a->residue[slot]!=-1 && a->residue[slot]!=u)return 1;
    a->residue[slot]=u;
    int idx=(slot*3+e)*a->cols+power/a->den;
    return __builtin_add_overflow(a->data[idx],v,&a->data[idx]) ? 2:0;
}

static inline int emit(Direct *a, int slot, int power, const Rule *f, int p,
                       int s, const int *tau, const int *g){
    // T(y) = product_i(sgn Gamma_i - sgn tau_i + y delta(Gamma_i)).
    int t[4]={1,0,0,0},m=0;
    for(int j=0;j<p;j++) {
        int z=tau[j]>0 ? -1:1;
        if(!g[j]){
            t[m+1]=t[m];
            for(int u=m;u>0;--u)t[u]=t[u]*z+t[u-1];
            t[0]*=z; m++;
        }else for(int u=0;u<=m;u++)t[u]*=2*z;
    }
    if(p==3){
        if(a->exponent<0)return 0;
        // All cuts nonzero. No geometric or contracted factors.
        // t^2 integrates to 1/3 on [-1,1].
        // n=4, coefficient < 2^81/(term powers) and, for p=3,
        // |coef|<=2^43, |s|<=10*cap/2. Thus all products fit in 128 bits.
        wide v=(wide)t[0]*value128(f->coef[0][0][a->exponent])
                +(wide)t[2]*value128(f->coef[2][0][a->exponent]);
        if(a->exponent>=1)v*=s;
        if(a->exponent>=2)v*=s;
        if(a->exponent>=3)v*=s;
        return put(a,slot,power,0,v);
    }
    for(int e=0;e<=f->count;e++){
        wide value=0;
        for(int j=5;j>=0;j--){
            if(__builtin_mul_overflow(value,(wide)s,&value))return 3;
            wide w=0;
            for(int u=0;u<=m;u++)w+=(wide)t[u]*value128(f->coef[u][e][j]);
            if(__builtin_add_overflow(value,w,&value))return 4;
        }
        if(value){
            int err=put(a,slot,power,e,value);
            if(err)return err;
        }
    }
    return 0;
}

static inline int run(Direct *a, int slot, int h0,const Rule *f,int p,const int *t){
    int g[3],x[3],w[3],y[3],step[3],b[3],initial=0;
    for(int j=0;j<p;j++){
        int sig=t[j]>0?-1:1;
        int c=mod(sig*f->pos[j],f->gap[j]);
        x[j]=sig*c;
        w[j]=sig*f->gap[j];
        b[j]=f->shift[j];
        y[j]=(-2*t[j])*x[j];
        step[j]=(-2*t[j])*w[j];
        h0+=y[j];
        if(h0>a->cap)return 0;
        initial+=x[j]*b[j];
    }
    int s0=initial;
    g[0]=x[0];
    for(int h=h0;h<=a->cap;h+=step[0],g[0]+=w[0],s0+=w[0]*b[0]){
        if(p==1){
            int e=emit(a,slot,h,f,1,s0,t,g);
            if(e)return e;
            continue;
        }
        int s1=s0;
        g[1]=x[1];
        for(int l=h;l<=a->cap;l+=step[1],g[1]+=w[1],s1+=w[1]*b[1]){
            if(p==2){
                int e=emit(a,slot,l,f,2,s1,t,g);
                if(e)return e;
                continue;
            }
            int s2=s1;
            g[2]=x[2];
            for(int v=l;v<=a->cap;v+=step[2],g[2]+=w[2],s2+=w[2]*b[2]){
                int e=emit(a,slot,v,f,3,s2,t,g);
                if(e)return e;
            }
        }
    }
    return 0;
}
API int blocks722(int n,int k,int s,int R,int cap,int power,
               int num_frames,int ndiff,int nrules,int size,int slots,
               const int *r,const int *V,const int *lookup,
               const Frame *frames,const Rule *rules,const Diff *dif,
               int *residue,wide *out){
    int L=k*R,den=2*s*L,cols=cap/den+1;
    if(n<2||n>4||k<2||k>10||s<1||s>100||R>10||cap>200000||
       cap<0||(r[n-1]!=1&&!(n==3&&r[0]==3&&(r[1]==2||r[1]==3)&&r[2]==2))||power>n-1||power<1-n||slots>100000||
       (long long)cols*slots*3>INT_MAX)return 5;
    Direct a={cap,den,cols,power,out,residue};
    for(int j=0;j<ndiff;j++){
        const Diff *z=dif+j;
        int sum=0,Y[4];
        for(int i=0;i<n;i++){
            sum+=z->d[i];
            Y[i]=z->d[i]*(s/r[i]);
        }
        int q=r[n-1]==1?mod(-V[n-1]-sum,R):mod(-V[0]*(R==7?5:3)-sum,R);
        int code=q;
        for(int i=0;i<n-1;i++){
            int u=V[i] + (sum+q)*r[i]-R*z->d[i];
            if(u%R)return 6;
            code=code*k*r[i]+mod(u/R,k*r[i]);
        }
        if (r[n-1]!=1) {
            int u=V[n-1]+(sum+q)*r[n-1]-R*z->d[n-1];
            if(u%R)return 6;
            code=2*code+mod(u/R,2*k)/k;
        }
        if(code<0||code>=size)return 7;
        int slot=lookup[code];
        if(slot<0||slot>=slots)return 8;
        for(int o=0;o<num_frames;o++){
            const Frame *f=frames+o;
            int tau[3],mask=0,p=0;
            for(int i=0;i<n-1;i++){
                int t=Y[f->perm[i]]-Y[f->perm[i+1]];
                if(t){tau[p++]=t;mask|=1<<i;}
            }
            if(!p)continue;
            int b=f->start[mask],end=f->start[mask+1];
            if(b<0||end>nrules)return 9;
            for(int l=b;l<end;l++){
                int e=run(&a,slot,z->energy,rules+l,p,tau);
                if(e)return 10+e;
            }
        }
    }
    return 0;
}
