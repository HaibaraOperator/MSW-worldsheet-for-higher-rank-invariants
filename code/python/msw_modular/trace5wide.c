/* The finite off-axis blocks of the Taylor expansion, for n = 5.
   Requires __int128 and _BitInt(192). The latter stores the accumulated sums. */
#include <stdint.h>
#include <stddef.h>
#include <limits.h>
#if defined(_WIN32)
#define API __declspec(dllexport)
#else
#define API
#endif

typedef __int128 wide;
typedef signed _BitInt(192) acc;
_Static_assert(sizeof(acc)==24,"limbs");

typedef struct { uint64_t lo; int64_t hi; } unit;
static inline wide value128(unit z) {return (wide)z.hi*(((wide)1)<<64)+z.lo;}
typedef struct {
    int pos[4], gap[4], shift[4], count;
    unit coef[5][4][8];
} Rule;
typedef struct {
    int perm[5], start[17];
} Frame;
typedef struct {
    int d[5], energy;
} Diff;
typedef struct {
    int cap,den,cols,exponent;
    uint64_t *data;
    int *residue;
} Direct;
static inline int mod(int x,int n) { int v=x%n;return v<0?v+n:v; }
static inline int put(Direct *a, int slot, int power, int e, acc v){
    int u=power%a->den;
    if(a->residue[slot]!=-1 && a->residue[slot]!=u)return 1;
    a->residue[slot]=u;
    int idx=(slot*4+e)*a->cols+power/a->den;
    if(power<0||power>a->cap||e<0||e>=4)return 8;
    uint64_t *p=a->data+3*idx;
    typedef unsigned _BitInt(192) uacc;
    acc value=(acc)((uacc)p[0]|((uacc)p[1]<<64)|((uacc)p[2]<<128));
    if(__builtin_add_overflow(value,v,&value))return 2;
    p[0]=(uint64_t)value; p[1]=(uint64_t)(value>>64); p[2]=(uint64_t)(value>>128);
    return 0;
}

static inline int emit(Direct *a, int slot, int power, const Rule *f, int p,
                       int s, const int *tau, const int *g){
    // T(y) = product_i(sgn Gamma_i - sgn tau_i + y delta(Gamma_i)).
    if (s < -2000000 || s > 2000000)return 7;
    int t[5]={1},m=0;
    for(int j=0;j<p;j++) {
        int z=tau[j]>0 ? -1:1;
        if(!g[j]){
            t[m+1]=t[m];
            for(int u=m;u>0;--u)t[u]=t[u]*z+t[u-1];
            t[0]*=z; m++;
        }else for(int u=0;u<=m;u++)t[u]*=2*z;
    }
    if(p==4){
        if(a->exponent<0)return 0;
        // All cuts nonzero. No geometric or contracted factors.
        // Coefficient limit in the wrapper bounds the weights preceding checked products.
        acc v=(wide)t[0]*value128(f->coef[0][0][a->exponent])
                +(wide)t[4]*value128(f->coef[4][0][a->exponent])
                +(wide)t[2]*value128(f->coef[2][0][a->exponent]);
        for(int j=0;j<a->exponent;j++){
            if(v<-((acc)1<<168)||v>((acc)1<<168))return 3;
            v*=s;
        }
        return put(a,slot,power,0,v);
    }
    for(int e=0;e<=f->count;e++){
        acc value=0;
        for(int j=7;j>=0;j--){
            if(value<-((acc)1<<168)||value>((acc)1<<168))return 3;
            value*=s;
            wide w=0;
            for(int u=0;u<=m;u++)w+=(wide)t[u]*value128(f->coef[u][e][j]);
            if(__builtin_add_overflow(value,(acc)w,&value))return 4;
        }
        if(value){
            int err=put(a,slot,power,e,value);
            if(err)return err;
        }
    }
    return 0;
}

static inline int run(Direct *a, int slot, int h0,const Rule *f,int p,const int *t){
    int g[4],x[4],w[4],y[4],step[4],b[4],initial=0;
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
                if (p==3){
                    int e=emit(a,slot,v,f,3,s2,t,g);
                    if(e)return e;
                    continue;
                }
                int s3=s2;
                g[3]=x[3];
                for(int z=v;z<=a->cap;z+=step[3],g[3]+=w[3],s3+=w[3]*b[3]){
                    int e=emit(a,slot,z,f,4,s3,t,g);
                    if(e)return e;
                }
            }
        }
    }
    return 0;
}
API int blocks5(int n,int k,int s,int R,int cap,int power,
               int num_frames,int ndiff,int nrules,int size,int slots,
               const int *r,const int *V,const int *lookup,
               const Frame *frames,const Rule *rules,const Diff *dif,
               int *residue,uint64_t *out){
    int L=k*R,den=2*s*L,cols=cap/den+1;
    if(n!=5||k<2||k>5||s<1||s>100||R>10||cap>200000||
       cap<0||r[n-1]!=1||power>n-1||power<1-n||slots>100000||
       (long long)cols*slots*4>INT_MAX)return 5;
    Direct a={cap,den,cols,power,out,residue};
    for(int j=0;j<ndiff;j++){
        const Diff *z=dif+j;
        int sum=0,Y[5];
        for(int i=0;i<n;i++){
            sum+=z->d[i];
            Y[i]=z->d[i]*(s/r[i]);
        }
        int q=mod(-V[n-1]-sum,R);
        int code=q;
        for(int i=0;i<n-1;i++){
            int u=V[i] + (sum+q)*r[i]-R*z->d[i];
            if(u%R)return 6;
            code=code*k*r[i]+mod(u/R,k*r[i]);
        }
        if(code<0||code>=size)return 7;
        int slot=lookup[code];
        if(slot<0||slot>=slots)return 8;
        for(int o=0;o<num_frames;o++){
            const Frame *f=frames+o;
            int tau[4],mask=0,p=0;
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
