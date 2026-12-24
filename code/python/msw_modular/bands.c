/* Optional accelerator for the finite (1,s,1) lattice sum in TRIPLE.md.
 * Process exactly one relative residue at a time. All weights are integers.
 * Build as a shared library. No Python or FLINT headers are required.
 */
#include <stdint.h>
#include <stddef.h>
#include <limits.h>

#if defined(_WIN32)
#define API __declspec(dllexport)
#else
#define API
#endif

typedef int64_t Z;
typedef struct {
    int r, s, k, L, N, max, cols, M;
    const int *key;
    int *remainder;
    Z *g, *b, *e;
} Params;

static int mod(int x, int n) { int v=x%n; return v<0 ? v+n : v; }
static int sign(int t) { return (t>0)-(t<0); }
static int pos(int t) { return t<0 ? -t : t; }
static int bigger(int a,int b) { return a>b ? a:b; }

static int slot(Params *p,int x,int z) {
    return p->key[mod(z,p->N)*p->L+mod(x,p->L)];
}

static int add(Params *p,int id,int n,Z g,Z b,Z e) {
    if (id<0 || n<0 || n>p->max) return -1;
    int w=n%p->N;
    if (p->remainder[id]!=-1 && p->remainder[id]!=w) return -2;
    p->remainder[id]=w;
    int h=id*p->cols+n/p->N;
    /* Leave a full guard bit, also for intermediate sums. */
    if (p->g[h]>INT64_MAX/2 || p->g[h]<INT64_MIN/2 ||
        p->b[h]>INT64_MAX/2 || p->b[h]<INT64_MIN/2 ||
        p->e[h]>INT64_MAX/2 || p->e[h]<INT64_MIN/2) return -3;
    p->g[h]+=g; p->b[h]+=b; p->e[h]+=e;
    return 0;
}

static int generic(Params *p,int X,int Y) {
    int s=p->s,r=p->r,H=p->max;
    for(int u=1; s*r*u*u<=4*H; ++u)
    for(int dir=-1;dir<=1;dir+=2) {
        /* Invert X,Y as well as u,v. u is positive in this frame. */
        int x0=mod(-dir*X-1,p->L)+1;
        int limit=4*H-s*r*u*u;
        int lo=s*u/2,hi=lo;
        if((2*lo-s*u)*(2*lo-s*u)>limit) continue;
        while((2*lo-2-s*u)*(2*lo-2-s*u)<=limit) --lo;
        while((2*hi+2-s*u)*(2*hi+2-s*u)<=limit) ++hi;
        for(int v=lo;v<=hi;v++) {
            if (!v || v==s*u) continue;
            int av=pos(v),sv=sign(v);
            int z0=mod(-sv*dir*Y,p->N);
            int base=s*(s+1)/2*u*u+v*v-s*u*v;
            if(base+s*u*x0+av*z0>H) continue;
            int id=slot(p,dir*X-(r-1)*u+v,dir*Y-2*v+s*u);
            for(int a=x0; base+s*u*a+av*z0<=H; a+=p->L) {
                int n0=base+s*u*a;
                for(int b=z0;n0+av*b<=H;b+=p->N) {
                    int gamma=-s*a-(s+1)*sv*b;
                    if(gamma%r) return -4;
                    Z coeff=-2*(Z)a*(gamma/r)*sv*(1+(b!=0));
                    if(coeff) {
                        int err=add(p,id,n0+av*b,coeff,0,0);
                        if(err) return err;
                    }
                }
            }
        }
    }
    return 0;
}

static int single(Params *p,int a,int b,int c,int X,int Y) {
    int H=p->max,r=p->r,s=p->s;
    int m=p->k*a*b*(a+b);
    int factor=s/c;
    for(int u=1;(a+b)*u*u*factor<=2*H;u++)
    for(int dir=-1;dir<=1;dir+=2) {
        int n0=(a+b)*u*u*factor/2;
        int t=dir*u;
        int x=X-a*t, z=Y-b*t;
        int id=slot(p,a==s ? z : x,a==s ? x : (b==s ? z : -x-z));
        int h0=mod(-dir*(X+Y),p->L*c);
        for(int h=h0;n0+h*u*factor<=H;h+=p->L*c) {
            int y=-dir*h;
            int diff=sign(y)-dir;
            int n=n0+h*u*factor;
            int v=(a==1 ? y-Y : X), w=y-v;
            if((b*v-a*w)%r) return -5;
            int A0=(b*v-a*w)/r;
            int cap=bigger(m,h*bigger(a,b)/r);
            for(int A=-cap+mod(A0+cap,m);A<=cap;A+=m) {
                if((a*y+r*A)%(a+b) || (b*y-c*A)%(a+b)) return -6;
                int X1=(a*y+r*A)/(a+b);
                int B=(b*y-c*A)/(a+b);
                Z g=(Z)diff*X1*B*(sign(X1)-sign(A)), bb=0, ee=0;
                if (A>0 && A<=m) {
                    bb=(Z)diff*y*(m*m-3*(m-2*A)*(m-2*A))*(p->M/m);
                    ee=-(Z)diff*y;
                }
                if (g||bb||ee) {
                    int err=add(p,id,n,g,bb,ee);
                    if(err) return err;
                }
            }
        }
    }
    return 0;
}

API int bands(int k,int s,int top,int x,int z,const int *key,int *remainder,
              Z *g,Z *b,Z *e) {
    if (s<3 || s>8 || (k!=2 && k!=3 && k!=5) || top<0 || top>(s==4 ? 260 : 150)) return -7;
    int r=s+2,L=k*r,N=L*s;
    if(x<0 || x>=L || z<0 || z>=N) return -8;
    int H=N*top+N*L/8;
    Params p={r,s,k,L,N,H,H/N+1,k*s*(s+1),key,remainder,g,b,e};
    int V[3]={x,z,-x-z},a[3]={1,s,1};
    int err=generic(&p,x,z);
    if(err) return err;
    err=generic(&p,-x-z,z);
    if(err) return err;
    for(int i=0;i<3;i++) for(int j=0;j<3;j++) if(i!=j) {
        err=single(&p,a[i],a[j],a[3-i-j],V[i],V[j]);
        if(err) return err;
    }
    return 0;
}
