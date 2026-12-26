/* Generic and single-coincidence terms of low/triple.py, for the long expansion.
 * The caller supplies the permutation-orbit lookup and exponent residue tables.
 * All additions to the coefficient array are checked. Use a C11 compiler.
 */
#include <stdint.h>
#include <limits.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif

static inline int posmod(int a, int b) {
    int r = a % b;
    return r < 0 ? r + b : r;
}
static inline int sgn(int a) { return (a>0) - (a<0); }
static inline int mag(int a) { return a > 0 ? a : -a; }
static inline int bump(int64_t *p, int64_t value) {
    if ((value > 0 && *p > INT64_MAX - value) ||
        (value < 0 && *p < INT64_MIN - value)) return 1;
    *p += value;
    return 0;
}

API int triangle(int k, int bound, int width, int count, const int *orbit,
                 int *offset, int64_t *coef, int64_t *e2) {
    if ((k!=2 && k!=3 && k!=5) || bound<1 || bound>16000 ||
        width<=bound/(3*k) || width>3000 || count<1 || count>30) return 1;
    const int L=3*k;
    int radius=1;
    while (3*radius*radius<=4*bound) ++radius;
    /* For bound<=16000, every unaccumulated summand has magnitude < 2^43.
       The common denominator of both columns is 192*k. */
    for(int u=1-radius;u<radius;u++) for(int v=1-radius;v<radius;v++) {
        if(!u || !v || u==v) continue;
        int q=u*u-u*v+v*v;
        if(q>=bound) continue;
        int su=sgn(u), sv=sgn(v), du=mag(u), dv=mag(v);
        for(int a=1;a<=(bound-q)/du;a++) {
            int x=-su*a, pq=q+du*a;
            int r0=posmod(x,L)*L, r1=posmod(x-2*u+v,L)*L;
            int b0=posmod(-sv*x,3);
            int p0=posmod(-sv*b0,L), p1=posmod(-sv*b0-2*v+u,L);
            int stop=(bound-pq)/dv;
            for(int b=b0;b<=stop;b+=3) {
                int z=-sv*b;
                if(x+2*z) {
                    int i=orbit[r0+p0],j=orbit[r1+p1];
                    if(i<0 || j<0 || i>=count || j>=count) return 2;
                    int ix=i*count+j, p=pq+dv*b;
                    if(offset[ix]<0) offset[ix]=p%L;
                    if(offset[ix]!=p%L) return 3;
                    int64_t value=(int64_t)x*((x+2*z)/3)*(32*k*su*sv)*(1+(b!=0));
                    if(bump(coef+ix*width+p/L,value)) return 4;
                }
                p0-=3*sv; p1-=3*sv;
                if(p0<0) p0+=L;
                if(p1<0) p1+=L;
                if(p0>=L) p0-=L;
                if(p1>=L) p1-=L;
            }
        }
    }
    for(int t=1-radius;t<radius;t++) {
        if(!t || t*t>bound) continue;
        for(int h=0;h<=(bound-t*t)/mag(t);h++) {
            int y=-h*sgn(t), d=sgn(y)-sgn(t);
            int cap=h/3 > 2*k ? h/3 : 2*k;
            for(int a=-cap+posmod(cap-y,2);a<=cap;a+=2) {
                int x=(y+3*a)/2, z=y-x, b=(x+2*z)/3;
                int i=orbit[posmod(x,L)*L+posmod(z,L)];
                int j=orbit[posmod(x-t,L)*L+posmod(z-t,L)];
                if(i<0 || i>=count || j<0 || j>=count) return 5;
                int ix=i*count+j,p=t*t+h*mag(t),cell=ix*width+p/L;
                int64_t c=(int64_t)24*k*d*((int64_t)x*b*(sgn(x)-sgn(a))+
                                              (int64_t)z*(a+b)*(sgn(z)+sgn(a)));
                int64_t e=0;
                if(a && mag(a)<=2*k) {
                    int h0=k-mag(a);
                    c-=(int64_t)2*y*d*(3*h0*h0-k*k);
                    e=-(int64_t)y*d*k;
                }
                if(c || e) {
                    if(offset[ix]<0) offset[ix]=p%L;
                    if(offset[ix]!=p%L) return 6;
                    if(bump(coef+cell,c) || bump(e2+cell,e)) return 7;
                }
            }
        }
    }
    return 0;
}
