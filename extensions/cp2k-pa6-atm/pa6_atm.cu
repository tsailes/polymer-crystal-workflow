// SPDX-License-Identifier: GPL-2.0-or-later
// Specialized CP2K 2026.2 periodic D3 ATM evaluation. 1 MPI rank, no stress or energy partitioning.
// CP2K supplies actual AB neighbor-list records, periodic shifts, C6/CN partials and radii.
// The original two-body, CN backpropagation, and long-range code stays in CP2K.
#ifndef CHECK_HOST
#include <cuda_runtime.h>
#include <cstdio>
#define FUNC __device__ __forceinline__
#define ADD(a,b) atomicAdd(&(a),b)
#else
#include <cmath>
#define FUNC inline
#define ADD(a,b) (a)+=(b)
#endif
struct Vec { double x,y,z; };
FUNC Vec sub(Vec a,Vec b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
FUNC Vec add(Vec a,Vec b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
FUNC Vec scale(Vec a,double w){return {a.x*w,a.y*w,a.z*w};}
FUNC double sq(Vec a){return a.x*a.x+a.y*a.y+a.z*a.z;}
FUNC Vec vec(const double *p){return {p[0],p[1],p[2]};}
FUNC void put(double *out, int index, Vec v, double cn){
    double *p=out+2+4*index;
    ADD(p[0],v.x); ADD(p[1],v.y); ADD(p[2],v.z); ADD(p[3],cn);
}
struct Params {
    int n,np,nc;
    double limit2,limprod,s9;
    const double *ab,*cells,*xyz,*params;
    double *out;
};
FUNC double outside(double x,double a,double b){
    return x<a?a-x:(x>b?x-b:0.);
}
FUNC double box(Vec x,const double *lo,const double *hi){
    return sq({outside(x.x,lo[0],hi[0]),outside(x.y,lo[1],hi[1]),outside(x.z,lo[2],hi[2])});
}
FUNC void evaluate_cell(Params p,int pair,int cell,int first,int inc,double *out){
    const double *ab=p.ab+6*pair, *c=p.cells+10*cell;
    const int i=(int)ab[0]-1,j=(int)ab[1]-1;
    const bool zeroAB=(ab[2]==0.),zeroAC=(c[0]==0.);
    if(!zeroAB && (zeroAC || ab[2]==c[0]))return;
    const int start=(zeroAB && zeroAC)?(i>j?i:j)+1:0;
    const Vec a=vec(p.xyz+3*i), b=add(vec(p.xyz+3*j),vec(ab+3));
    const Vec shift=vec(c+1), u=sub(b,a);
    const double x=sq(u),da=box(a,c+4,c+7),db=box(b,c+4,c+7);
    if(da>p.limit2 || db>p.limit2 || x*da*db>p.limprod*1.000001)return;
    const double *ij=p.params+4*(i+p.n*j);
    const double fac0=zeroAB?1.:1./3.;
    for(int k=start+first;k<p.n;k+=inc){
        Vec third=add(vec(p.xyz+3*k),shift);
        Vec v=sub(third,b),w=sub(a,third);
        const double y=sq(v),z=sq(w),prod=x*y*z;
        if(y>=p.limit2 || z>=p.limit2 || prod<=0.001 || prod>p.limprod)continue;
        const double *jk=p.params+4*(j+p.n*k);
        const double *ki=p.params+4*(k+p.n*i);
        const double mult=fac0*((i==j && j==k)?1./3.:(i==j||i==k||j==k?.5:1.));
        const double rad=pow(prod,1./6.);
        const double r0=pow(ij[3]*jk[3]*ki[3],1./3.);
        // The host enforces rad <= limprod^(1/6) < rcut-1, so the taper is identically 1.
        double t=(4./3.)*r0/rad;
        t*=t; t*=t; t*=t; t*=t;
        const double damp=1./(1.+6.*t);
        const double a1=x+y-z,a2=x+z-y,a3=y+z-x,abc=a1*a2*a3;
        const double factor=-p.s9*mult*sqrt(ij[0]*jk[0]*ki[0])*damp/(prod*sqrt(prod));
        const double e=factor*(1.+.375*abc/prod);
        const double h=.75*factor/prod;
        const double d=e*(3.-(16./3.)*(1.-damp))+h*abc;
        const Vec fu=scale(u,d/x-h*(a2*a3+a1*a3-a1*a2));
        const Vec fv=scale(v,d/y-h*(a2*a3-a1*a3+a1*a2));
        const Vec fw=scale(w,d/z-h*(-a2*a3+a1*a3+a1*a2));
        const double ab0=.5*e/ij[0],bc0=.5*e/jk[0],ca0=.5*e/ki[0];
        put(out,i,sub(fw,fu),ab0*ij[1]+ca0*ki[2]);
        put(out,j,sub(fu,fv),ab0*ij[2]+bc0*jk[1]);
        put(out,k,sub(fv,fw),bc0*jk[2]+ca0*ki[1]);
        ADD(out[0],-e); ADD(out[1],1.);
    }
}
#ifndef CHECK_HOST
constexpr int stripes=1024;
__global__ void triple(Params p){
    const int m=blockIdx.x;
    const int cell=blockIdx.y*4+threadIdx.x/32;
    if(cell>=p.nc)return;
    double *q=p.out+(2+4*p.n)*((m+blockIdx.y*127)&(stripes-1));
    evaluate_cell(p,m,cell,threadIdx.x%32,32,q);
}
__global__ void combine(double *q,int width) {
    const int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=width)return;
    double v=0.;
    for(int l=0;l<stripes;l++)v+=q[l*width+j];
    q[j]=v;
}
#define CK(cmd) do { cudaError_t st=(cmd); if(st!=cudaSuccess){fprintf(stderr,"ATM CUDA error %d: %s\n",__LINE__,cudaGetErrorString(st)); cudaFree(mem);return 1;} } while(0)
#endif
extern "C" int pa6_atm(int n,int np,int nc,double cutoff2,double limit,double s9,
                       const double *ab,const double *cells,const double *xyz,const double *params,double *out){
    if(n<1 || n>512 || np<1 || nc<1 || nc>10000 || pow(limit,1./6.)>=sqrt(cutoff2)-1.)return 2;
    const int w=2+4*n;
#ifdef CHECK_HOST
    for(int i=0;i<w;i++)out[i]=0.;
    Params p={n,np,nc,cutoff2,limit,s9,ab,cells,xyz,params,out};
    for(int j=0;j<np;j++)for(int c=0;c<nc;c++)evaluate_cell(p,j,c,0,1,out);
#else
    const size_t a=6ull*np,b=10ull*nc,c=3ull*n,d=4ull*n*n,e=w*stripes;
    double *mem=nullptr;
    CK(cudaMalloc((void**)&mem,(a+b+c+d+e)*sizeof(double)));
    Params p={n,np,nc,cutoff2,limit,s9,mem,mem+a,mem+a+b,mem+a+b+c,mem+a+b+c+d};
    CK(cudaMemcpy(mem,ab,a*sizeof(double),cudaMemcpyHostToDevice));
    CK(cudaMemcpy(mem+a,cells,b*sizeof(double),cudaMemcpyHostToDevice));
    CK(cudaMemcpy(mem+a+b,xyz,c*sizeof(double),cudaMemcpyHostToDevice));
    CK(cudaMemcpy(mem+a+b+c,params,d*sizeof(double),cudaMemcpyHostToDevice));
    CK(cudaMemset(p.out,0,e*sizeof(double)));
    triple<<<dim3(np,(nc+3)/4),128>>>(p);
    CK(cudaGetLastError());
    combine<<<(w+127)/128,128>>>(p.out,w);
    CK(cudaGetLastError());
    CK(cudaMemcpy(out,p.out,w*sizeof(double),cudaMemcpyDeviceToHost));
    return cudaFree(mem)==cudaSuccess?0:1;
#endif
    return 0;
}
