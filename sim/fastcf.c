/* 2-fold cross-fitted HMC fair value, same regression as diag_b1_hmc_crossfit.crossfit (degree-4 basis), normal equations.
   L: log discounted price, X: discounted price, both [nt][M]. pay: discounted payoffs [ns][M]. out[ns]. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define P 5
static void chol_solve(double *A,int p,double *B,int r){
  for(int j=0;j<p;j++){for(int k=0;k<j;k++)for(int i=j;i<p;i++)A[i*p+j]-=A[i*p+k]*A[j*p+k];
    double d=sqrt(A[j*p+j]);for(int i=j;i<p;i++)A[i*p+j]/=d;}
  for(int c=0;c<r;c++){for(int i=0;i<p;i++){double s=B[i*r+c];for(int k=0;k<i;k++)s-=A[i*p+k]*B[k*r+c];B[i*r+c]=s/A[i*p+i];}
    for(int i=p-1;i>=0;i--){double s=B[i*r+c];for(int k=i+1;k<p;k++)s-=A[k*p+i]*B[k*r+c];B[i*r+c]=s/A[i*p+i];}}
}
void crossfit(const double*L,const double*X,const double*pay,int M,int nT,int ns,double*out){
  int h=M/2;double*V=malloc(sizeof(double)*h*ns),*g=malloc(sizeof(double)*ns);
  for(int s=0;s<ns;s++)out[s]=0;
  for(int f=0;f<2;f++){int o=f?h:0,e=f?0:h;
    for(int m=0;m<h;m++)for(int s=0;s<ns;s++)V[m*ns+s]=pay[(size_t)s*M+o+m];
    for(int s=0;s<ns;s++){double a=0;for(int m=0;m<h;m++)a+=pay[(size_t)s*M+e+m];g[s]=a;}
    for(int k=nT-1;k>=0;k--){
      const double*l=L+(size_t)k*M,*x0=X+(size_t)k*M,*x1=X+(size_t)(k+1)*M;
      int p=k?P:1,q=2*p;double mu=0,sd=0,rm=0;
      if(k){for(int m=0;m<h;m++)mu+=l[o+m];mu/=h;for(int m=0;m<h;m++){double z=l[o+m]-mu;sd+=z*z;}sd=sqrt(sd/h)+1e-12;}
      for(int m=0;m<h;m++){double d=x1[o+m]-x0[o+m];rm+=d*d;}rm=sqrt(rm/h);
      double A[4*P*P],B[2*P*64];memset(A,0,sizeof A);memset(B,0,sizeof B);
      double b[2*P];
      for(int m=0;m<h;m++){double z=k?(l[o+m]-mu)/sd:0,d=(x1[o+m]-x0[o+m])/rm;b[0]=1;for(int i=1;i<p;i++)b[i]=b[i-1]*z;for(int i=0;i<p;i++)b[p+i]=b[i]*d;
        double*v=V+m*ns;for(int i=0;i<q;i++){double bi=b[i];for(int j=0;j<=i;j++)A[i*q+j]+=bi*b[j];double*Bi=B+i*ns;for(int s=0;s<ns;s++)Bi[s]+=bi*v[s];}}
      chol_solve(A,q,B,ns);
      for(int m=0;m<h;m++){double z=k?(l[e+m]-mu)/sd:0,d=(x1[e+m]-x0[e+m])/rm,c=d;for(int i=0;i<p;i++){double*Bi=B+(p+i)*ns;for(int s=0;s<ns;s++)g[s]-=c*Bi[s];c*=z;}}
      if(k)for(int m=0;m<h;m++){double z=(l[o+m]-mu)/sd,*v=V+m*ns,c=1;for(int s=0;s<ns;s++)v[s]=0;for(int i=0;i<p;i++){double*Bi=B+i*ns;for(int s=0;s<ns;s++)v[s]+=c*Bi[s];c*=z;}}
    }
    for(int s=0;s<ns;s++)out[s]+=g[s]/h/2;}
  free(V);free(g);}
