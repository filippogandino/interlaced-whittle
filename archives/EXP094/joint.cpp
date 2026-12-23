#include <algorithm>
double C[200][200];
double sumsets(const int *n,int m,int a,int b,int c,int k){
 if(m==0)return C[n[0]][k];
 if(!n[m])return sumsets(n,m-1,a,b,c,k);
 int x=m&1,y=(m>>1)&1,z=m>>2;
 int hi=std::min({n[m],x?a:4,y?b:4,z?c:4});
 double s=0;
 for(int j=0;j<=hi;++j)s+=C[n[m]][j]*sumsets(n,m-1,a-j*x,b-j*y,c-j*z,k-j);
 return s;
}
extern "C" void evaluate(int *hist,int rows,int N,double *out){
 for(int i=0;i<=N;i++){
  C[i][0]=1;
  for(int j=1;j<=i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];
 }
 for(int i=0;i<rows;i++){
  int *n=hist+8*i;
  out[i]=n[0]<87?0:sumsets(n,7,4,4,4,99)/C[N][99];
 }
}
