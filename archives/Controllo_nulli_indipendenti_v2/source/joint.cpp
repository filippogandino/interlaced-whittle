// Integrate the maximum of three calibration order statistics, including all
// delete-one values. All terms are nonnegative. No asymptotic approximation.
#include <algorithm>
#include <array>
#include <vector>
#include <numeric>
#include <cmath>
using namespace std;
namespace {
constexpr int L=28, sizeDP=1000*L;
constexpr int order[]={7,3,5,6,1,2,4};
double C(int n,int k){
    if(k<0 || k>n) return 0;
    k=min(k,n-k);
    double r=1;
    for(int i=1;i<=k;i++) r*=double(n-k+i)/i;
    return r;
}
struct DP{
    vector<double> A[8], back, prev;
    vector<int> live[8];
    int cap[8][sizeDP],step[8];
    DP(){
        back.resize(sizeDP);prev.resize(sizeDP);
        for(auto& row:A) row.resize(sizeDP);
        for(int mask=1;mask<8;mask++){
            step[mask]=1+L*((mask&1?1:0)+(mask&2?10:0)+(mask&4?100:0));
            for(int i=0;i<sizeDP;i++){
                int a=i/L;
                int v=max({mask&1?a%10:0, mask&2?(a/10)%10:0,mask&4?a/100:0});
                cap[mask][i]=min(9-v,27-i%L);
            }
        }
        live[0].push_back(0);A[0][0]=1;
    }
    void calc(const int* n,int draws,double* ans){
        const int N=accumulate(n,n+8,0);
        fill(ans,ans+9,0);
        if(n[0]+27<draws) return;
        int worst=0;
        for(int bit=1;bit<=4;bit*=2){
            int s=0;for(int m=1;m<=7;m++) if(bit&m)s+=n[m];
            worst=max(worst,s);
            if(N-s+9<draws) return;
        }
        if(worst<=9){fill(ans,ans+9,1.0);return;}
        double w[8][10];
        for(int m=1;m<=7;m++)for(int k=0;k<=9;k++) w[m][k]=C(n[m],k);
        for(int j=0;j<7;j++){
            const int m=order[j];
            for(int l:live[j+1]) A[j+1][l]=0;
            live[j+1].clear();
            for(int i:live[j]){
                const int kmax=min(n[m],cap[m][i]);
                for(int k=0,l=i;k<=kmax;k++,l+=step[m]){
                    double &v=A[j+1][l];
                    if(v==0) live[j+1].push_back(l);
                    v+=A[j][i]*w[m][k];
                }
            }
        }
        // Complete the sample with zero-mask observations. Track event counts
        // excluding one fixed member of each category via C(n-1,k)/C(n,k).
        double z[28],zd[28];
        for(int i=0;i<28;i++){z[i]=C(n[0],draws-i);zd[i]=C(n[0]-1,draws-i);}
        for(int i:live[7]){
            back[i]=z[i%L];
            ans[0]+=A[7][i]*back[i];
            ans[1]+=A[7][i]*zd[i%L];
        }
        for(int j=6;j>=0;j--){
            const int m=order[j];
            for(int i:live[j]){
                const int kmax=min(n[m],cap[m][i]);
                double sum=0,del=0;
                for(int k=0,l=i;k<=kmax;k++,l+=step[m]){
                    double v=w[m][k]*back[l];
                    sum+=v;del+=v*(n[m]-k);
                }
                prev[i]=sum;
                if(n[m]) ans[m+1]+=A[j][i]*del/n[m];
            }
            swap(back,prev);
        }
        ans[0]/=C(N,draws);
        const double den=C(N-1,draws);
        for(int m=0;m<=7;m++)ans[m+1]/=den;
    }
};
}
extern "C" void ranks(int rows,int draws,const int* counts,double* results){
    static DP d;
    for(int i=0;i<rows;i++)d.calc(counts+8*i,draws,results+9*i);
}
