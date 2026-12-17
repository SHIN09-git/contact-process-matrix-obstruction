#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include <utility>
#include <gmpxx.h>
using cpp_int = mpz_class;
int main(){
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);
  int n,h,sc,lo,k0;std::array<int,5> r{};
  while(std::cin>>n>>h>>sc>>r[0]>>r[1]>>r[3]>>r[4]>>lo>>k0){
    int N=1<<n;std::vector<int>S(n);
    for(int&z:S)std::cin>>z;
    std::vector<std::vector<std::pair<int,int>>> outgoing(N);
    std::vector<int> pc(N);
    for(int m=0;m<N;++m){
      pc[m]=__builtin_popcount((unsigned)m);
      int q=0;
      for(int i=0;i<n;++i){
        if(m>>i&1){outgoing[m].emplace_back(m^(1<<i),sc);q+=sc;}
        else{
          int v=0;
          for(int j=0;j<n;++j) if(m>>j&1){
            int d=S[i]-S[j];
            if(d && -2<=d && d<=2)v+=r[d+2];
          }
          if(v){outgoing[m].emplace_back(m|(1<<i),v);q+=v;}
        }
      }
      if(q)outgoing[m].emplace_back(m,-q);
    }
    std::vector<cpp_int>x(N),y(N);x[((1<<k0)-1)<<lo]=1;
    for(int k=0;k<=k0+h;++k){
      if(k>=k0) std::cout<<x[0]<<(k==k0+h?'\n':' ');
      if(k==k0+h)break;
      int target=k0+h-k-1;
      std::fill(y.begin(),y.end(),0);
      for(int m=0;m<N;++m) if(x[m]!=0){
        for(auto [dest,v]:outgoing[m]) if(pc[dest]<=target)y[dest]+=x[m]*v;
      }
      x.swap(y);
    }
    std::cout<<std::flush;
  }
}
