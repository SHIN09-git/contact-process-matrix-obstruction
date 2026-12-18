#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <tuple>
#include <unordered_map>
#include <vector>
using U=std::uint32_t;
using V=std::uint64_t;
constexpr int N=6,S=64,B=30;
int idx[N][N],from[B],to[B];
using Row=std::array<V,S>;
using Table=std::array<U,4*256>;
V mix(V x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
struct Graph{
 int birth[S][N]{},diag[S]{};
 explicit Graph(U g){
  int into[N]={};
  while(g){int e=std::countr_zero(g);g&=g-1;into[to[e]]|=1<<from[e];}
  for(int s=0;s<S;s++){
   int d=N-std::popcount(U(s));
   for(int b=(S-1)^s;b;b&=b-1){int j=std::countr_zero(U(b));birth[s][j]=std::popcount(U(s&into[j]));d-=birth[s][j];}
   diag[s]=d;
  }
 }
 Row step(Row const& a,int p)const{
  Row b{};
  for(int free=(S-1)^p, sub=free;;sub=(sub-1)&free){
   int s=sub|p;V v=a[s];
   if(v){
    b[s]+=V(diag[s])*v;
    for(int d=sub;d;d&=d-1)b[s^(d&-d)]+=v;
    for(int m=(S-1)^s;m;m&=m-1)b[s|(m&-m)]+=V(birth[s][std::countr_zero(U(m))])*v;
   }
   if(!sub)break;
  }
  return b;
 }
 V finger(int h,int seed)const{
  std::array<Row,S> A{},B{};
  for(int i=0;i<N;i++)A[(S-1)^(1<<i)][(S-1)^(1<<i)]=1;
  for(int j=0;j<N;j++){
   for(int p=0;p<S;p++)if(std::popcount(U(p))==N-1-j){
    Row w=A[p],v{};
    for(int q=0;q<=h;q++){
      V c=mix(V(seed*313+j*113+q*19));
      for(int free=(S-1)^p,sub=free;;sub=(sub-1)&free){int i=sub|p;v[i]+=c*w[i];if(!sub)break;}
      if(q<h)w=step(w,p);
    }
    if(!p)return v[0];
    for(int d=p;d;d&=d-1){
      int b=d&-d;Row& k=B[p^b];
      for(int free=(S-1)^p,sub=free;;sub=(sub-1)&free){int i=sub|p;k[i^b]+=v[i];if(!sub)break;}
    }
   }
   A=B;B={};
  }
  return 0;
 }
};
int main(){
 for(int i=0,k=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j){idx[i][j]=k;from[k]=i;to[k++]=j;}
 std::array<int,N> p{0,1,2,3,4,5};
 std::vector<Table> perm;
 do {
  Table a={};
  for(int k=0;k<4;k++)for(int x=1;x<256;x++){
    int v=std::countr_zero(U(x))+8*k;
    a[256*k+x]=a[256*k+(x&(x-1))]|(v<B?1U<<idx[p[from[v]]][p[to[v]]]:0);
  }
  perm.push_back(a);
 }while(std::next_permutation(p.begin(),p.end()));
 std::vector<bool> seen(1U<<B);
 std::vector<std::pair<V,U>> reps;
 reps.reserve(1550000);
 for(U g=0;g<(1U<<B);g++)if(!seen[g]){
  for(auto const& a:perm)
     seen[a[g&255]|a[256+((g>>8)&255)]|a[512+((g>>16)&255)]|a[768+((g>>24)&255)]]=true;
  reps.emplace_back(Graph(g).finger(3,1),g);
 }
 std::cout<<"labeled orbit classes "<<reps.size()<<std::endl;
 std::sort(reps.begin(),reps.end());
 int candidates1=0,candidates2=0;
 for(size_t lo=0;lo<reps.size();){
  size_t hi=lo+1;while(hi<reps.size()&&reps[hi].first==reps[lo].first)hi++;
  if(hi-lo>1){
   candidates1+=hi-lo;
   std::map<V,std::vector<U>> second;
   for(size_t i=lo;i<hi;i++)second[Graph(reps[i].second).finger(6,2)].push_back(reps[i].second);
   for(auto& [_,gs]:second)if(gs.size()>1){
     candidates2+=gs.size();std::cout<<"bucket";for(U g:gs)std::cout<<" "<<g;std::cout<<"\n";
   }
  }
  lo=hi;
 }
 std::cout<<"ambiguous representatives before/after second probe "<<candidates1<<" "<<candidates2<<std::endl;
}
