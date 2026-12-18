#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using U=std::uint64_t;
constexpr int n=35,m=7,s=1<<21;
using B=std::array<std::array<int,3>,n>;
std::vector<std::array<int,3>> H(s);
int idx(int i,int j){return (i<j)?j*(j-1)/2+i:i*(i-1)/2+j;}
void setup(){
 for(int e=0;e<s;e++)if(std::popcount(unsigned(e))==11){
   int D[m]={};for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)if(e>>idx(i,j)&1){D[i]++;D[j]++;}
   if(*std::min_element(D,D+m)<3)continue;
   int t=0,q=0;
   for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)if(e>>idx(i,j)&1)
    for(int k=j+1;k<m;k++)if((e>>idx(i,k)&1)&&(e>>idx(j,k)&1)){
      ++t;for(int a=k+1;a<m;a++)if((e>>idx(i,a)&1)&&(e>>idx(j,a)&1)&&(e>>idx(k,a)&1))++q;
    }
   H[e]={1,t,q};
 }
 int t=0;for(auto a:H)t+=a[0];std::cout<<"11-edge 7-core masks "<<t<<"\n";
 for(int i=0;i<21;i++)for(int e=0;e<s;e++)if(e>>i&1)for(int j=0;j<3;j++)H[e][j]+=H[e^(1<<i)][j];
}
std::array<U,n> graph(B const& b){
 std::array<U,n> A{};std::array<int,n> masks{};
 for(int i=0;i<n;i++)for(int j:b[i])masks[i]|=1<<j;
 for(int i=0;i<n;i++){
  for(int j=0;j<n;j++)if(i!=j&&(masks[i]&masks[j]))A[i]|=U(1)<<j;
  assert(std::popcount(A[i])==18);
 }
 return A;
}
void stats(std::array<U,n> const& A,int only6){
 std::array<U,3> Z{};
 auto g=[&](int i,int j){return int(A[i]>>j&1U);};
 for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){
 int p2=g(a,b);
 for(int c=b+1;c<n;c++){int p3=p2|(g(a,c)<<1)|(g(b,c)<<2);
 for(int d=c+1;d<n;d++){int p4=p3|(g(a,d)<<3)|(g(b,d)<<4)|(g(c,d)<<5);
 for(int e=d+1;e<n;e++){int p5=p4|(g(a,e)<<6)|(g(b,e)<<7)|(g(c,e)<<8)|(g(d,e)<<9);
 for(int f=e+1;f<n;f++){int p6=p5|(g(a,f)<<10)|(g(b,f)<<11)|(g(c,f)<<12)|(g(d,f)<<13)|(g(e,f)<<14);
 for(int h=f+1;h<n;h++){
 int x=p6|(g(a,h)<<15)|(g(b,h)<<16)|(g(c,h)<<17)|(g(d,h)<<18)|(g(e,h)<<19)|(g(f,h)<<20);
 for(int j=0;j<3;j++)Z[j]+=H[x][j];
 }}}}}
 }
 std::cout<<only6<<" "<<Z[0]<<" "<<Z[1]<<" "<<Z[2]<<std::endl;
}
int main(){
 setup();B b;int j=0;
 while(std::cin>>b[0][0]>>b[0][1]>>b[0][2]){
  for(int i=1;i<n;i++)for(int k=0;k<3;k++)if(!(std::cin>>b[i][k]))return 1;
  stats(graph(b),j++);
 }
}
