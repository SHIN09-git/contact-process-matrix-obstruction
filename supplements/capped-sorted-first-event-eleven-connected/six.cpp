#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using U=std::uint64_t;
constexpr int N=35;
using S=std::array<int,3>;
using A=std::array<U,N>;
using B=std::array<S,N>;
int C2(int x){return x*(x-1)/2;}
int C3(int x){return x*(x-1)*(x-2)/6;}
A graph(B const& b){
 A a{};int mask[N];for(int i=0;i<N;i++)mask[i]=(1<<b[i][0])|(1<<b[i][1])|(1<<b[i][2]);
 for(int i=0;i<N;i++){for(int j=0;j<N;j++)if(i!=j&&(mask[i]&mask[j]))a[i]|=U(1)<<j;assert(std::popcount(a[i])==18);}
 return a;
}
int prism(A const& a){
 std::vector<std::array<U,3>> t;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(a[i]>>j&1U)
   for(U x=a[i]&a[j]&(~U(0)<<(j+1));x;x&=x-1)t.push_back({U(1)<<i,U(1)<<j,x&(~x+1)});
 int h=0;
 for(size_t i=0;i<t.size();i++){
   auto e=t[i];U E=e[0]|e[1]|e[2],p=a[std::countr_zero(e[0])],q=a[std::countr_zero(e[1])],r=a[std::countr_zero(e[2])];
   for(size_t j=0;j<i;j++){
     auto f=t[j];U F=f[0]|f[1]|f[2];
     if((E&F)||!(p&F)||!(q&F)||!(r&F))continue;
     for(int u=0;u<3;u++)if(p&f[u]){
        int v=(u+1)%3,w=(u+2)%3;
        h+=bool(q&f[v])&&bool(r&f[w]);h+=bool(q&f[w])&&bool(r&f[v]);
     }
   }
 }
 return h;
}
std::array<int,5> stats(A const& a){
 int k=0,h=0,q=0,p=0,l=0;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
   U E=a[i]&a[j];
   for(int k=j+1;k<N;k++)p+=C3(std::popcount(E&a[k]));
   if(!(a[i]>>j&1U))continue;
   for(U x=E;x;x&=x-1){
     int v=std::countr_zero(x);k+=std::popcount((x&(x-1))&a[v]);q+=C2(std::popcount(E&a[v]));
     if(v>j)for(U y=E&a[v]&(~U(0)<<(v+1));y;y&=y-1){
       int w=std::countr_zero(y);
       l+=std::popcount(E&a[v]&a[w]&(~U(0)<<(w+1)));
     }
   }
 }
 for(int v=0;v<N;v++)for(U X=a[v];X;X&=X-1){int i=std::countr_zero(X);for(U Y=X&(X-1);Y;Y&=Y-1){int j=std::countr_zero(Y);h+=C2(std::popcount(a[v]&a[i]&a[j]));}}
 assert(k%6==0&&h%2==0&&q%3==0&&p%2==0);
 return {k/6,h/2,q/3,p/2,l};
}
int pc(int x){return std::popcount(unsigned(x));}
int ind(int i,int j){if(i>j)std::swap(i,j);return j*(j-1)/2+i;}
int which(int C){
 std::array<int,6> d{};
 for(int j=1;j<6;j++)for(int i=0;i<j;i++)if(C>>ind(i,j)&1){d[i]++;d[j]++;}
 if(*std::max_element(d.begin(),d.end())>2)return -1;
 int h=std::count(d.begin(),d.end(),0);
 if(h)return 1;
 for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=b+1;c<6;c++)
   if((C>>ind(a,b)&1)&&(C>>ind(a,c)&1)&&(C>>ind(b,c)&1))return 3;
 int comps=0,seen=0;for(int i=0;i<6;i++)if(!(seen>>i&1)){
   comps++;int q=1<<i;seen|=q;
   while(q){int v=std::countr_zero(unsigned(q));q&=q-1;
      for(int j=0;j<6;j++)if(j!=v&&!(seen>>j&1)&&(C>>ind(v,j)&1)){seen|=1<<j;q|=1<<j;}
   }
 }
 return comps==1?0:2;
}
std::array<std::array<int,4>,32768> table;
void setup(){
 int nums[4]={};
 for(int m=0;m<32768;m++)if(pc(m)==10){
  int t=which(m^32767);if(t>=0){table[m][t]=1;nums[t]++;}
 }
 assert(nums[0]==360&&nums[1]==72&&nums[2]==45&&nums[3]==60);
 for(int j=0;j<15;j++)for(int m=0;m<32768;m++)if(m>>j&1)
  for(int k=0;k<4;k++)table[m][k]+=table[m^(1<<j)][k];
}
std::array<int,4> enh(A const& T){
 std::array<int,4> out{};
 auto g=[&](int i,int j){return int(T[i]>>j&1);};
 for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
 int m2=g(a,b);
 for(int c=b+1;c<N;c++){int m3=m2|(g(a,c)<<1)|(g(b,c)<<2);
 for(int d=c+1;d<N;d++){int m4=m3|(g(a,d)<<3)|(g(b,d)<<4)|(g(c,d)<<5);
 for(int e=d+1;e<N;e++){int m5=m4|(g(a,e)<<6)|(g(b,e)<<7)|(g(c,e)<<8)|(g(d,e)<<9);
 for(int f=e+1;f<N;f++){
 int m6=m5|(g(a,f)<<10)|(g(b,f)<<11)|(g(c,f)<<12)|(g(d,f)<<13)|(g(e,f)<<14);
 if(pc(m6)>=10)for(int k=0;k<4;k++)out[k]+=table[m6][k];
 }}}}
 }
 return out;
}
int which11(int C){
 std::array<int,6> d{};
 for(int j=1;j<6;j++)for(int i=0;i<j;i++)if(C>>ind(i,j)&1){d[i]++;d[j]++;}
 if(*std::max_element(d.begin(),d.end())>2)return -1;
 int h=std::count(d.begin(),d.end(),0);
 if(h==2)return 3;
 if(h==1){
   for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=b+1;c<6;c++)
      if((C>>ind(a,b)&1)&&(C>>ind(a,c)&1)&&(C>>ind(b,c)&1))return 4;
   return 0;
 }
 for(int a=0;a<6;a++)if(d[a]==1)for(int b=0;b<6;b++)if(b!=a&&(C>>ind(a,b)&1)&&d[b]==1)return 1;
 return 2;
}
std::array<std::array<int,5>,32768> table11;
void setup11(){
 int nums[5]={};
 for(int m=0;m<32768;m++)if(pc(m)==11){
  int t=which11(m^32767);if(t>=0){table11[m][t]=1;nums[t]++;}
 }
 assert(nums[0]==360&&nums[1]==180&&nums[2]==90&&nums[3]==45&&nums[4]==60);
 for(int j=0;j<15;j++)for(int m=0;m<32768;m++)if(m>>j&1)
  for(int k=0;k<5;k++)table11[m][k]+=table11[m^(1<<j)][k];
}
std::array<int,5> enh11(A const& T){
 std::array<int,5> out{};
 auto g=[&](int i,int j){return int(T[i]>>j&1);};
 for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
 int m2=g(a,b);
 for(int c=b+1;c<N;c++){int m3=m2|(g(a,c)<<1)|(g(b,c)<<2);
 for(int d=c+1;d<N;d++){int m4=m3|(g(a,d)<<3)|(g(b,d)<<4)|(g(c,d)<<5);
 for(int e=d+1;e<N;e++){int m5=m4|(g(a,e)<<6)|(g(b,e)<<7)|(g(c,e)<<8)|(g(d,e)<<9);
 for(int f=e+1;f<N;f++){
 int m6=m5|(g(a,f)<<10)|(g(b,f)<<11)|(g(c,f)<<12)|(g(d,f)<<13)|(g(e,f)<<14);
 if(pc(m6)>=11)for(int k=0;k<5;k++)out[k]+=table11[m6][k];
 }}}}
 }
 return out;
}
int main(){
 setup();setup11();B b;int j=0;
 while(std::cin>>b[0][0]>>b[0][1]>>b[0][2]){
  for(int i=1;i<N;i++)for(int k=0;k<3;k++)if(!(std::cin>>b[i][k]))return 3;
  auto g=graph(b);auto a=stats(g);auto h=enh(g);auto h11=enh11(g);
  std::cout<<j++<<" 1 ";for(int x:a)std::cout<<x<<" ";std::cout<<prism(g)<<" ";for(int x:h)std::cout<<x<<" ";for(int x:h11)std::cout<<x<<" ";std::cout<<std::endl;
 }
}
