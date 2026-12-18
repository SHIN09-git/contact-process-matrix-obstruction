#include <cassert>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
constexpr int P=1000003;
using U=std::uint32_t;
int red(int64_t a){a%=P;if(a<0)a+=P;return int(a);}
int inv(int a){int64_t b=1;for(int k=P-2;k;k>>=1,a=red(int64_t(a)*a))if(k&1)b=b*a%P;return b;}
int n,B,ns,idx[5][5],from[20],to[20];
using Row=std::array<int,32>;
struct Local{
 std::vector<int> mask;
 std::array<int,32> ind;
};
std::vector<Local> ul;
bool act(U g,int i,int j){return (g>>idx[i][j])&1U;}
bool solve(Row& result, Row const& v,int p,int eta,U g){
 auto const& L=ul[p];int N=L.mask.size();
 std::array<Row,32> M{};
 for(int i=0;i<N;i++){
  int s=L.mask[i],q=n;M[i][i]=1;
  for(int a=0;a<n;a++)if(s&(1<<a)){
    --q;if(!(p&(1<<a)))M[L.ind[s^(1<<a)]][i]=red(-eta);
    for(int b=0;b<n;b++)if(!(s&(1<<b))&&act(g,a,b)){
       --q;int& e=M[L.ind[s|(1<<b)]][i];e=red(e-eta);
    }
  }
  M[i][i]=red(1-int64_t(eta)*q);
 }
 Row b=v;
 for(int i=0;i<N;i++){
  int j=i;while(j<N&&!M[j][i])j++;
  if(j==N)return false;
  if(j!=i){std::swap(M[j],M[i]);std::swap(b[j],b[i]);}
  int h=inv(M[i][i]);for(int k=i;k<N;k++)M[i][k]=red(int64_t(M[i][k])*h);
  b[i]=red(int64_t(b[i])*h);
  for(int j=i+1;j<N;j++)if(M[j][i]){
   int c=M[j][i];for(int k=i;k<N;k++)M[j][k]=red(M[j][k]-int64_t(c)*M[i][k]);
   b[j]=red(b[j]-int64_t(c)*b[i]);
  }
 }
 for(int i=N-1;i>=0;i--){
  int64_t t=b[i];for(int j=i+1;j<N;j++)t-=int64_t(M[i][j])*result[j];
  result[i]=red(t);
 }
 return true;
}
int finger(U g,int trial){
 std::array<Row,32> cur{},next{};
 for(int i=0;i<n;i++){int p=(ns-1)^(1<<i);cur[p][0]=1;}
 for(int j=0;j<n;j++){
  for(int p=0;p<ns;p++)if(std::popcount(U(p))==n-1-j){
   Row out{};int eta=17+199*trial+29*j+trial*j*j;
   if(!solve(out,cur[p],p,eta,g))return -1;
   if(!p)return out[0];
   for(int i=0;i<n;i++)if(p&(1<<i)){
    int b=1<<i,t=p^b;
    for(int k=0;k<int(ul[p].mask.size());k++){
     int z=ul[t].ind[ul[p].mask[k]^b];
     next[t][z]=red(next[t][z]+out[k]);
    }
   }
  }
  cur=next;next={};
 }
 return -1;
}
int main(){
 int truth[]={0,1,3,16,218,9608};
 for(n=2;n<=5;n++){
  B=0;ns=1<<n;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){idx[i][j]=B;from[B]=i;to[B++]=j;}
  ul.assign(ns,Local());
  for(int p=0;p<ns;p++)for(int v=p;v<ns;v++)if((v&p)==p){ul[p].ind[v]=ul[p].mask.size();ul[p].mask.push_back(v);}
  std::vector<std::array<int,20>> perms;
  std::array<int,5> p{0,1,2,3,4};
  do{std::array<int,20> a{};for(int e=0;e<B;e++)a[e]=idx[p[from[e]]][p[to[e]]];perms.push_back(a);}
  while(std::next_permutation(p.begin(),p.begin()+n));
  std::vector<bool> seen(1U<<B);std::vector<U> representatives;
  for(U g=0;g<(1U<<B);g++)if(!seen[g]){
   representatives.push_back(g);
   for(auto const& a:perms){
    U h=g,v=0;while(h){int e=std::countr_zero(h);h&=h-1;v|=1U<<a[e];}seen[v]=true;
   }
  }
  assert(int(representatives.size())==truth[n]);
  std::vector<std::vector<int>> key(representatives.size());int safe=0;
  for(int trial=1;trial<=4;trial++){
   std::vector<int> keys;
   for(U g:representatives)keys.push_back(finger(g,trial));
   if(std::find(keys.begin(),keys.end(),-1)!=keys.end())continue;
   for(size_t i=0;i<keys.size();i++)key[i].push_back(keys[i]);
   ++safe;
  }
  if(safe==0)return 2;
  std::map<std::vector<int>,std::vector<U>> bins;
  for(size_t i=0;i<key.size();i++)bins[key[i]].push_back(representatives[i]);
  int big=0;
  for(auto const& [z,b]:bins)if(b.size()>1){big+=b.size();std::cout<<"bucket "<<n;for(U g:b)std::cout<<" "<<g;std::cout<<"\n";}
  std::cout<<"atlas n "<<n<<" classes "<<representatives.size()<<" safe "<<safe<<" residue buckets "<<bins.size()<<" candidates "<<big<<std::endl;
 }
}
