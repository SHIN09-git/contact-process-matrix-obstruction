// Rigorous interval enclosure from stopping after too many births.
// Compile: g++ -O3 -std=c++17 -Wall -Wextra enclosure.cc -o enclosure
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using U64=std::uint64_t;
using U128=unsigned __int128;
constexpr U128 Q=U128(1)<<104;
struct I { U128 lo,hi; };

std::string str(U128 a) {
  std::string s;
  do { s.push_back(char('0'+a%10)); a/=10; } while (a);
  std::reverse(s.begin(),s.end()); return s;
}
unsigned pop(U64 a){return unsigned(__builtin_popcountll(a));}
unsigned width(U64 a){assert(a);return 64U-unsigned(__builtin_clzll(a));}
U64 rev(U64 x) {
  x=((x>>1)&0x5555555555555555ULL)|((x&0x5555555555555555ULL)<<1);
  x=((x>>2)&0x3333333333333333ULL)|((x&0x3333333333333333ULL)<<2);
  x=((x>>4)&0x0f0f0f0f0f0f0f0fULL)|((x&0x0f0f0f0f0f0f0f0fULL)<<4);
  x=((x>>8)&0x00ff00ff00ff00ffULL)|((x&0x00ff00ff00ff00ffULL)<<8);
  x=((x>>16)&0x0000ffff0000ffffULL)|((x&0x0000ffff0000ffffULL)<<16);
  return (x>>32)|(x<<32);
}
U64 canon(U64 x) {
  if (!x) return 0;
  x>>=__builtin_ctzll(x);
  return std::min(x,rev(x)>>(64-width(x)));
}

#include <array>
#include <limits>

constexpr U128 R=U128(1)<<56; // for the independent renewal upper bound
struct Bound {
  unsigned lambda;
  bool use;
  std::vector<U128> qlo,qhi,blo,bhi,fhi;
  std::unordered_map<U64,U128> cache;
  Bound(unsigned l,unsigned M,bool u):lambda(l),use(u && l>2),qlo(M+2),qhi(M+2),blo(M+2),bhi(M+2),fhi(M+2) {
    qlo[0]=qhi[0]=blo[0]=bhi[0]=R;
    for(unsigned i=1;i<=M+1;++i){
      qlo[i]=(2*qlo[i-1])/l;
      qhi[i]=(2*qhi[i-1]+l-1)/l;
      unsigned d=2*(i+1);
      blo[i]=((2*i-1)*blo[i-1])/d;
      bhi[i]=((2*i-1)*bhi[i-1]+d-1)/d;
    }
    for(unsigned i=0;i<=M;++i){
      U128 tmp=(2*blo[i+1])/l;
      fhi[i]=bhi[i]>=tmp?bhi[i]-tmp:0;
    }
  }
  U128 up(U128 a,U128 b){return (a*b+R-1)/R;}
  U128 escape(U64 x){
    if(!use)return Q;
    x=canon(x);
    auto it=cache.find(x);
    if(it!=cache.end())return it->second;
    unsigned L=width(x), k=pop(x);
    // Unnormalised stationary-renewal avoidance: first, intermediate,
    // and last renewals avoid all marked sites. Coefficients are scaled
    // by q^from-marked-sites, so every remaining exponent is nonnegative.
    U128 ret=(up(qhi[L-k],bhi[L])*lambda+lambda-3)/(lambda-2);
    std::array<U128,64> a{};
    std::array<unsigned,65> m{};
    for(unsigned j=0;j<L;++j)m[j+1]=m[j]+unsigned((x>>j)&1);
    for(unsigned j=0;j<L;++j){
      if((x>>j)&1)continue;
      a[j]=up(qhi[j-m[j]],bhi[j]);
      for(unsigned i=0;i<j;++i) {
        if(!a[i]) continue;
        unsigned d=j-i-1-(m[j]-m[i]);
        a[j]+=up(up(a[i],qhi[d]),fhi[j-i-1]);
      }
      // u'_j <= 1/rho <= 2 by the same renewal hazard bound.
      a[j]=std::min(2*R,a[j]);
      unsigned d=L-j-1-(k-m[j]);
      ret+=up(up(a[j],qhi[d]),bhi[L-j-1]);
      if(ret>=R){ret=R;break;} // the global scaled upper bound is 1
    }
    U128 v=ret<<(104-56);
    cache.emplace(x,v);
    return v;
  }
};

struct Solver {
  unsigned lambda,M; Bound bound;
  std::vector<I> tab;
  std::vector<U64> states;
  Solver(unsigned l,unsigned m,bool renewal):lambda(l),M(m),bound(l,m+1,renewal),tab(U64(1)<<m,{0,Q}) {
    tab[0]={Q,Q};
    for(U64 x=1;x<(U64(1)<<M);x+=2){
      if(canon(x)==x)states.push_back(x);
    }
  }
  I get(U64 x){
    if(!x)return tab[0];
    x=canon(x);
    if(width(x)>M)return {0,bound.escape(x)};
    return tab[x];
  }
  void update(U64 x){
    unsigned k=pop(x),beta=pop(x^(x<<1)),den=2*(k+lambda*beta);
    U128 lo=0,hi=0;
    auto append=[&](U64 y,unsigned w){I v=get(y);lo+=v.lo*w;hi+=v.hi*w;};
    for(U64 m=x;m;m&=m-1)append(x^(m&-m),lambda);
    append((x<<1)|1,4);
    for(U64 holes=((x<<1)|(x>>1))&~x;holes;holes&=holes-1){
      U64 b=holes&-holes;
      unsigned n=bool(x&(b<<1))+bool(x&(b>>1));
      append(x|b,4*n);
    }
    I &old=tab[x];
    old.lo=std::max(old.lo,lo/den);
    old.hi=std::min(old.hi,(hi+den-1)/den);
    if(old.lo>old.hi)throw std::runtime_error("inconsistent interval");
  }
};
int main(int argc,char **argv){
  if(argc!=6){
    std::cerr<<"usage: span lambda_integer max_span max_seeds sweep_count renewal[0/1]\n";
    return 2;
  }
  unsigned l=std::stoul(argv[1]),M=std::stoul(argv[2]),k=std::stoul(argv[3]),s=std::stoul(argv[4]),b=std::stoul(argv[5]);
  if(l<2||l>10000||M<1||M>23||k>M||s<1||b>1)return 2;
  Solver W(l,M,b!=0);
  std::cout<<"lambda "<<l<<" denominator "<<str(Q)<<" scale (lambda/2)^number_of_seeds span "<<M<<" renewal "<<b<<"\n";
  for(unsigned it=1;it<=s;++it){
    if(it%2==1) for(U64 x:W.states)W.update(x);
    else for(auto p=W.states.rbegin();p!=W.states.rend();++p)W.update(*p);
    if((it&(it-1))==0 || it==s){
      std::cout<<"budget "<<it<<" states "<<W.states.size()<<" cutoff "<<W.bound.cache.size()<<"\n";
      for(unsigned n=0;n<=k;n++){
        I v=W.get((U64(1)<<n)-1);
        std::cout<<n<<" "<<str(v.lo)<<" "<<str(v.hi)<<"\n";
      }
      std::cout.flush();
    }
  }
}
