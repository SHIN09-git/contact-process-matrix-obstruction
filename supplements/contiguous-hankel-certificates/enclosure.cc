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
struct Work {
  unsigned lambda;
  size_t cap,count=0;
  std::vector<std::unordered_map<U64,I>> tab;
  Work(unsigned rate,unsigned R,size_t max_nodes):lambda(rate),cap(max_nodes),tab(R+1) {}
  I run(U64 raw,int births) {
    if (!raw) return {Q,Q};  // reaches empty before next attempted birth
    if (births<0) return {0,Q}; // scaled Holley--Liggett bound
    U64 x=canon(raw);
    auto &dict=tab[unsigned(births)];
    auto it=dict.find(x);
    if (it!=dict.end()) return it->second;
    if (++count>cap) throw std::runtime_error("node cap reached, no incomplete budget is certified");
    assert(width(x)<=62);
    unsigned k=pop(x), beta=pop(x^(x<<1));
    unsigned den=2*(k+lambda*beta);
    U128 lo=0,hi=0;
    auto append=[&](U64 X,int b,unsigned w) {
      I v=run(X,b);
      lo+=v.lo*w; hi+=v.hi*w;
    };
    for (U64 occupied=x;occupied;occupied&=occupied-1) {
      U64 b=occupied&(-occupied);
      append(x^b,births,lambda);
    }
    unsigned total=1; // vacancy immediately at left of origin
    append((x<<1)|1,births-1,4);
    for (U64 holes=((x>>1)|(x<<1))&~x;holes;holes&=holes-1) {
      U64 b=holes&(-holes);
      unsigned w=(bool(x&(b>>1))+bool(x&(b<<1)));
      total+=w; append(x|b,births-1,4*w);
    }
    assert(total==beta);
    I val={lo/den,std::min(Q,(hi+den-1)/den)};
    if (val.lo>val.hi) throw std::runtime_error("inconsistent bounds");
    dict.emplace(x,val);
    return val;
  }
};
int main(int argc,char **argv) {
  if (argc!=5) {
    std::cerr<<"usage: enclosure lambda_integer max_size max_birth_budget node_cap\n";
    return 2;
  }
  unsigned l=std::stoul(argv[1]),nmax=std::stoul(argv[2]),rmax=std::stoul(argv[3]);
  size_t cap=std::stoull(argv[4]);
  if (l<2||l>10000||nmax<1||nmax>60||rmax>60||nmax+rmax>60||cap<1) return 2;
  std::cout<<"lambda "<<l<<" denominator "<<str(Q)<<" scale (lambda/2)^number_of_seeds\n";
  Work w(l,rmax,cap);
  for (unsigned r=0;r<=rmax;++r) {
    std::vector<I> result;
    try {
      for (unsigned n=0;n<=nmax;++n)
        result.push_back(w.run((U64(1)<<n)-1,int(r)));
    } catch (const std::runtime_error &e) {
      std::cerr<<"stopped at budget "<<r<<", states "<<w.count<<": "<<e.what()<<"\n";
      return 3;
    }
    std::cout<<"budget "<<r<<" states "<<w.count<<"\n";
    for (unsigned n=0;n<=nmax;++n)
      std::cout<<n<<" "<<str(result[n].lo)<<" "<<str(result[n].hi)<<"\n";
    std::cout.flush();
  }
}
