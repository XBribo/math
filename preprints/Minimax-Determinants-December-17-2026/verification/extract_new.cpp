#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <vector>

using I=__int128_t;
std::string dec(I x){std::string out;while(x){out.push_back('0'+x%10);x/=10;}std::reverse(out.begin(),out.end());return out.empty()?"0":out;}
using J=__int128_t;
using V=long long;
int main(){
 using P=std::array<int,4>;std::vector<P> perms; P z={0,1,2,3};
 do{perms.push_back(z);}while(std::next_permutation(z.begin(),z.end()));
 using O=std::array<int,16>;std::vector<O> ops;
 for(const auto&r:perms)for(const auto&c:perms)for(int t=0;t<2;t++){O o;for(int j=0;j<16;j++)o[j]=4*r[t?j%4:j/4]+c[t?j/4:j%4];ops.push_back(o);}
 const V K=1ll<<30;
 std::array<V,9> x;for(auto&a:x)if(!(std::cin>>a)||a< -K||a>K)return 1;std::sort(x.begin(),x.end());
 std::bitset<65536> seen;int reps=0;uint64_t tests=0;I best=I(1)<<126;
 for(unsigned mask=0;mask<65536;mask++){
  if(seen[mask]||__builtin_popcount(mask)!=9)continue;
  std::array<int,9> places;int e=0;for(int j=0;j<16;j++)if(mask>>j&1)places[e++]=j;
  for(const auto&o:ops){unsigned n=0;for(int j:places)n|=1u<<o[j];seen.set(n);}
  ++reps;auto values=x;O unused;
  do {
   std::array<V,16> a; a.fill(K);
   for(int j=0;j<9;j++)a[places[j]]=values[j];
   auto minor=[&](int p,int q,int i,int j){return J(a[4*p+i])*a[4*q+j]-J(a[4*p+j])*a[4*q+i];};
   I d=I(minor(0,1,0,1))*minor(2,3,2,3)-I(minor(0,1,0,2))*minor(2,3,1,3)
     +I(minor(0,1,0,3))*minor(2,3,1,2)+I(minor(0,1,1,2))*minor(2,3,0,3)
     -I(minor(0,1,1,3))*minor(2,3,0,2)+I(minor(0,1,2,3))*minor(2,3,0,1);
   if(d<0)d=-d;if(d<best)best=d;++tests;
   if(d < ((I(1)<<120)/1000000) * 28) {
    for(auto w:a)std::cout<<w<<" ";
    std::cout<<dec(d)<<"\n";
   }
  }while(std::next_permutation(values.begin(),values.end()));
 }
 std::cout<<reps<<" support representatives, "<<tests<<" exact determinants, minimum "<<dec(best)<<" / "<<dec(I(1)<<120)<<"\n";
 return best<=0;
}
