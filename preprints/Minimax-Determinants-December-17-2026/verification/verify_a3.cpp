#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using Int=long long;
using Wide=__int128;
using P=std::array<int,9>;
using Box=std::array<std::array<Int,2>,9>;
constexpr Int U=1ll<<24;
Int numerator=18591384905ll,denominator=100000000000ll;
std::vector<P> patterns;
FILE* input;
uint64_t total=0, detLeaves=0, localLeaves=0;
[[noreturn]] void stop(const char* why) { std::fprintf(stderr,"invalid certificate: %s\n",why);std::exit(2); }
bool inBasin(const Box& v){
  const Int base=1000000000, rad=3290000;
  const Int center[]={195520068,-248885944,-479984125,-898326461};
  for(int j=1;j<=4;j++) if(v[j][0]*100000<99671*U)return false;
  for(int j=0;j<4;j++)
    if(Wide(v[j+5][0])*base<Wide(center[j]-rad)*U
       ||Wide(v[j+5][1])*base>Wide(center[j]+rad)*U)return false;
  return true;
}
void verifyLeaf(const Box& v,const P& p,Wide limit){
  for(unsigned corner=0;corner<256;corner++){
    Int a[9];
    for(int j=0;j<9;j++) {
      int k=p[j];
      a[j]=v[k][k==0?0:((corner>>(k-1))&1)];
    }
    Wide positive=Wide(a[0])*a[4]*a[8]+Wide(a[1])*a[5]*a[6]+Wide(a[2])*a[3]*a[7];
    Wide negative=Wide(a[2])*a[4]*a[6]+Wide(a[1])*a[3]*a[8]+Wide(a[0])*a[5]*a[7];
    if(positive-negative>limit||negative-positive>limit)stop("wrong determinant witness");
  }
}
void visit(const Box& b,Wide limit,int depth){
  if(++total>30000000||depth>250)stop("resource bound");
  int lo=fgetc(input),hi=fgetc(input);if(lo==EOF||hi==EOF)stop("early EOF");
  const unsigned tag=unsigned(lo)|(unsigned(hi)<<8);
  if(tag<patterns.size()){++detLeaves;verifyLeaf(b,patterns[tag],limit);return;}
  if(tag==65534){++localLeaves;if(!inBasin(b))stop("unjustified basin mark");return;}
  if(tag!=65535)stop("unknown node tag");
  int first=1;
  for(int i=2;i<=8;i++)if(b[i][1]-b[i][0]>b[first][1]-b[first][0])first=i;
  if(b[first][1]-b[first][0]<2)stop("unsplittable node");
  int end=first;
  while(end<9&&b[end]==b[first])++end;
  const Int center=(b[first][1]+b[first][0])/2;
  for(int len=0;len<=end-first;len++){
    Box child=b;
    for(int k=first;k<end;k++)child[k][k-first<len?0:1]=center;
    visit(child,limit,depth+1);
  }
}
int main(int argc,char**argv){
  if(argc!=2)stop("expected one tree path");
  input=fopen(argv[1],"rb");if(!input)stop("missing tree");
  P p={0,1,2,3,4,5,6,7,8};
  do{
    if(p[3]<p[6]&&p[1]<p[2]&&p[1]<p[3])patterns.push_back(p);
  }while(std::next_permutation(p.begin()+1,p.end()));
  Box b;for(auto& bounds:b)bounds={-U,U};b[0]={U,U};
  visit(b,Wide(numerator)*U*U*U/denominator,0);
  if(fgetc(input)!=EOF||ferror(input))stop("trailing bytes or read failure");
  printf("verified: %llu nodes, %llu determinant leaves, %llu local leaves\n",
      (unsigned long long)total,(unsigned long long)detLeaves,(unsigned long long)localLeaves);
}
