from itertools import permutations
from functools import reduce
from collections import Counter
import math
from fractions import Fraction as Q

K=2**30
nums=[-1071348053,-1004110972,-865920459,-628322541,-246994432,75254112,345884875,587238723,840322841]
act={}; n_kept=0; n_summary=0
for line in open('near-new.txt'):
 w=line.split()
 if len(w)!=17:
  assert w[:5]==['26','support','representatives,','9434880','exact'], w
  n_summary+=1
  continue
 n_kept+=1
 z=[nums.index(int(a)) if int(a)!=K else 9 for a in w[:16]]
 P=Counter()
 for p in permutations(range(4)):
  m=tuple(sorted(z[4*i+p[i]] for i in range(4) if z[4*i+p[i]]<9))
  s=(-1)**sum(p[j]>p[k] for j in range(4) for k in range(j+1,4))
  P[m]+=s
 P={m:v for m,v in P.items() if v}
 assert P
 if sum(v*math.prod(nums[j] for j in m)*K**(4-len(m)) for m,v in P.items())<0:P={m:-v for m,v in P.items()}
 D=sum(v*math.prod(nums[j] for j in m)*K**(4-len(m)) for m,v in P.items())
 assert D==int(w[-1])
 act[tuple(sorted(P.items()))]=(z,D)
assert (n_kept,n_summary,len(act))==(57,1,20)
ks=sorted(act,key=lambda k:act[k][1])
P=list(map(dict,ks))
print('near unique',len(P),flush=True)
def polyn(P,x):
 return sum(v*math.prod(x[j] for j in m) for m,v in P.items())
def F(*y):
 return [polyn(p,y)-y[-1] for p in P[:10]]
def grad(P,x):
 return [sum(v*math.prod(x[k] for k in m if k!=i) for m,v in P.items() if i in m) for i in range(9)]
c=list(map(Q,['-0.99777062715878002700273282101424299134082054367', '-0.93515121531620892946218947965312925862738044319', '-0.80645127165900531830921568563608221891108818254', '-0.58517096670354519694048107656904524988340839660', '-0.23003149056068934551722020961265484761211172639', '0.070085853695834740734790291237539305310214665113', '0.32213039193924046112018422002113769168158188631', '0.54690867969663483307621413723450939975643260445', '0.78261163216588541911337797182312944538604330833', '0.000021000407657953508986263041929759535860368996415']))
r=Q(1,10**35)
print('centers',*[str(a) for a in c])
assert max(abs(c[i]-Q(nums[i],K)) for i in range(9))+r < Q(1,10**8)
C=[grad(p,c)+[-1] for p in P[:10]]
def inverse(C):
 n=len(C)
 A=[[Q(v) for v in row]+[Q(i==j) for j in range(n)] for i,row in enumerate(C)]
 for i in range(n):
  k=next(k for k in range(i,n) if A[k][i]!=0)
  A[i],A[k]=A[k],A[i]
  A[i]=[v/A[i][i] for v in A[i]]
  for k in range(n):
   if k==i:continue
   A[k]=[u-A[k][i]*v for u,v in zip(A[k],A[i])]
 return [row[n:] for row in A]
B=inverse(C)
b=max(sum(abs(a) for a in row) for row in B)
q=b*144*r
err=max(abs(sum(a*v for a,v in zip(row,F(*c)))) for row in B)
assert b<Q(2534,1000) and q<Q(37,10**34)
assert err<Q(1,10**45) and err<(1-q)*r
assert all(abs(v)+r<1 for v in c[:9])
assert c[9]>r
eta=(b*q)/(1-q)
assert all(-u>eta+Q(858,10**5) for u in B[-1])
anchor_radius=max(abs(c[i]-Q(nums[i],K)) for i in range(9))+r
assert anchor_radius<Q(1,10**9)
far_gap=Q(28,10**6)-Q(28,K**4)-72*anchor_radius-c[9]-r
assert far_gap>Q(69,10**7)
for p in P[:10]:
 assert abs(polyn(p,c)-c[9])<Q(1,10**35)
for p in P[10:]:
 assert polyn(p,c)-72*r>c[9]+r+Q(84,10**9)
print('anchor_radius, contraction residual, far gap:',float(anchor_radius),float(err),float(far_gap))
print('condition numbers',float(b),float(q),'min weight',float(min(-u for u in B[-1])))
print('t interval lower:',float(c[9]-r),'(exact t interval endpoints follow)')
print(c[9]-r,c[9]+r)
print('near inactive min gap ',float(min(polyn(p,c) for p in P[10:])-c[9]))
print('active arrangements')
for k in ks[:10]: print(''.join(map(str,act[k][0])))
