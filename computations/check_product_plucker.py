from itertools import combinations,combinations_with_replacement,product
from collections import defaultdict,Counter
from math import prod
from fractions import Fraction
P=101
TRIPLES=list(combinations(range(9),3)); INDEX={t:i for i,t in enumerate(TRIPLES)}
MONS=list(combinations_with_replacement(range(84),2))
def tupleadd(a,b):return tuple(x+y for x,y in zip(a,b))
def wt(t):return tuple(sum(i//3==j for i in t) for j in range(3))+tuple(sum(i%3==j for i in t) for j in range(3))
W=[wt(t) for t in TRIPLES]
MW={m:tupleadd(W[m[0]],W[m[1]]) for m in MONS}
def coord(t):
 if len(set(t))<3:return None,0
 inv=sum(t[i]>t[j] for i in range(3) for j in range(i+1,3))
 return INDEX[tuple(sorted(t))],(-1)**inv

def rref_rank(rows):
 piv={}
 for row in rows:
  row={i:v%P for i,v in row.items() if v%P}
  while row:
   k=min(row)
   if k not in piv:
    v=pow(row[k],-1,P);piv[k]={i:c*v%P for i,c in row.items()};break
   fac=row[k]
   for i,c in piv[k].items():
    val=(row.get(i,0)-fac*c)%P
    if val:row[i]=val
    elif i in row:del row[i]
 return len(piv)

def rref_rank_exact(rows):
 piv={}
 for original in rows:
  row={i:Fraction(v) for i,v in original.items() if v}
  while row:
   k=min(row)
   if k not in piv:
    v=row[k];piv[k]={i:c/v for i,c in row.items()};break
   fac=row[k]
   for i,c in piv[k].items():
    val=row.get(i,0)-fac*c
    if val:row[i]=val
    elif i in row:del row[i]
 return len(piv)

def character_partition(lam):
 out=Counter();size=sum(lam)
 for m1 in range(lam[1],lam[0]+1):
  for m2 in range(lam[2],lam[1]+1):
   for n in range(m2,m1+1):out[n,m1+m2-n,size-m1-m2]+=1
 return out

def decompose(char):
 char=Counter({k:v for k,v in char.items() if v});answer=[]
 while char:
  high=max(char);mult=char[high]
  assert mult>0 and high[0]>=high[1]>=high[2] and high[3]>=high[4]>=high[5],(high,mult)
  cp=character_partition(high[:3]);cq=character_partition(high[3:]);dim=sum(cp.values())*sum(cq.values())
  answer.append((high[:3],high[3:],mult,dim))
  for a,ca in cp.items():
   for b,cb in cq.items():
    k=a+b;char[k]-=mult*ca*cb
    assert char[k]>=0,(k,char[k])
    if not char[k]:del char[k]
 return answer

def main():
 rows=defaultdict(list)
 for I in combinations(range(9),2):
  for J in combinations(range(9),4):
   r={}
   for k,j in enumerate(J):
    a,sa=coord(I+(j,));b,sb=coord(J[:k]+J[k+1:])
    if not sa or not sb:continue
    m=tuple(sorted((a,b)));r[m]=r.get(m,0)+(-1)**k*sa*sb
   r={m:c for m,c in r.items() if c}
   if r:
    weights={MW[m] for m in r};assert len(weights)==1
    rows[next(iter(weights))].append(r)
 char={w:rref_rank_exact(rs) for w,rs in rows.items()}
 assert all(char[w]==rref_rank(rs) for w,rs in rows.items())
 assert sum(char.values())==1050
 print('Plucker quadrics rank over Q',sum(char.values()),'weight blocks',len(char))
 for a,b,m,d in decompose(char):print('partition',a,b,'SL3 types',(a[0]-a[1],a[1]-a[2]),(b[0]-b[1],b[1]-b[2]),'mult',m,'dim',d)
if __name__=='__main__':main()
