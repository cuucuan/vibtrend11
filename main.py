import json,os
def q(a,p):
 s=sorted(a);return s[min(len(s)-1,max(0,int(p*len(s))))]
def md(a):
 s=sorted(a);n=len(s);return s[n//2]if n%2 else(s[n//2-1]+s[n//2])/2
def P(d,p):return d*d if p==2 else d*(d**.5)if p==1.5 else d
def f(t,v):
 n=len(t);s=sorted(v);th=.3*md(v);bg=2.5
 for i in range(max(1,int(.05*n)),min(n-1,int(.95*n))):
  if s[i]>0 and s[i+1]/s[i]>bg and n-1-i>=8 and i>=7:bg=s[i+1]/s[i];th=(s[i]*s[i+1])**.5
 A=[(t[i],v[i])for i in range(n)if v[i]>=th]
 if len(A)<15 or A[-1][0]-A[0][0]<14:return'insufficient_data',None
 T=[a[0]for a in A];V=[a[1]for a in A];m=len(T);S=T[-1]-T[0]
 nb=max(12,min(30,int(S/3)));w=S/nb;G=[[]for _ in range(nb)]
 for i in range(m):G[min(nb-1,int((T[i]-T[0])/w))].append(V[i])
 B=[k for k in range(nb)if G[k]];bt=[T[0]+(k+.5)*w for k in B]
 Gs=[sorted(g)for g in G];Y=[md(Gs[k])for k in B];K=len(B)
 E=[q([x for j in range(max(0,B[i]-3),min(nb,B[i]+4))for x in Gs[j]],.25)for i in range(K)]
 b0=min(q(E,.3),md(E[:4]));by=q(Y,.25)
 sm=[md(V[max(0,i-2):i+3])for i in range(m)]
 def onset(i0,hi=None,rg=22):
  hi=K if hi is None else hi;c0=i0
  pre=md(Y[max(0,c0-10):c0])if c0 else by
  r=next((x for x in range(m)if T[x]>=bt[c0]-3*w and sm[x]>1.18*pre and md(sm[x:x+8])>1.14*pre),m-1)
  k=r-1
  while k>0 and sm[k]>1.09*pre and sm[k]<=sm[k+1]+.05*pre:k-=1
  on0=(T[k]+T[k+1])/2
  lo=next((x for x in range(K)if bt[x]>=on0-24),0);hh=hi
  pe=md(Y[lo:c0])if c0>lo else pre;post=md(Y[c0:hh])if c0<hh else pe
  es=sum((6 if bt[x]<on0+6 else 1)*(Y[x]-(pe if bt[x]<on0 else post))**2 for x in range(lo,hh))
  R0=next((x for x in range(m)if T[x]>=on0-28),0);R1=next((x for x in range(m)if T[x]>on0+15),m)
  RR=list(range(R0,R1,max(1,(R1-R0)//700)))
  def he(tau):
   D=[(T[x]-tau,sm[x])for x in RR if T[x]>tau-6];out=[]
   for pw in(0,1,1.5,2):
    p1=pw or 1;num=den=0
    for d,s in D:
     if d>0:
      dp=P(d,p1);num+=dp*(s-pe);den+=dp*dp
    sl=max(0,num/den)if den else 0;num=den=0
    for x in range(lo,hh):
     d=bt[x]-tau
     if d>0:
      dp=P(d,p1);num+=dp*(Y[x]-pe);den+=dp*dp
    sf=max(0,num/den)if den else 0;ef=eo=0
    for x in range(lo,hh):
     d=bt[x]-tau;dp=P(d,p1)
     ef+=(6 if bt[x]<on0+6 else 1)*(Y[x]-(pe if d<=0 else pe+min(sf*dp,post-pe)if pw==0 else pe+sf*dp))**2
    for d,s in D:
     dp=P(d,p1)
     eo+=(s-(pe if d<=0 else pe+min(sl*dp,post-pe)if pw==0 else pe+sl*dp))**2
    out.append((ef,eo))
   return out
  eo0=min(e for f2,e in he(on0));cand=[];tau=max(on0-rg,bt[min(K-1,lo+1)]-w/2)
  while tau<on0:
   j=next((x for x in range(lo,hh)if bt[x]>tau),hh);mj=md(Y[j:j+3])
   if mj<pe+.4*(post-pe)or md(Y[j+3:j+6]or Y[j:j+3])>=mj-.02*pe:
    for pw,(ef,eo)in enumerate(he(tau)):
     if eo<.9*eo0 and ef<1.05*es:cand.append((eo,tau,pw))
   tau+=2
  if not cand:return on0
  em=min(c[0]for c in cand);q2=[c for c in cand if c[2]==3 and c[0]<=1.3*em]
  return min(q2)[1]if q2 else min(cand)[1]
 def conf(on):
  pre=[x for x in T if x<on];post=[x for x in T if x>=on-1]
  return len(pre)>=6 and pre and pre[-1]-pre[0]>=9 and len(post)>=7 and T[-1]-on>=13
 dep=-1;don=None;i=1
 while i<K and dep<0:
  if E[i]>1.1*b0 and md(E[i:i+3])>1.08*b0 and sum(1 for x in E[i:]if x>1.08*b0)/len(E[i:])>=.65:
   bp=q(E[max(0,i-12):i],.35)
   if E[i]>1.1*bp and md(E[-3:])>1.15*bp:
    on=onset(i)
    for att in range(2):
     oi=next((k for k in range(K)if bt[k]>=on),K-1);run=bad=0
     for x in E[oi+2:]:
      run=run+1 if x<=1.08*bp else 0;bad=max(bad,run)
     bp2=md(E[max(0,oi-8):oi])if oi else bp
     if conf(on) and bad<2 and md(E[-3:])>1.14*bp2:dep=i;don=on;break
     on=onset(i,None,0)
    i+=2
  i+=1
 top3=md(sorted(Y)[-3:]);R=(md(Y[-3:])-by)/max(1e-9,top3-by)
 eps=[];i=0
 while i<K:
  if Y[i]>1.16*by:
   j=i
   while j+1<K and Y[j+1]>1.1*by:j+=1
   eps.append((i,j,max(Y[i:j+1])));i=j+1
  else:i+=1
 spk=None
 for e0 in sorted(eps,key=lambda e:-e[2]):
  s0,e1,pk=e0;others=[e[2]for e in eps if e is not e0]
  if others and pk-by<1.5*(max(others)-by):continue
  if R>=.48 or pk<1.25*by:continue
  pi=s0+Y[s0:e1+1].index(pk);hh=by+.5*(pk-by);e1=pi
  while e1+1<K and Y[e1+1]>hh:e1+=1
  if K-1-e1<2:continue
  bp=md(Y[max(0,s0-8):s0])if s0 else by;bpE=md(E[max(0,s0-8):s0])if s0 else b0
  if pk<1.25*bp or (md(E[-3:])-bpE)/max(1e-9,pk-bp)>=.32:continue
  elv=[x for x in range(m)if bt[s0]-w<=T[x]<=bt[e1]+w and V[x]>1.15*by]
  run=span=0;cur=[]
  for x in elv:
   if cur and x-cur[-1]>2:cur=[]
   cur.append(x)
   if len(cur)>run:run=len(cur);span=T[cur[-1]]-T[cur[0]]
  if run<3 or span<2:continue
  r0=elv[0];pkv=max(V[x]for x in elv)
  if r0>0 and r0+2<m and T[r0]-T[r0-1]>4 and V[r0]>=.9*pkv and V[r0+1]<V[r0]*.92 and V[r0+2]<V[r0]*.8:continue
  on=onset(s0,min(K,e1+3),6)
  if conf(on):spk=on;break
 if spk is not None:return'spike_recovery',spk
 if dep>=0:
  ps=[(bt[k],Y[k])for k in range(K)if bt[k]>=don]
  e1=md([x[1]for x in ps if don+.35*(ps[-1][0]-don)<=x[0]<=don+.6*(ps[-1][0]-don)]or[ps[0][1]]);e2=md([x[1]for x in ps[-3:]])
  bp=md([Y[k]for k in range(K)if bt[k]<don][-10:]or[by])
  return('sustained_rise'if e2>e1*1.06 and e2-e1>.4*(e1-bp)else'step_stable'),don
 j=m-1
 while j>0 and sm[j]>1.12*by:j-=1
 if j<m-1:
  el=[i for i in range(j+1,m)if V[i]>1.18*by and not(V[i-1]<=1.18*by and(i+1>=m or V[i+1]<=1.18*by))]
  tb=int((T[j]-T[0])/w)
  if 2<=len(el)<=5 and md([V[i]for i in el])>1.2*by and V[-1]>=.88*max(V[i]for i in el if V[i]<3*by):
   if T[-1]-(T[j]+T[el[0]])/2<9.5 and not any(Y[k]>1.15*by and Y[k+1]>1.15*by for k in range(max(0,tb-1))):
    return'insufficient_data',None
 return'no_change',None
if __name__=='__main__':
 I=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 os.makedirs(O,exist_ok=True)
 for fn in os.listdir(I):
  if fn.endswith('.in'):
   d=json.load(open(I+'/'+fn));lab,on=f(d['timestamps'],d['values'])
   json.dump({'label':lab,'onset_time':on},open(O+'/'+fn[:-3]+'.out','w'))
