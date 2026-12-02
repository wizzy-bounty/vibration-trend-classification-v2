import json,os,math
from statistics import median as M
I=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
os.makedirs(O,exist_ok=True)
Z='insufficient_data'
def sse(P,a,b):
 S=P[0][b]-P[0][a];Q=P[1][b]-P[1][a];m=b-a;return Q-S*S/m
def solve(t,v):
 n=len(t);s=sorted(v);thr=None;br=1.5
 for i in range(1,n):
  r=s[i]/s[i-1]
  if r>=br and i<=.75*n and M(s[:i])<=.3*M(s[i:]):thr=(s[i-1]+s[i])/2;br=r
 A=[(x,y) for x,y in zip(t,v) if thr is None or y>thr]
 if len(A)<15 or A[-1][0]-A[0][0]<14:return Z,None
 S=[]
 for j,(x,y) in enumerate(A):
  nb=[A[k][1] for k in (j-2,j-1,j+1,j+2) if 0<=k<len(A)]
  if nb and y>3*M(nb):continue
  S.append((x,y))
 t=[x for x,_ in S];y=[math.log(z) for _,z in S];m=len(y)
 if m<13:return Z,None
 P=[[0.],[0.]]
 for b in y:P[0].append(P[0][-1]+b);P[1].append(P[1][-1]+b*b)
 bi,bd=-1,-9
 for i in range(6,m-6):
  if t[i-1]-t[0]<10 or t[-1]-t[i]<14:continue
  d=(P[0][m]-P[0][i])/(m-i)-P[0][i]/i
  if d>bd:bd,bi=d,i
 def C():
  for k in (2,3,4,5):
   if m-k<6:continue
   pre=M(y[:-k]);tl=M(y[-k:])
   if tl-pre>=.3 and all(z>pre+.15 for z in y[-k:]) and t[-1]-(t[-k-1]+t[-k])/2<7:
    if any(M(y[j:j+5])>=tl-.1 for j in range(0,m-k-4)):continue
    return True
  return False
 if bi<0:return (Z,None) if C() else ('no_change',None)
 pre=M(y[:bi]);post=y[bi:];L=len(post)
 p1=M(post[:L//3]);p2=M(post[L//3:2*L//3]);p3=M(post[2*L//3:])
 peak=max(p1,p2);de=p3-pre;dp=peak-pre;lab=None
 if dp>=.28 and p3<=pre+.5*dp and peak-p3>=.18:lab='spike_recovery'
 elif p3-p1>=.16 and de>=.28:lab='sustained_rise'
 elif de>=.16:lab='step_stable'
 if lab is None:return (Z,None) if C() else ('no_change',None)
 if lab=='sustained_rise':
  th=pre+max(.07,.06*de);bo=bi
  for i in range(6,m-4):
   if M(y[i:i+5])>th and M(y[i:i+12])>pre+.07:bo=i;break
  return lab,(t[bo-1]+t[bo])/2
 lo=max(6,bi-40);hi=min(m-7,bi+10);bo,bs=bi,1e99;r0=bi+2*L//3
 for i in range(lo,hi+1):
  if t[i-1]-t[0]<8:continue
  c=sse(P,0,i)+(sse(P,i,r0) if lab=='spike_recovery' else sse(P,i,m))
  if c<bs:bs,bo=c,i
 dd=dp if lab=='spike_recovery' else de
 for _ in range(30):
  if bo>6 and M(y[bo-3:bo])>pre+.4*dd:bo-=1
  else:break
 return lab,(t[bo-1]+t[bo])/2
for f in os.listdir(I):
 if f.endswith('.in'):
  d=json.load(open(I+'/'+f));lab,on=solve(d['timestamps'],d['values'])
  open(O+'/'+f[:-3]+'.out','w').write(json.dumps({'label':lab,'onset_time':on})+'\n')
