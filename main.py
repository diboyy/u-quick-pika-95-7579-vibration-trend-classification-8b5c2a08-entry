import json,os,statistics as S,math
M=S.median;G=math.log10;U="insufficient_data";N="no_change";P="spike_recovery";R="sustained_rise";Q="step_stable"
def main():
 I=os.environ.get("MAKEFUN_INPUT_DIR","/input");O=os.environ.get("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=True)
 for f in os.listdir(I):
  if f.endswith(".in"):
   d=json.load(open(os.path.join(I,f)));a,b=solve(d["timestamps"],d["values"])
   open(os.path.join(O,f[:-3]+".out"),"w").write(json.dumps({"label":a,"onset_time":b})+"\n")
def solve(t,v):
 y=[G(x) for x in v];n=len(t);s=sorted(y);gi,g=-1,0
 for i in range(n-1):
  if s[i+1]-s[i]>g:g,gi=s[i+1]-s[i],i
 a=list(range(n))
 if g>=.15:
  h=(s[gi]+s[gi+1])/2;lo=[i for i in range(n) if y[i]<=h];hi=[i for i in range(n) if y[i]>h]
  r=10**(M([y[i] for i in lo])-M([y[i] for i in hi]))
  c=sum(1 for i in lo if any(y[k]>h for k in range(i)) and any(y[k]>h for k in range(i+1,n)))
  if(g>=.25 and r<.15)or(r<.4 and c>=3):a=hi
 A=[t[i] for i in a];B=[y[i] for i in a]
 if len(A)<15 or A[-1]-A[0]<14:return U,None
 k=[]
 for i in range(len(A)):
  q=[B[j] for j in range(max(0,i-3),min(len(A),i+4)) if j!=i];u=M(q) if q else 0;d=M([abs(x-u) for x in q]) if q else 0
  if not(q and abs(B[i]-u)>.35 and d<.15):k.append(i)
 T=[A[i] for i in k];Y=[B[i] for i in k]
 if len(T)<15:T,Y=A,B
 L=len(T);m=[M(Y[max(0,i-1):min(L,i+2)]) for i in range(L)]
 e=M(Y[:max(3,L//5)]);D=max(.05,3*(M([abs(x-z) for x,z in zip(Y,m)]) or .02));f=M(Y[-max(3,L//5):])
 p=None
 for j in range(L):
  if j<6 or L-j<7 or T[j-1]-T[0]<10 or T[-1]-T[j]<14:continue
  p1=M(Y[:j]);p7=M(Y[j:j+7]);q=sorted(Y[:j]);w=q[int(.75*(len(q)-1))]
  if p7-w<D:continue
  k14=max(m[j:j+14]) if j+14<=L else max(m[j:]);e14=sum(1 for x in Y[j:j+14] if x>=p1+D)
  if k14-p1>=.12 and e14>=5 and f-p1<.06:p=(j,p1,p7,w);break
  if f-p1>=D*.5:
   W=[i for i in range(j,L) if T[i]<T[j]+28] or list(range(j,min(L,j+10)))
   if len(W)<10:W=list(range(j,min(L,j+10)))
   if M([m[i] for i in W])>=w+D*.5 and sum(1 for i in W if m[i]<p1+D*.4)<=max(1,len(W)//6):p=(j,p1,p7,w);break
 if p:
  j,p1,p7,w=p;pk=max(m[j:]);el=sum(1 for x in Y[j:] if x>=p1+D)
  if pk-p1>=.12 and el>=5 and(pk-f)/(pk-p1)>=.5:
   h=p1+(pk-p1)/2;o=T[j]
   for i in range(j,L):
    if m[i]>=h:o=T[i];break
   return P,float(o)
  X=T[j:];Z=m[j:];u=len(X)-int(.6*len(X));X,Z=X[u:],Z[u:]
  mx=sum(X)/len(X);my=sum(Z)/len(Z);dn=sum((a-mx)**2 for a in X)
  sl=sum((a-mx)*(b-my) for a,b in zip(X,Z))/dn if dn else 0
  if sl*(T[-1]-X[0])>=.06:
   h=w+D;o=T[j]
   for i in range(j,L):
    if m[i]>=h and(i+1>=L or m[i+1]>=h):o=T[i];break
   if sl>.0015:
    fx=[T[i] for i in range(j,min(L,j+10)) if T[i]<T[j]+14];fy=[m[i] for i in range(j,min(L,j+10)) if T[i]<T[j]+14]
    if len(fx)>=3:
     ax=sum(fx)/len(fx);ay=sum(fy)/len(fy);fd=sum((a-ax)**2 for a in fx);fs=sum((a-ax)*(b-ay) for a,b in zip(fx,fy))/fd if fd else 0
     if fs>.0015:
      z=(w-(ay-fs*ax))/fs
      if T[j]-z>4 and z>=T[j]-21:o=z
   return R,float(o)
  h=(w+p7)/2;o=T[j]
  for i in range(j,L):
   if m[i]>=h:o=T[i];break
  return Q,float(o)
 if f-e>=D:
  la=[i for i in range(L) if T[i]>=T[-1]-28]
  if M([m[i] for i in la])>=e+D and sum(1 for i in la if m[i]<e+D*.4)<=max(1,len(la)//6):
   h=e+D/2;o=None
   for i in range(L):
    if m[i]>=h and(i+1>=L or m[i+1]>=h):o=T[i];break
   if o is not None:return R,float(o)
 z=[]
 for i in range(L-1,-1,-1):
  if Y[i]>=e+D:z.append(i)
  else:break
 if 2<=len(z)<=5 and z[-1]>=1 and T[-1]-(T[z[-1]-1]+T[z[-1]])/2<7:return U,None
 if abs(f-e)<.06:
  pk=max(m)
  if pk-e>=.12:
   pi=m.index(pk);sg=[i for i in range(L) if abs(T[i]-T[pi])<=7 and Y[i]>=e+D]
   if len(sg)>=5 and T[sg[-1]]-T[sg[0]]>=2 and pi<L-2:
    h=e+(pk-e)/2;o=T[pi]
    for i in range(pi+1):
     if m[i]>=h:o=T[i];break
    return P,float(o)
 return N,None
if __name__=="__main__":main()
