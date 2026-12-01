import json as j,os,statistics as s,math
M=s.median;E=os.environ.get
U="insufficient_data";N="no_change";P="spike_recovery";R="sustained_rise";Q="step_stable"
def f(t,v):
 y=[math.log10(x) for x in v];n=len(t);d=sorted(y);g,k=max((d[i+1]-d[i],i) for i in range(n-1));a=list(range(n))
 if g>=.15:
  h=(d[k]+d[k+1])/2;u=[i for i in range(n) if y[i]<=h];o=[i for i in range(n) if y[i]>h]
  r=10**(M([y[i] for i in u])-M([y[i] for i in o]));c=sum(1 for i in u if min(o)<i<max(o))
  if len(o)>=5 and len(o)*10>=n and((g>=.25 and r<.15)or(r<.4 and c>=3)):a=o
 A=[t[i] for i in a];B=[y[i] for i in a]
 if len(A)<15 or A[-1]-A[0]<14:return U,None
 L=len(A);K=[]
 for i in range(L):
  q=B[max(0,i-3):i]+B[i+1:i+4];u=M(q)
  if abs(B[i]-u)<=.35 or M([abs(x-u) for x in q])>=.15:K.append(i)
 T=[A[i] for i in K];Y=[B[i] for i in K]
 if len(T)<15:T,Y=A,B
 L=len(T);m=[M(Y[max(0,i-1):i+2]) for i in range(L)]
 H=max(3,L//5);e=M(Y[:H]);D=max(.05,3*(M([abs(x-z) for x,z in zip(Y,m)]) or .02));F=M(Y[-H:])
 p=None
 for j in range(L):
  if j<6 or L-j<7 or T[j-1]-T[0]<10 or T[-1]-T[j]<14:continue
  b=M(Y[:j]);z=M(Y[j:j+7]);q=sorted(Y[:j]);w=q[int(.75*(len(q)-1))]
  if z-w<D:continue
  K=max(m[j:j+14]) if j+14<=L else max(m[j:]);e1=sum(1 for x in Y[j:j+14] if x>=b+D)
  if K-b>=.12 and e1>=5 and F-b<.06:p=(j,b,z,w);break
  if M(m[j:])>=w+D*.5:p=(j,b,z,w);break
 if p:
  j,b,z,w=p;K=max(m[j:]);e1=sum(1 for x in Y[j:] if x>=b+D)
  if K-b>=.12 and e1>=5 and(K-F)/(K-b)>=.5:
   h=b+(K-b)/2;o=T[j]
   for i in range(j,L):
    if m[i]>=h:o=T[i];break
   return P,o
  X=T[j:];Z=m[j:];u=len(X)-int(.6*len(X));X,Z=X[u:],Z[u:];k=len(X)//2
  if (sum(Z[k:])/(len(Z)-k)-sum(Z[:k])/k)/(sum(X[k:])/(len(X)-k)-sum(X[:k])/k)*(T[-1]-X[0])>=.06:
   h=w+D;o=T[j]
   for i in range(j,L):
    if m[i]>=h and(i+1>=L or m[i+1]>=h):o=T[i];break
   return R,o
  h=(w+z)/2;o=T[j]
  for i in range(j,L):
   if m[i]>=h:o=T[i];break
  return Q,o
 z=[]
 for i in range(L-1,-1,-1):
  if Y[i]>=e+D:z.append(i)
  else:break
 if 2<=len(z)<=5 and z[-1]>=1 and T[-1]-(T[z[-1]-1]+T[z[-1]])/2<7:
  q=sorted(Y[:z[-1]]);w=q[int(.75*(len(q)-1))]
  if M(Y[z[-1]:])-w>=D:return U,None
 return N,None
def main():
 I=E("MAKEFUN_INPUT_DIR","/input");O=E("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=True)
 for d in os.listdir(I):
  if d[-3:]==".in":
   v=j.load(open(I+"/"+d));a,b=f(v["timestamps"],v["values"])
   open(O+"/"+d[:-3]+".out","w").write(j.dumps({"label":a,"onset_time":b}))
if __name__=="__main__":main()
