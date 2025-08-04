def nsd (p,q):
## nejvetsi spolecny delitel p,q
  [q,p]=sorted([p,q])
  while q!=0:
    r=p%q
    p=q
    q=r
  return(p)

def pokrat (p,q):
## pokrati zlomek p/q
  if p*q>=0:
    p=abs(p)
  else:
    p=-abs(p)
  q=abs(q)
  d=nsd(abs(p),q)
  return([p/d,q/d])

def ruzne (y,n):
## test zda aspon jedno cislo y[0],y[1],...,y[n-1]>0 je ruzne
## zarazka y[n]=0
  p=y[0]
  j=1
  while y[j]==p:
    j+=1
  return(j<n)

def nsn (x,n):
## nejmensi spolecny nasobek cisel x[0],x[1],...,x[n-1]
  y=[]
  for i in range(0,n):
    y.append(x[i])
## zarazka
  y.append(0)
  while ruzne(y,n):
    jm=0
    min=y[0]
    for j in range(1,n):
      if min>y[j]:
        jm=j
        min=y[j]
    y[jm]+=x[jm]
  return(y[1])

def gauss (a,q,m,n):
## pomoci Gaussovy metody najde jedno racionalni reseni "x/xq" homogenni 
## soustavy linearnich rovnic s racionalni matici "a/q" typu m x n,
## ve kterem volne promenne = 1

  r=min([m,n])
  k=0
  jp=-1
  jpv=[]
  nula=False
  while not nula and k<r:
    nula=True
    while nula and jp<n-1:
      jp+=1
      ip=k-1
      while nula and ip<m-1:
        ip+=1
        nula=a[ip][jp]==0
    if not nula:
      if ip!=k:
        for j in range(jp,n):
          pom=a[k][j]
          a[k][j]=a[ip][j]
          a[ip][j]=pom
          pom=q[k][j]
          q[k][j]=q[ip][j]
          q[ip][j]=pom
## nenulovy pivot
      jpv.append(jp)
      dela=a[k][jp]
      delq=q[k][jp]
      for j in range(jp+1,n):
        a[k][j]*=delq
        q[k][j]*=dela
        [a[k][j],q[k][j]]=pokrat(a[k][j],q[k][j])
      for i in range(ip+1,m):
        nas=a[i][jp]
        nasq=q[i][jp]
        if nas!=0:
          for j in range(jp+1,n):
            qq=nasq*q[k][j]
            a[i][j]=a[i][j]*qq-nas*a[k][j]*q[i][j]
            q[i][j]*=qq
            [a[i][j],q[i][j]]=pokrat(a[i][j],q[i][j])
    k+=1

## zpetny chod
## volne promenne = 1
  x=n*[1]
  xq=n*[1]
  for i in range(k-1,-1,-1):
    jp=jpv[i]
    x[jp]=0
    for j in range(jp+1,n):
      qq=q[i][j]*xq[j];
      x[jp]=x[jp]*qq-a[i][j]*x[j]*xq[jp]
      xq[jp]*=qq
      [x[jp],xq[jp]]=pokrat(x[jp],xq[jp])
  return([x,xq])

print("")
print("Zadejte chemickou rovnici")
print("(napr. K2Cr2O7+KI+H2SO4-K2SO4+Cr2(SO4)3+I2+H2O):")
e=raw_input("")
e+="#"
a=[]
s=[]
p=[]
k=0 
## m pocet prvku
m=0
## n pocet sloucenin
n=1
## zs index zacatku slouceniny
zs=0
f=1
zn=1
z=e[k]
while z!="#":
  if z>="A" and z<="Z":
    z1=e[k+1]
    if z1>="a" and z1<="z":
      k1=k+1
    else:
      k1=k
    np=e[k:k1+1]
    k=k1
    if not np in p:
      p.append(np)
      m+=1
      a.append(n*[0])
    i=p.index(np)
    if e[k+1]>="2" and e[k+1]<="8":
      k+=1
      c=int(e[k])
    else:
      c=1
    a[i][n-1]+=zn*f*c
  elif z=="+" or z=="-":
    s.append(e[zs:k])
    n+=1
    zs=k+1
    for i in range(0,m):
      a[i].append(0)
    if z=="-":
      zn=-1
## n1 index prvni slouceniny na prave strane
      n1=n-1 
  elif z=="(":
    k1=e.index(")")+1
    f=int(e[k1])
  elif z==")":
    f=1
    k+=1
  else:
    pass
  k+=1
  z=e[k]
s.append(e[zs:k])

q=[]
for i in range(0,m):
  q.append(n*[1])

[x,xq]=gauss(a,q,m,n)

kladne=True;
for j in range(0,n):
  kladne=kladne and x[j]>0
if kladne:
  print("")
  print("vycislena rovnice:")
  nas=nsn(xq,n)
  e=""
  for j in range(0,n):
    x[j]*=nas/xq[j]
    if j>0:
      if j==n1:
        e+="-"
      else:
        e+="+"
    if x[j]>1:
      e+=str(x[j])
    e+=s[j]
  print(e)
  print("")
else:
  print("nekladne reseni")  
  for j in range(0,n):
    print("x_",j+1," = ",x[j],"/",xq[j])
