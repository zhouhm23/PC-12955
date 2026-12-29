from query import *
import numpy as np,io,sys,time
def bulk(t,n,method='GetVelocityGradient',spatial='FD8NoInt'):
 a=np.arange(n)*8*np.pi/n
 b=np.arange(n//2)*3*np.pi/(n//2)
 rg=np.random.default_rng(12955+int(round(t*100)))
 yrs=[127,191,255,383,511]
 coords=[]
 for yy in yrs:
  xx,zz=np.meshgrid(a,b)
  xx+=rg.random(xx.shape)*8*np.pi/n
  zz+=rg.random(zz.shape)*6*np.pi/n
  for dx in (0,4,8):
   for dz in (0,7,14):
    coords.append(np.column_stack((((xx+dx*8*np.pi/2048)%(8*np.pi)).ravel(),np.full(xx.size,yy/1000-1),((zz+dz*3*np.pi/1536)%(3*np.pi)).ravel())))
 buf=io.StringIO()
 np.savetxt(buf,np.vstack(coords),fmt='%.7f',delimiter=',')
 data=form(page)
 data.update(method=method,time=str(t),Button1='Upload File',outputformat='csvtxt',includeHeader='on')
 r=s.post(site,files={'fileup1':('points.csv',buf.getvalue(),'text/csv')},data=data,timeout=75)
 p=bs4.BeautifulSoup(r.content,'html.parser')
 print(r.status_code,p.get_text(' ',strip=True)[1810:2210],flush=True)
 if not p.select('select'):print(r.text[:250]);return
 data=form(p)
 assert data['method']==method
 if 'No file currently' in p.get_text(): return
 data.update(method=method,spatial=spatial,bulkwork='Perform Query',outputformat='csvtxt',time=str(t),includeHeader='on')
 r=s.post(site,data=data,timeout=150)
 print(r.status_code,len(r.content),r.text[:240],flush=True)
 if b'html' not in r.content[:200].lower() and r.ok:
  open('fields/block_'+method+'_'+str(t)+'_'+str(n)+'.csv','wb').write(r.content)
 else:print(bs4.BeautifulSoup(r.content,'html.parser').get_text(' ',strip=True)[1820:2430])
if __name__=='__main__':bulk(float(sys.argv[1]),int(sys.argv[2]),*sys.argv[3:])

