import requests,bs4
site='https://turbulence.pha.jhu.edu/webquery/query.aspx'
s=requests.Session()
r=s.get(site,timeout=20)
page=bs4.BeautifulSoup(r.content,'html.parser')
def form(p):
 data={}
 for i in p.select('input[type=hidden],input[type=text],input[checked]'):data[i['name']]=i.get('value','')
 for i in p.find_all('select'):
  t=i.select_one('option[selected]') or i.select_one('option')
  if t:data[i['name']]=t.get('value',t.text)
 return data
if __name__=='__main__':
 print([(i.get('name'),i.get('value'),i.get('type')) for i in page.select('input') if i.get('type')!='hidden'])
 print([(i.get('name'),i.get('onchange'),[o.get('value') for o in i.select('option')]) for i in page.select('select')])
 print([(i.get('action'),i.get('method')) for i in page.select('form')])
