from base import *
import urllib.request as u,urllib.parse as p,json,concurrent.futures as cf
def ref(doi):
 for i in range(4):
  try:
   url='https://api.crossref.org/works/'+p.quote(doi,safe='/')
   x=json.load(u.urlopen(url,timeout=18))['message']
   assert x['DOI'].lower()==doi.lower()
   authors=', '.join(a.get('family','')+' '+''.join(j[0] for j in a.get('given','').split()) for a in x['author'][:3])+(', et al' if len(x['author'])>3 else '')
   return dict(doi=doi,status='verified',authors=authors,title=re.sub('<.*?>','',x['title'][0]),journal=x['container-title'][0],year=x['published']['date-parts'][0][0],volume=x.get('volume',''),pages=x.get('page',''),source=url)
  except Exception as e:err=str(e)
 return dict(doi=doi,status=err)
if __name__=='__main__':
 lst='10.1016/S0140-6736(13)62422-8 10.1038/nmeth.3337 10.1001/jama.2011.593 10.1186/bcr2468 10.1158/1078-0432.CCR-10-1265 10.1111/j.1349-7006.2012.02231.x 10.1158/1078-0432.CCR-12-1359 10.1200/JCO.2014.58.1967 10.1158/1078-0432.CCR-16-0471 10.1001/jamaoncol.2020.7310 10.1016/j.ccell.2022.05.005 10.26502/acbr.50170170 10.1038/s41467-020-19933-0 10.1186/s12874-015-0091-1 10.1016/j.cell.2018.02.052 10.1038/s41588-021-00911-1 10.1136/bmj.g7594 10.1093/jnci/dji237 10.1038/s41592-019-0686-2 10.1038/s41586-020-2649-2 10.1177/0272989X06295361 10.25080/Majora-92bf1922-011 10.1172/JCI91190'.split()
 with cf.ThreadPoolExecutor(6) as ex:save(list(ex.map(ref,lst)),'citation_verification')


