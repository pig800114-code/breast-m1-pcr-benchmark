from base import *
import time,shutil,tarfile
def unpack():
 root=Path('logs/wu');root.mkdir(exist_ok=True)
 with tarfile.open(next(D.glob('*176078*tar.gz')),'r|gz',bufsize=1024*1024) as a:
  for f in a:
   if f.isfile():
    p=root/Path(f.name).name
    with p.open('wb') as b:shutil.copyfileobj(a.extractfile(f),b,2**20)
    print(p,p.stat().st_size,flush=True)
if __name__=='__main__':
 for i in range(200):
  if list(D.glob('*176078*tar.gz')):break
  time.sleep(3)
 unpack();check('input',D.iterdir())
