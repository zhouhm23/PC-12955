import sys,os
from pathlib import Path
local=Path(__file__).resolve().parent.parent/'.gpu'
if local.is_dir():
 sys.path.insert(0,str(local))
 dirs=[str(p) for p in (local/'nvidia').glob('*/bin')]
 os.environ['PATH']=os.pathsep.join(dirs+[os.environ['PATH']])
 os.environ['CUDA_PATH']=str(local/'nvidia'/'cuda_runtime')
 if os.name=='nt':handles=[os.add_dll_directory(p) for p in dirs]
import cupy as cp
if __name__=='__main__':
 x=cp.ones((3,96,96,96),dtype='f')
 print(cp.fft.rfftn(x,axes=(1,2,3)).shape,cp.exp(x).mean())
