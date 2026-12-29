from pathlib import Path
import subprocess,sys,time
import numpy as np
for t in np.arange(2.5,21,2):
 f=Path(f'fields/block_GetVelocityGradient_{t}_28.csv')
 if f.exists():continue
 start=time.time()
 subprocess.run([sys.executable,'blocks.py',str(t),'28'],check=True)
 assert np.loadtxt(f,delimiter=',',skiprows=1).shape==(17640,9)
 print(t,round(time.time()-start,1),flush=True)
 time.sleep(3)
