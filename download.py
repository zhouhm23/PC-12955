from pathlib import Path
import requests
Path('fields').mkdir(exist_ok=True)
for fn in ('y.txt','profiles.txt'):
    if not Path(fn).is_file():
        r=requests.get('https://turbulence.pha.jhu.edu/docs/channel/'+fn,timeout=60)
        r.raise_for_status()
        Path(fn).write_bytes(r.content)
