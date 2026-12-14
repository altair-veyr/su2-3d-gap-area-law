"""One sign and one residue class per job, or final verification."""
import sys,os,hashlib,json
from pathlib import Path
sys.dont_write_bytecode=True
from refine import refine
from finish import finish
from slice3 import run,Q

def main(folder,p,r,total,mode):
    folder=Path(folder).resolve()
    os.chdir(Path(__file__).resolve().parent)
    assert Path.cwd() in folder.parents
    folder.mkdir(exist_ok=True,parents=True)
    h=hashlib.sha256(str((p,r,total)).encode())
    for path in sorted(Path('.').glob('*.py'))+sorted(Path('../full-band-corrected/code').glob('*.py'))+[Path('bridge_2.json')]:
        h.update(path.read_bytes())
    key=h.hexdigest()[:20]
    part='merge' if mode=='merge' else divmod(int(mode),total)
    if part!='merge': assert part[0] in (0,1)
    result=run(Q(2),p,r,job=(part,total,folder,key))
    if mode=='merge':
        with open(folder/'raw.json','w') as f: json.dump(result,f,indent=2)
        refine(folder/'raw.json',folder/'ref.json')
        finish(folder/'ref.json','ray6.json')
if __name__=='__main__':
    main(sys.argv[1],*map(int,sys.argv[2:5]),sys.argv[5])
