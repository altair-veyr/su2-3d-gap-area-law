"""Parallel version of run.py: one phase of one node per job (same kernels, same adaptations as run.py).
Usage: run_par.py OUT i j PHASE [smoke], PHASE in bridge | ray | mid | cls K | merge.
The class jobs (K=0..2*TOTAL-1, sign K//TOTAL, residue K%TOTAL) are the seed-3x3/jobs.txt jobs of beta=2.
merge = queue3 merge + refine + finish, to be run after all other phases of the node (see finish_cells.sh)."""
import os,sys,hashlib,time
from pathlib import Path
sys.dont_write_bytecode=True
import run as R
from run import HERE,S,F,Q,adapt,ray
assert __debug__

def main(out,i,j,phase,k,small):
    b=Q(i,1000)
    folder=Path(out).resolve()/str(i)
    assert HERE in folder.parents
    folder.mkdir(exist_ok=True,parents=True)
    os.chdir(folder)
    p,r,d=(4,8,2) if small else (8,16,6)
    total=3 if small else 24      # serial run.py uses 1 (small) or 4; rows are independent so the result is the same
    files=[HERE/'run.py',Path(__file__).resolve(),*sorted(S.glob('*.py')),*sorted(F.glob('*.py'))]
    key=hashlib.sha256(b''.join(q.read_bytes() for q in files)+str((i,j,small,total)).encode()).hexdigest()
    def done(name):
        flag=Path(name+'.ok')
        return flag.is_file() and flag.read_text()==key
    def stage(name,fn):
        flag=Path(name+'.ok')
        if flag.exists():
            assert flag.read_text()==key
        else:
            fn()
            flag.write_text(key)
    def bridge():
        sys.argv=['bridge.py',str(b)]
        adapt('bridge.py',[])
    def queue(mode):
        sys.argv=['queue3.py',str(folder),str(p),str(r),str(total),str(mode)]
        adapt('queue3.py',[
          ('os.chdir(Path(__file__).resolve().parent)','assert folder==Path.cwd()'),
          ('assert Path.cwd() in folder.parents','assert folder==Path.cwd()'),
          ("sorted(Path('.').glob('*.py'))+sorted(Path('../full-band-corrected/code').glob('*.py'))+[Path('bridge_2.json')]","files+[Path('bridge_'+str(beta).replace('/','_')+'.json')]"),
          ('run(Q(2),','run(beta,')],files=files,beta=b)
    if i==1810 and not small:
        assert phase=='mid'
        stage('mid',lambda:ray(Q(i+j,2000),6,'mid.json'))
        return
    if phase=='bridge': stage('bridge',bridge)
    elif phase=='ray': stage('ray',lambda:ray(b,d,'ray6.json'))
    elif phase=='mid':
        assert j
        stage('mid',lambda:ray(Q(i+j,2000),d,'mid.json'))
    elif phase=='cls':
        assert 0<=k<2*total
        t0=time.monotonic()
        while not done('bridge'):          # queue3 reads bridge_<beta>.json: wait for the bridge job (listed earlier)
            assert time.monotonic()-t0<6*3600,'bridge stage missing'
            time.sleep(20)
        stage(f'c{k}',lambda:queue(k))
    elif phase=='merge':
        names=['bridge','ray']+(['mid'] if j else [])+[f'c{q}' for q in range(2*total)]
        assert all(done(n) for n in names),[n for n in names if not done(n)]
        queue('merge')
        Path('complete').write_text(key)
    else: raise SystemExit('phase?')
if __name__=='__main__':
    a=sys.argv[1:]
    small=a[-1]=='smoke'
    if small: a=a[:-1]
    out,i,j,phase=a[0],int(a[1]),int(a[2]),a[3]
    main(out,i,j,phase,int(a[4]) if phase=='cls' else None,small)
