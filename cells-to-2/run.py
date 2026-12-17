"""One node per job. Adapt queue3 and ray in memory, retaining the reviewed kernels."""
import os,sys,json,hashlib
from pathlib import Path
from fractions import Fraction as Q
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
S=HERE.parent/'seed-3x3'
F=HERE.parent/'full-band-corrected/code'
sys.path.insert(0,str(S))
assert __debug__
def adapt(file,changes,**env):
    src=(S/file).read_text()
    for a,b in changes:
        assert src.count(a)==1,a
        src=src.replace(a,b)
    exec(compile(src,file,'exec'),dict(__name__='__main__',**env))

def ray(b,d,file):
    # derivative of log of the unnormalised partial numerator
    sys.argv=['ray.py',str(b),str(d),'6',file,'9/2']
    adapt('ray.py',[
      ('count,terms={},[]','''count,terms={},[]
    deriv=[]
    dr=[from_frac_pair(r_ratio(i+1,b))/r[i]+I(Q(i)/b) for i in range(2*degree+1)]'''),
      ('        for s in states(t,lab):','''        slope=isum(dr[j] for j in lab)
        for s in states(t,lab):'''),
      ('            count[sum(a)]','            deriv.append(terms[-1]*slope)\n            count[sum(a)]'),
      ('out=dict(beta=', 'out=dict(slope=[(isum(deriv)/num).lo,(isum(deriv)/num).hi],num_lo=num.lo,beta=')])

def main(out,i,j,small=False):
    b=Q(i,1000)
    folder=Path(out).resolve()/str(i)
    assert HERE in folder.parents
    folder.mkdir(exist_ok=True,parents=True)
    os.chdir(folder)
    files=[Path(__file__).resolve(),*sorted(S.glob('*.py')),*sorted(F.glob('*.py'))]
    key=hashlib.sha256(b''.join(p.read_bytes() for p in files)+str((i,j,small)).encode()).hexdigest()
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
    if i==1810 and not small:
        stage('mid',lambda:ray(Q(i+j,2000),6,'mid.json'))
        return
    stage('bridge',bridge)
    p,r,total,d=(4,8,1,2) if small else (8,16,4,6)
    stage('ray',lambda:ray(b,d,'ray6.json'))
    if j:
        stage('mid',lambda:ray(Q(i+j,2000),d,'mid.json'))
    def queue(mode):
        sys.argv=['queue3.py',str(folder),str(p),str(r),str(total),str(mode)]
        adapt('queue3.py',[
          ('os.chdir(Path(__file__).resolve().parent)','assert folder==Path.cwd()'),
          ('assert Path.cwd() in folder.parents','assert folder==Path.cwd()'),
          ("sorted(Path('.').glob('*.py'))+sorted(Path('../full-band-corrected/code').glob('*.py'))+[Path('bridge_2.json')]","files+[Path('bridge_'+str(beta).replace('/','_')+'.json')]"),
          ('run(Q(2),','run(beta,')],files=files,beta=b)
    for k in range(2*total):
        stage(str(k),lambda:queue(k))
    queue('merge')
    Path('complete').write_text(key)
if __name__=='__main__':
    main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4:]==['smoke'])
