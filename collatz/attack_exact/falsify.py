"""Run with Python 3.9+ and an optional argument giving the review source directory."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os, random, resource, subprocess, sys

here = Path(__file__).resolve().parent
source = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parent/'review'
size = 102189625021179
groups = range((size-1)//(1<<37)+1)
mask = (1<<44)-1
if not __debug__: raise RuntimeError('Use ordinary Python without -O')
assert len(groups)==744
resource.setrlimit(resource.RLIMIT_CORE,(0,0))

def values(group):
    n = 104+group%16+(2048 if group==743 else 0)
    width = min(1<<37,size-group*(1<<37))
    if group not in (0,743): width=1<<23
    return [128*(i*(width-1)//(n-1))+(103 if i==n-1 else i%104) for i in range(n)]

def unpack(data):
    assert len(data)%88==0
    for start in range(0,len(data),88):
        group = int.from_bytes(data[start:start+88],'little')
        for offset in range(0,704,44):
            val = (group>>offset)&mask
            if val!=mask:
                yield val

def pack(vals):
    vals += [mask]*(-len(vals)%16)
    return b''.join(sum(v<<(44*j) for j,v in enumerate(vals[i:i+16])).to_bytes(88,'little')
                    for i in range(0,len(vals),16))

def check_rice(data,vals):
    length = int.from_bytes(data[:8],'little')
    rest = int.from_bytes(data[8:],'little')
    pos=prev=0
    for target in vals:
        assert rest
        q=(rest&-rest).bit_length()-1
        rest >>= q+1
        prev += (q<<23)+(rest&((1<<23)-1))
        assert prev==target
        rest >>= 23
        pos += q+24
    assert pos==length and rest==0

with TemporaryDirectory(dir=here) as private:
    tmp = Path(private)
    work = tmp/'work'
    work.mkdir()
    env=dict(os.environ,TMPDIR=private,OMP_THREAD_LIMIT='1',LC_ALL='C')
    def run(args, fail=None):
        p = subprocess.run(args,cwd=tmp,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,errors='replace')
        if fail is None:
            assert p.returncode==0, p.stderr[:4000]
            return p.stdout.strip().splitlines()
        assert p.returncode!=0 and fail in p.stderr, (fail,p.returncode,p.stderr)
    allvals=[values(g) for g in groups]
    total=sum(map(len,allvals))
    cpp=(source/'compare.cpp').read_text()
    assert cpp.count('1820181220ULL')==1
    (tmp/'small.cpp').write_text(cpp.replace('1820181220ULL',str(total)+'ULL'))
    for src,name in ((here/'transitions.cpp','probe'),(tmp/'small.cpp','small')):
        run(['g++','-std=c++17','-O1','-fopenmp','-UNDEBUG','-iquote',str(source),str(src),'-o',name,'-lgmpxx','-lgmp'])
    print(*run(['./probe']))
    for g in groups:
        assert list(unpack((work/f'{g}.raw').read_bytes()))==allvals[g][::-1]
    print('verified raw records',total)
    save=run(['./small','save'])
    assert save[-1].startswith(f'encoded {total} groups 744 ')
    for g in groups:
        check_rice((work/f'{g}.rice').read_bytes(),allvals[g])
    print('verified compressed records',total)
    rng=random.Random(106151)
    for test,expected in [('shuffle',None),('swap outcomes','prev==r'),('move one start','prev==r'),
                          ('duplicate start','a[i]>>7'),('omit last','pos==end'),('omit bucket','codec::size')]:
        for g in groups:
            vals=allvals[g].copy()
            if g==743:
                if test=='swap outcomes':
                    vals[0]+=1
                    vals[1]-=1
                if test=='move one start':
                    vals[0]+=128
                if test=='duplicate start':
                    vals[1]=vals[0]+1
                if test=='omit last':
                    vals.pop()
                if test=='omit bucket':
                    (work/f'{g}.raw').unlink(missing_ok=True)
                    continue
            rng.shuffle(vals)
            (work/f'{g}.raw').write_bytes(pack(vals))
        out=run(['./small','test'],expected)
        if expected is None:
            assert out[:-1]==save[:-1] and out[-1].startswith(f'matched {total} groups 744 ')
        print(test,'rejected' if expected else 'accepted')
