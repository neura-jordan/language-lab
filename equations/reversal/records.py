"""Lossless row packer for binary experiment records."""
import sys, hashlib, zlib
import numpy as np
from pathlib import Path
def width(name):
    return {'truth':7,'previous':11,'list':40,'split':40,'online':107,'choices':122}.get(name,96)
def read(name,base='data'):
    stem=Path(base)/name
    w=width(name)
    if stem.with_suffix('.bin').is_file():
        return np.fromfile(stem.with_suffix('.bin'),dtype=np.uint8).reshape(-1,w)
    return unpack(stem,w)
def unpack(stem,w):
    b=zlib.decompress(stem.with_suffix('.cols').read_bytes())
    a=np.frombuffer(b,dtype=np.uint8).reshape(w,-1).T.copy()
    assert hashlib.sha256(a).hexdigest()==stem.with_suffix('.digest').read_text().split()[0]
    return a
def pack(name,replace=False,base='data'):
    stem=Path(base)/name
    p=stem.with_suffix('.bin')
    rows=np.fromfile(p,dtype=np.uint8).reshape(-1,width(name))
    log=stem.with_suffix('.log').read_text().split()
    assert log[0]==name and int(log[1])==len(rows)
    stem.with_suffix('.digest').write_text(hashlib.sha256(rows).hexdigest()+'  '+name+'.bin\n')
    comp=zlib.compress(rows.T.copy(),4)
    stem.with_suffix('.cols').write_bytes(comp)
    assert np.array_equal(rows,unpack(stem,width(name)))
    print(name,len(rows),len(comp),flush=True)
    if replace:p.unlink()
if __name__=='__main__':
    names=[x for x in sys.argv[1:] if x!='--replace']
    if not names:names=[p.stem for p in Path('data').glob('*.bin') if p.with_suffix('.log').stat().st_size>0]
    for name in names:pack(name,'--replace' in sys.argv)
