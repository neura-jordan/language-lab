from pathlib import Path
def patch(name,reps):
 s=Path(name+'.cpp').read_text()
 for a,b in reps:
  assert s.count(a)==1,a
  s=s.replace(a,b)
 Path(name+'_record.cpp').write_text('#include "rank.hpp"\n'+s)
patch('independent',[
 ('THREADS=4;', 'THREADS=6;\ncodec::Writer wr[THREADS];'),
 ('++out.n;', 'wr[tid].record(x.lo,x.hi,i,!down);++out.n;'),
 ('    printf("done words', '    U n=0;for(auto& w:wr){w.close();n+=w.tot;}assert(n==nh && nh==1820181220UL);\n    printf("done words')])
patch('descend',[
 ('Nat least,witness;','Nat least,witness;\ncodec::Writer wr;'),
 ('  freq[bits]', '  wr.record(x.lo,x.hi,t,hits!=was);\n  freq[bits]'),
 (' save();',' wr.close();save();')])
