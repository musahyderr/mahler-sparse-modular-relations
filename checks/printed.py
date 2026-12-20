"""Check the manuscript's tables against EXPECTED.txt and the certificate."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb
from importlib.util import spec_from_file_location, module_from_spec
import re

root=Path(__file__).resolve().parents[1]
spec=spec_from_file_location("candidate",root/"verify.py")
v=module_from_spec(spec)
spec.loader.exec_module(v)
def src(f):
    return (root/"src"/(f+".tex")).read_text(encoding="utf-8")
def rows(text):
    for row in text.splitlines():
        if "&" in row and r"\\" in row and r"\midrule" not in row.split(r"\\")[0]:
            yield row.split(r"\\")[0].replace("$","").split("&")

def tables(name):
    result=[]
    for t in src(name).split(r"\begin{tabular}")[1:]:
        result.append(list(rows(t.split(r"\end{tabular}")[0].split(r"\midrule",1)[1])))
    return result

values=[]
for idx,*data in rows(src("coefficients")):
    assert int(idx)==len(values)
    values.extend(int(s) for s in data if s)
assert values==v.C and len(values)==41
print("Matched all 41 signed coefficients.")
out=(root/"EXPECTED.txt").read_text(encoding="ascii").splitlines()
assert len(out)==18 and out[-1]=="PASS | Paper 2 finite inequalities"
assert out[4]=="Bernstein leaves 1987" and "1,987 leaves" in src("appendix")
_,small,step,large=tables("appendix")
lines=[s for s in out if s.startswith("terms rank")]
assert len(lines)==len(small)==8
for i,(line,row) in enumerate(zip(lines,small),2):
    s,k,a,b,c,t=map(int,line.split()[-6:])
    assert int(row[0])==s==i and k==int(row[1])
    for value,printed in zip((a,b,c),row[2:5]):
        assert -((-value)//10**6)==Q(printed)*10**6,(i,printed)
    assert t<int(row[5])*10**12 and int(row[5])==(31 if i<=8 else 127)
assert [r[0] for r in step]==list("889999")
assert [r[1] for r in step]==["[3,39]","2,2","[7,39]","[2,6],[3,6]","[3,6],[2,6]","[2,6],[2,6],[2,6]"]
assert [r[2] for r in step]==[n for x in out if "terms, rank four" in x for n in x.split("four ")[1].split()]
assert len(large)==6 and large[4][1]=="---"
for r in (5,6):
    nums=next(s for s in out if s.startswith("nine terms, rank "+str(r)+" ")).split("total ")[1].split()
    assert [row[r-4] for row in large if row[r-4]!="---"]==nums
print("Matched all 8 projection rows, 6 rank-four steps and 11 layer entries.")
dims,=tables("closure")
assert len(dims)==4
floors=[]
for dim,(line,row) in enumerate(zip(out[:4],dims),1):
    n,K,J,R,slack=map(Q,line.split()[-5:])
    d,V,T,L,B=map(int,row[:5])
    H=Q(row[5])
    assert n==d==dim and B==K==V*comb(T+d,d)
    assert J==Q(comb(T,d+1)-comb(T-L,d+1),comb(T,d))
    assert R==Q(26,100)*K*T/10**12 and 2**(int(2*H)-1)<=K<2**int(2*H) and (2*H).denominator==1
    assert (J-(L-J)*R-H-Q(1,10**6))*10**6//1==slack
    floors.append(f"{slack//10**6}.{(slack//1000)%1000:03d}")
assert ",".join(floors) in src("closure")
vol=re.search(r"V\\ \\text\{at most\}&(.*?)[ .]",src("geometry30"))
assert vol and [int(t) for t in vol.group(1).replace("10^8","100000000").split("&")]==[int(t[1]) for t in dims]
print("Matched all volume bounds, four determinant rows and rounded margins.")
