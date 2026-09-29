# mid_k0F2_table.py -- float-mode per-k table of the mid_k0Fi_cert majorant (exec with k substituted; original file untouched).
import sys,io,contextlib,re
src=open('/root/cyl/prod/mid_k0Fi_cert.py').read()
assert src.count("Om = C('0.38249'); k = 1")==1
for k in range(1,41):
    s=src.replace("Om = C('0.38249'); k = 1","Om = C('0.38249'); k = %d"%k)
    out=io.StringIO(); sys.argv=['x','float']
    with contextlib.redirect_stdout(out): exec(compile(s,'cert','exec'),{'__name__':'__main__'})
    o=out.getvalue(); c=re.search(r"C_grad\(k=\+-1\) upper over L<6e4 = ([^ ]+)",o); t=re.findall(r"tail B[^\n]*",o)
    print(k,c.group(1) if c else o[-300:], t[0] if t else '',flush=True)
