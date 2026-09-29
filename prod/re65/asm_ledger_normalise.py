# asm-ledger-fix: text-only normalisation of ASM_LEDGER.md status column (no numerics).
import re
src=open('ASM_LEDGER.md',encoding='utf-8').read().split('\n')
out=[];log=[]
def norm(s):
    t=s.strip(); u=t.replace('*','').strip(); up=u.upper()
    if up.startswith("DEAD") or up.startswith("[NEG]") or up.startswith('NEGATIVE'): w='DEAD'
    elif up.startswith('PROVED') or up.startswith('CLOSED'): w='CLOSED'
    elif up.startswith('REDUCED'): w='REDUCED'
    elif up.startswith('OPEN') or up.startswith('NOT BUILT'): w='OPEN'
    else: raise SystemExit('unknown status: '+t)
    q=u
    for p in ['[NEG]','NEGATIVE','PROVED','CLOSED','REDUCED','OPEN']:
        if q.upper().startswith(p): q=q[len(p):].strip(); break
    if w=='OPEN' and u.lower().startswith('not built'): q='not built'
    if w=='DEAD' and 'retracted' not in q and u.upper().startswith('NEGATIVE'): q=q
    if u.upper().startswith('PROVED') and w=='CLOSED': q=('PROVED '+q).strip()
    return w,q
for L in src:
    m=re.match(r'^\| (L?[A-L]?\d+(?:\.\d+)?) \|',L)
    if m and not L.startswith('| # '):
        cells=re.split(r'(?<!\\)\|',L)  # ['',' id ',' item ',' status ',' pointer ','']
        if len(cells)>=5:
            w,q=norm(cells[3]); old=cells[3].strip()
            cells[3]=' '+w+' '
            if q: cells[4]=' ['+q+'] '+cells[4].lstrip()
            log.append(f'{cells[1].strip()}: {old} -> {w}')
            L='|'.join(cells)
    out.append(L)
open('ASM_LEDGER.md','w',encoding='utf-8').write('\n'.join(out))
print('\n'.join(log))
